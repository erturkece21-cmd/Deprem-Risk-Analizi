"""
BITIRME PROJESI - BINA BAZLI DEPREM HASAR SENARYOSU HESAPLAYICI

Amaç:
    Beylikdüzü bina envanterini, 6.2 Mw ve 7.5 Mw deprem senaryo rasterları
    ve HAZTURK kırılganlık eğrileri ile birleştirerek bina bazlı hasar
    olasılıkları üretmek.

Girdi dosyaları:
    - Beylikduzu_Bina.shp/.shx/.dbf/.prj
    - 62Mw_hazturk_dth.zip veya içindeki 23Nisan_62_cb14_02sa.asc
    - 75Mw_hazturk_dth.zip veya içindeki avmb_modelA_cb14_sa.asc
    - HAZTURK_fragilities.zip veya içindeki:
        * Turkey_BuildingFragilities - HKaraman.csv
        * Turkey_FRG_mapping_02Sa_v5 - HKaraman.xml

Çıktılar:
    - CIKTILAR_FINAL/beylikduzu_damage_scenarios_final.gpkg
    - CIKTILAR_FINAL/beylikduzu_damage_summary_final.xlsx
    - CIKTILAR_FINAL/run_report_final.txt
    - CIKTILAR_FINAL/style_dclass_62_final.qml
    - CIKTILAR_FINAL/style_dclass_75_final.qml

Not:
    Bu script mevcut fragility_calculator_final.py dosyasının bina/GIS uyumlu
    uygulama versiyonudur. Mevcut kodun tekil IM hesabı yapan genel mantığı
    korunmuş; shapefile + raster + fragility mapping akışı eklenmiştir.
    HAZTURK CSV için Median kolonları ln(median) olarak yorumlanmıştır.
"""

from __future__ import annotations

import math
import os
import re
import sys
import zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from scipy import stats


BASE_DIR = Path(__file__).resolve().parent
UNZIP_DIR = BASE_DIR / "_unzipped_inputs"
OUTPUT_DIR = BASE_DIR / "CIKTILAR_FINAL"
OUTPUT_DIR.mkdir(exist_ok=True)

BUILDING_SHP = BASE_DIR / "Beylikduzu_Bina.shp"
SHAPEFILE_ENCODING = "UTF-8"

ZIP_62 = BASE_DIR / "62Mw_hazturk_dth.zip"
ZIP_75 = BASE_DIR / "75Mw_hazturk_dth.zip"
ZIP_FRAG = BASE_DIR / "HAZTURK_fragilities.zip"

SA62_NAME = "23Nisan_62_cb14_02sa.asc"
SA75_NAME = "avmb_modelA_cb14_sa.asc"
FRAGILITY_CSV_NAME = "Turkey_BuildingFragilities - HKaraman.csv"
MAPPING_XML_NAME = "Turkey_FRG_mapping_02Sa_v5 - HKaraman.xml"

OUTPUT_GPKG = OUTPUT_DIR / "beylikduzu_damage_scenarios_final.gpkg"
OUTPUT_XLSX = OUTPUT_DIR / "beylikduzu_damage_summary_final.xlsx"
OUTPUT_REPORT = OUTPUT_DIR / "run_report_final.txt"
OUTPUT_QML_62 = OUTPUT_DIR / "style_dclass_62_final.qml"
OUTPUT_QML_75 = OUTPUT_DIR / "style_dclass_75_final.qml"
OUTPUT_VALIDATION = OUTPUT_DIR / "validation_report_final.txt"

TARGET_DEMAND_TYPE = "0.2 sec Sa"

PREFERRED_MAPPING_KEYS = [
    "Non-Retrofit Fragility ID Code",
    "Parametric Non-Retrofit Fragility ID Code",
]

FIELD_STRUCT = "struct_typ"
FIELD_STORIES = "no_stories"
FIELD_YEAR = "year_built"
FIELD_NEIGHBORHOOD = "Mahalle"

DAMAGE_CLASSES = [
    (0, "Hasarsız/Hafif", "#2ecc71"),
    (1, "Orta", "#f1c40f"),
    (2, "Ağır", "#e67e22"),
    (3, "Çökme", "#e74c3c"),
]
DAMAGE_LABEL_TO_CODE = {label: code for code, label, _ in DAMAGE_CLASSES}
DAMAGE_LABEL_TO_COLOR = {label: color for _, label, color in DAMAGE_CLASSES}


def unzip_if_needed(zip_path: Path, target_dir: Path) -> None:
    """Zip dosyasını varsa açar; yoksa sessiz geçer."""
    if not zip_path.exists():
        return
    target_dir.mkdir(parents=True, exist_ok=True)
    marker = target_dir / f".{zip_path.stem}_unzipped"
    if marker.exists():
        return
    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(target_dir)
    marker.write_text("unzipped", encoding="utf-8")


def find_file(filename: str) -> Path:
    """Dosyayı önce ana klasörde, sonra açılmış zip klasöründe arar."""
    direct = BASE_DIR / filename
    if direct.exists():
        return direct
    matches = list(UNZIP_DIR.rglob(filename))
    if not matches:
        raise FileNotFoundError(f"Gerekli dosya bulunamadı: {filename}")
    return matches[0]


def read_building_inventory(path: Path) -> gpd.GeoDataFrame:
    """Bina envanterini UTF-8 encoding ile okur; pyogrio başarısız olursa fiona fallback kullanır."""
    try:
        gdf = gpd.read_file(path, engine="pyogrio", encoding=SHAPEFILE_ENCODING)
    except Exception:
        gdf = gpd.read_file(path, engine="fiona", encoding=SHAPEFILE_ENCODING)
    return gdf.copy().reset_index(drop=True)


def safe_float(value, default=np.nan) -> float:
    try:
        if pd.isna(value):
            return default
        return float(value)
    except Exception:
        return default


def safe_int(value, default=None):
    try:
        if pd.isna(value):
            return default
        return int(float(value))
    except Exception:
        return default


def prob_from_lognormal_lnmedian(im: float, ln_median: float, beta: float) -> float:
    """P = Phi( (ln(IM) - ln_median) / beta )

    HAZTURK CSV dosyasında Median0/1/2 kolonları bazı kayıtlarda negatif
    değer alır. Bu nedenle bu alanlar doğrudan median değil, median kapasitenin
    doğal logaritması olarak kullanılır.
    """
    if im is None or im <= 0 or beta <= 0 or pd.isna(im):
        return np.nan
    z = (math.log(im) - ln_median) / beta
    return float(stats.norm.cdf(z))


def calculate_exceedance_probs(im: float, frag_row: pd.Series) -> dict:
    """
    HAZTURK CSV satırındaki fragility parametrelerine göre hasar aşma
    olasılıklarını hesaplar.

    HAZTURK structural limit states çoğunlukla:
        Moderate: Extensive: Complete
    şeklindedir.
    """
    limit_states = [
        s.strip().lower()
        for s in str(frag_row.get("Limit States", "")).split(":")
        if s.strip()
    ]

    frag_eq_type = safe_int(frag_row.get("Frag Eqn Type", 1), 1)
    param_count = safe_int(frag_row.get("Parameters", 0), 0)

    out = {
        "ex_mod": np.nan,
        "ex_ext": np.nan,
        "ex_com": np.nan,
    }

    for i, state in enumerate(limit_states):
        if i >= param_count:
            break
        p0 = safe_float(frag_row.get(f"Median{i}"))
        p1 = safe_float(frag_row.get(f"Beta{i}"))
        if pd.isna(p0) or pd.isna(p1):
            continue

        if frag_eq_type == 1:
            p = prob_from_lognormal_lnmedian(im, p0, p1)
        else:
            p = prob_from_lognormal_lnmedian(im, p0, p1)

        p = float(np.clip(p, 0.0, 1.0)) if not pd.isna(p) else np.nan

        if state.startswith("mod"):
            out["ex_mod"] = p
        elif state.startswith("ext") or state.startswith("hea"):
            out["ex_ext"] = p
        elif state.startswith("com"):
            out["ex_com"] = p

    vals = [out["ex_mod"], out["ex_ext"], out["ex_com"]]
    if all(not pd.isna(v) for v in vals):
        vals = np.maximum.accumulate(vals[::-1])[::-1]
        out["ex_mod"], out["ex_ext"], out["ex_com"] = [float(v) for v in vals]

    return out


def discrete_damage_from_exceedance(ex_mod: float, ex_ext: float, ex_com: float) -> dict:
    """
    Aşma olasılıklarından ayrık hasar olasılıklarını ve MDI üretir.

    HAZTURK structural states bu dosyada Moderate/Extensive/Complete olduğu için
    'none_slight' sınıfı Moderate altındaki tüm durumları temsil eder.

    MDI = (0*p_none_slight + 2*p_moderate + 3*p_extensive + 4*p_complete) / 4
    """
    if any(pd.isna(v) for v in [ex_mod, ex_ext, ex_com]):
        return {
            "p_none_sl": np.nan,
            "p_mod": np.nan,
            "p_ext": np.nan,
            "p_com": np.nan,
            "mdi": np.nan,
        }

    ex_mod = float(np.clip(ex_mod, 0.0, 1.0))
    ex_ext = float(np.clip(ex_ext, 0.0, ex_mod))
    ex_com = float(np.clip(ex_com, 0.0, ex_ext))

    p_none_sl = 1.0 - ex_mod
    p_mod = ex_mod - ex_ext
    p_ext = ex_ext - ex_com
    p_com = ex_com

    mdi = (2.0 * p_mod + 3.0 * p_ext + 4.0 * p_com) / 4.0

    return {
        "p_none_sl": float(np.clip(p_none_sl, 0.0, 1.0)),
        "p_mod": float(np.clip(p_mod, 0.0, 1.0)),
        "p_ext": float(np.clip(p_ext, 0.0, 1.0)),
        "p_com": float(np.clip(p_com, 0.0, 1.0)),
        "mdi": float(np.clip(mdi, 0.0, 1.0)),
    }


def crs_equivalent_for_sampling(gdf_crs, raster_crs) -> bool:
    """EPSG:4326 ve OGC:CRS84 gibi fiilen aynı koordinatlı durumları kabul eder."""
    if gdf_crs is None or raster_crs is None:
        return True
    try:
        if gdf_crs == raster_crs:
            return True
        if gdf_crs.to_epsg() == 4326 and raster_crs.to_epsg() == 4326:
            return True
    except Exception:
        pass
    return False


def sample_raster_at_buildings(buildings: gpd.GeoDataFrame, raster_path: Path) -> list[float]:
    """Bina noktalarının konumlarından raster değerlerini okur.

    Boş geometri varsa rasterio.sample içine NaN koordinat göndermek yerine
    ilgili satır için doğrudan NaN yazar. Bu, veri temizliği yapılmamış
    shapefile'larda scriptin kırılmasını engeller.
    """
    with rasterio.open(raster_path) as src:
        sampling_gdf = buildings
        if not crs_equivalent_for_sampling(buildings.crs, src.crs):
            sampling_gdf = buildings.to_crs(src.crs)

        values = [np.nan] * len(sampling_gdf)
        valid_positions = []
        valid_coords = []
        for pos, geom in enumerate(sampling_gdf.geometry):
            if geom is None or geom.is_empty:
                continue
            valid_positions.append(pos)
            valid_coords.append((geom.x, geom.y))

        if valid_coords:
            for pos, sampled in zip(valid_positions, src.sample(valid_coords)):
                val = float(sampled[0])
                if src.nodata is not None and np.isclose(val, src.nodata):
                    values[pos] = np.nan
                else:
                    values[pos] = val

    return values


def read_mapping_xml(mapping_xml: Path) -> list[dict]:
    """HAZTURK UTF-16 XML mapping dosyasını okuyup kural listesine çevirir."""
    raw = mapping_xml.read_bytes()
    try:
        text = raw.decode("utf-16")
    except UnicodeError:
        text = raw.replace(b"\x00", b"").decode("utf-8", errors="replace")

    root = ET.fromstring(text)
    mappings = []

    for pm in root.findall("property-match"):
        entries = {
            e.get("key"): e.get("value")
            for e in pm.findall("./success-value/map/entry")
        }
        rules = [
            r.text.strip()
            for r in pm.findall("./filter/statement/rule")
            if r.text and r.text.strip()
        ]

        fragility_id = None
        for key in PREFERRED_MAPPING_KEYS:
            if entries.get(key):
                fragility_id = entries[key]
                break

        if fragility_id:
            mappings.append({
                "fragility_id": fragility_id,
                "entries": entries,
                "rules": rules,
            })

    return mappings


def evaluate_rule(row: pd.Series, rule: str) -> bool:
    """XML mapping kuralını tek bina satırı için değerlendirir."""
    m = re.match(r"(?:int|double)\s+(\w+)\s+(GE|LE|GT|LT|EQUALS)\s+(-?\d+(?:\.\d+)?)", rule)
    if m:
        field, op, threshold_s = m.groups()
        value = safe_float(row.get(field))
        threshold = float(threshold_s)
        if pd.isna(value):
            return False
        if op == "GE":
            return value >= threshold
        if op == "LE":
            return value <= threshold
        if op == "GT":
            return value > threshold
        if op == "LT":
            return value < threshold
        if op == "EQUALS":
            return value == threshold

    m = re.match(r"java\.lang\.String\s+(\w+)\s+EQUALS\s+(.+)", rule)
    if m:
        field, expected = m.groups()
        value = row.get(field)
        if pd.isna(value):
            return False
        return str(value).strip().upper() == expected.strip().upper()

    return False


def match_fragility_id(row: pd.Series, mappings: list[dict]) -> str | None:
    """Bir bina satırı için XML mapping içindeki ilk uygun fragility ID'yi döndürür."""
    for item in mappings:
        if all(evaluate_rule(row, rule) for rule in item["rules"]):
            return item["fragility_id"]
    return None


def load_fragility_table(csv_path: Path) -> pd.DataFrame:
    """HAZTURK CSV dosyasını okur ve 0.2 sec Sa structural fragility kayıtlarını filtreler."""
    df = pd.read_csv(csv_path, skiprows=[1])
    df["Demand Type"] = df["Demand Type"].astype(str).str.strip()
    df = df[df["Demand Type"] == TARGET_DEMAND_TYPE].copy()
    df = df[df["Damage Type"].astype(str).str.strip().str.lower() == "structural"].copy()
    df = df.drop_duplicates(subset=["ID"], keep="first")
    return df.set_index("ID", drop=False)


def calculate_for_scenario(buildings: gpd.GeoDataFrame,
                           frag_table: pd.DataFrame,
                           scenario_suffix: str,
                           im_col: str) -> gpd.GeoDataFrame:
    """Belirli bir senaryo için hasar olasılıklarını bina tablosuna ekler.

    Bu fonksiyon grup bazlı vektörize çalışır; 18.000+ bina için iterrows
    yerine fragility ID grupları üzerinden hesap yapar.
    """
    n = len(buildings)
    ex_mod = np.full(n, np.nan, dtype=float)
    ex_ext = np.full(n, np.nan, dtype=float)
    ex_com = np.full(n, np.nan, dtype=float)

    frag_ids = buildings["frag_id"].astype("object")
    im_values = pd.to_numeric(buildings[im_col], errors="coerce").to_numpy(dtype=float)

    for frag_id, idx in frag_ids.groupby(frag_ids, dropna=True).groups.items():
        if frag_id not in frag_table.index:
            continue

        frag_row = frag_table.loc[frag_id]
        limit_states = [
            st.strip().lower()
            for st in str(frag_row.get("Limit States", "")).split(":")
            if st.strip()
        ]
        param_count = safe_int(frag_row.get("Parameters", 0), 0)
        idx_arr = np.asarray(list(idx), dtype=int)
        im_arr = im_values[idx_arr]
        valid = np.isfinite(im_arr) & (im_arr > 0)
        if not np.any(valid):
            continue

        for i, state in enumerate(limit_states):
            if i >= param_count:
                break
            ln_median = safe_float(frag_row.get(f"Median{i}"))
            beta = safe_float(frag_row.get(f"Beta{i}"))
            if pd.isna(ln_median) or pd.isna(beta) or beta <= 0:
                continue

            p_vals = np.full(len(idx_arr), np.nan, dtype=float)
            z = (np.log(im_arr[valid]) - ln_median) / beta
            p_vals[valid] = stats.norm.cdf(z)
            p_vals = np.clip(p_vals, 0.0, 1.0)

            if state.startswith("mod"):
                ex_mod[idx_arr] = p_vals
            elif state.startswith("ext") or state.startswith("hea"):
                ex_ext[idx_arr] = p_vals
            elif state.startswith("com"):
                ex_com[idx_arr] = p_vals

    finite_all = np.isfinite(ex_mod) & np.isfinite(ex_ext) & np.isfinite(ex_com)
    ex_ext[finite_all] = np.minimum(ex_ext[finite_all], ex_mod[finite_all])
    ex_com[finite_all] = np.minimum(ex_com[finite_all], ex_ext[finite_all])

    p_none_sl = np.full(n, np.nan, dtype=float)
    p_mod = np.full(n, np.nan, dtype=float)
    p_ext = np.full(n, np.nan, dtype=float)
    p_com = np.full(n, np.nan, dtype=float)
    mdi = np.full(n, np.nan, dtype=float)

    p_none_sl[finite_all] = 1.0 - ex_mod[finite_all]
    p_mod[finite_all] = ex_mod[finite_all] - ex_ext[finite_all]
    p_ext[finite_all] = ex_ext[finite_all] - ex_com[finite_all]
    p_com[finite_all] = ex_com[finite_all]
    mdi[finite_all] = (2.0 * p_mod[finite_all] + 3.0 * p_ext[finite_all] + 4.0 * p_com[finite_all]) / 4.0

    buildings[f"ex_mod_{scenario_suffix}"] = ex_mod
    buildings[f"ex_ext_{scenario_suffix}"] = ex_ext
    buildings[f"ex_com_{scenario_suffix}"] = ex_com
    buildings[f"none_sl_{scenario_suffix}"] = np.clip(p_none_sl, 0.0, 1.0)
    buildings[f"p_mod_{scenario_suffix}"] = np.clip(p_mod, 0.0, 1.0)
    buildings[f"p_ext_{scenario_suffix}"] = np.clip(p_ext, 0.0, 1.0)
    buildings[f"p_com_{scenario_suffix}"] = np.clip(p_com, 0.0, 1.0)
    buildings[f"mdi_{scenario_suffix}"] = np.clip(mdi, 0.0, 1.0)

    return buildings


def write_summary(buildings: gpd.GeoDataFrame, frag_table: pd.DataFrame) -> None:
    """Excel ve metin özetlerini üretir."""
    summary_rows = []

    for label, mdi_col, ex_com_col, im_col in [
        ("M6.2", "mdi_62", "ex_com_62", "sa_62"),
        ("M7.5", "mdi_75", "ex_com_75", "sa_75"),
    ]:
        summary_rows.append({
            "scenario": label,
            "building_count": len(buildings),
            "valid_fragility_count": int(buildings["frag_available"].sum()) if "frag_available" in buildings.columns else int(buildings["frag_id"].notna().sum()),
            "valid_im_count": int(buildings[im_col].notna().sum()),
            "mean_im": float(buildings[im_col].mean()),
            "max_im": float(buildings[im_col].max()),
            "mean_mdi": float(buildings[mdi_col].mean()),
            "max_mdi": float(buildings[mdi_col].max()),
            "mean_complete_exceedance": float(buildings[ex_com_col].mean()),
            "max_complete_exceedance": float(buildings[ex_com_col].max()),
        })

    summary_df = pd.DataFrame(summary_rows)

    struct_summary = (
        buildings.groupby([FIELD_STRUCT, "frag_id"], dropna=False)
        .size()
        .reset_index(name="count")
        .sort_values("count", ascending=False)
    )

    mahalle_summary = None
    if FIELD_NEIGHBORHOOD in buildings.columns:
        mahalle_summary = (
            buildings.groupby(FIELD_NEIGHBORHOOD, dropna=False)
            .agg(
                building_count=(FIELD_STRUCT, "size"),
                mdi_62_mean=("mdi_62", "mean"),
                mdi_75_mean=("mdi_75", "mean"),
                mdi_diff_mean=("mdi_diff", "mean"),
                ex_com_75_mean=("ex_com_75", "mean"),
            )
            .reset_index()
            .sort_values("mdi_75_mean", ascending=False)
        )

    hist_62 = damage_histogram(buildings, "62")
    hist_75 = damage_histogram(buildings, "75")
    senaryo_ozeti = pd.concat([hist_62, hist_75], ignore_index=True)

    with pd.ExcelWriter(OUTPUT_XLSX, engine="openpyxl") as writer:
        summary_df.to_excel(writer, sheet_name="Scenario_Summary", index=False)
        senaryo_ozeti.to_excel(writer, sheet_name="Senaryo_Ozeti", index=False)
        struct_summary.to_excel(writer, sheet_name="Fragility_Matching", index=False)
        if mahalle_summary is not None:
            mahalle_summary.to_excel(writer, sheet_name="Mahalle_Summary", index=False)
        frag_table.reset_index(drop=True).to_excel(writer, sheet_name="Fragility_02Sa", index=False)

    report = []
    report.append("BINA BAZLI DEPREM HASAR SENARYOSU HESAPLAMA RAPORU")
    report.append("=" * 70)
    report.append(f"Toplam bina sayısı: {len(buildings)}")
    report.append(f"Fragility eşleşen ve CSV'de bulunan bina sayısı: {int(buildings['frag_available'].sum()) if 'frag_available' in buildings.columns else int(buildings['frag_id'].notna().sum())}")
    report.append(f"Fragility eşleşmeyen bina sayısı: {int(buildings['frag_id'].isna().sum())}")
    report.append("")
    report.append("Senaryo özeti:")
    report.append(summary_df.to_string(index=False))
    report.append("")
    report.append("Hasar sınıfı histogram özeti:")
    report.append(senaryo_ozeti.to_string(index=False))
    report.append("")
    report.append("En sık kullanılan fragility ID'leri:")
    report.append(struct_summary.head(20).to_string(index=False))

    OUTPUT_REPORT.write_text("\n".join(report), encoding="utf-8")


def classify_dominant_damage(p_none_sl: float, p_mod: float, p_ext: float, p_com: float) -> tuple[int | None, str | None]:
    """Ayrık hasar olasılıklarına göre baskın hasar sınıfını döndürür."""
    vals = [p_none_sl, p_mod, p_ext, p_com]
    if any(pd.isna(v) for v in vals):
        return None, None
    code = int(np.nanargmax(vals))
    label = DAMAGE_CLASSES[code][1]
    return code, label


def fmt_pct(value) -> str:
    if pd.isna(value):
        return "-"
    return f"{100 * float(value):.1f}%"


def fmt_num(value, ndigits=3) -> str:
    if pd.isna(value):
        return "-"
    return f"{float(value):.{ndigits}f}"


def build_html_info(row: pd.Series, suffix: str, label: str | None) -> str:
    """QGIS Map Tips / popup için zengin HTML bilgi metni üretir."""
    scenario = "M6.2" if suffix == "62" else "M7.5"
    color = DAMAGE_LABEL_TO_COLOR.get(label or "", "#7f8c8d")
    mahalle = row.get(FIELD_NEIGHBORHOOD, "-")
    struct = row.get(FIELD_STRUCT, "-")
    stories = row.get(FIELD_STORIES, "-")
    year = row.get(FIELD_YEAR, "-")
    frag_id = row.get("frag_id", "-")

    return f"""
    <div style="font-family:Arial, sans-serif; font-size:12px; min-width:260px;">
      <div style="font-weight:bold; font-size:14px; margin-bottom:4px;">{scenario} Deprem Senaryosu</div>
      <div style="margin-bottom:6px;">
        <span style="display:inline-block; padding:3px 8px; border-radius:4px; background:{color}; color:#111; font-weight:bold;">
          {label or 'Eşleşme Yok'}
        </span>
      </div>
      <table style="border-collapse:collapse; width:100%;">
        <tr><td><b>Mahalle</b></td><td>{mahalle}</td></tr>
        <tr><td><b>Yapı tipi</b></td><td>{struct}</td></tr>
        <tr><td><b>Kat</b></td><td>{stories}</td></tr>
        <tr><td><b>Yapım yılı</b></td><td>{year}</td></tr>
        <tr><td><b>Fragility ID</b></td><td>{frag_id}</td></tr>
        <tr><td><b>Sa</b></td><td>{fmt_num(row.get(f'sa_{suffix}'))} g</td></tr>
        <tr><td><b>MDI</b></td><td>{fmt_num(row.get(f'mdi_{suffix}'))}</td></tr>
      </table>
      <hr/>
      <b>Aşma olasılıkları</b>
      <table style="border-collapse:collapse; width:100%;">
        <tr><td>P(DS ≥ Orta)</td><td>{fmt_pct(row.get(f'ex_mod_{suffix}'))}</td></tr>
        <tr><td>P(DS ≥ Ağır)</td><td>{fmt_pct(row.get(f'ex_ext_{suffix}'))}</td></tr>
        <tr><td>P(DS ≥ Çökme)</td><td>{fmt_pct(row.get(f'ex_com_{suffix}'))}</td></tr>
      </table>
      <hr/>
      <b>Ayrık hasar bandı olasılıkları</b>
      <table style="border-collapse:collapse; width:100%;">
        <tr><td>Hasarsız/Hafif</td><td>{fmt_pct(row.get(f'none_sl_{suffix}'))}</td></tr>
        <tr><td>Orta</td><td>{fmt_pct(row.get(f'p_mod_{suffix}'))}</td></tr>
        <tr><td>Ağır</td><td>{fmt_pct(row.get(f'p_ext_{suffix}'))}</td></tr>
        <tr><td>Çökme</td><td>{fmt_pct(row.get(f'p_com_{suffix}'))}</td></tr>
      </table>
    </div>
    """.strip()


def add_damage_class_and_popup_columns(buildings: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """HASAR_DURUMU ve HTML popup kolonlarını üretir."""
    for suffix in ["62", "75"]:
        dclass_codes = []
        dclass_labels = []
        html_infos = []

        for _, row in buildings.iterrows():
            code, label = classify_dominant_damage(
                row.get(f"none_sl_{suffix}"),
                row.get(f"p_mod_{suffix}"),
                row.get(f"p_ext_{suffix}"),
                row.get(f"p_com_{suffix}"),
            )
            dclass_codes.append(code if code is not None else np.nan)
            dclass_labels.append(label if label is not None else "Eşleşme Yok")
            html_infos.append(build_html_info(row, suffix, label))

        buildings[f"DCLASS_{suffix}"] = dclass_codes
        buildings[f"HASAR_DURUMU_{suffix}"] = dclass_labels
        buildings[f"HTML_INFO_{suffix}"] = html_infos

    return buildings


def damage_histogram(buildings: gpd.GeoDataFrame, suffix: str) -> pd.DataFrame:
    """Senaryo bazında 4 hasar sınıfına düşen bina sayılarını üretir."""
    col = f"HASAR_DURUMU_{suffix}"
    counts = buildings[col].value_counts(dropna=False).to_dict()
    rows = []
    for code, label, _ in DAMAGE_CLASSES:
        rows.append({
            "scenario": "M6.2" if suffix == "62" else "M7.5",
            "dclass": code,
            "hasar_durumu": label,
            "building_count": int(counts.get(label, 0)),
        })
    if counts.get("Eşleşme Yok", 0):
        rows.append({
            "scenario": "M6.2" if suffix == "62" else "M7.5",
            "dclass": -1,
            "hasar_durumu": "Eşleşme Yok",
            "building_count": int(counts.get("Eşleşme Yok", 0)),
        })
    return pd.DataFrame(rows)


def hex_to_qgis_rgba(hex_color: str) -> str:
    """#RRGGBB rengini QGIS QML'in beklediği R,G,B,A formatına çevirir."""
    color = hex_color.lstrip("#")
    if len(color) != 6:
        return "127,127,127,255"
    r = int(color[0:2], 16)
    g = int(color[2:4], 16)
    b = int(color[4:6], 16)
    return f"{r},{g},{b},255"

def write_qml_style(field_name: str, html_field_name: str, output_path: Path) -> None:
    """QGIS için kategorik hasar sınıfı stili yazar."""
    categories = []
    symbols = []
    for idx, (_, label, color) in enumerate(DAMAGE_CLASSES):
        categories.append(f'      <category render="true" symbol="{idx}" value="{label}" label="{label}"/>')
        symbols.append(
            f'      <symbol alpha="1" clip_to_extent="1" type="marker" name="{idx}">\n'
            f'        <layer enabled="1" pass="0" class="SimpleMarker" locked="0">\n'
            f'          <Option type="Map">\n'
            f'            <Option name="color" type="QString" value="{hex_to_qgis_rgba(color)}"/>\n'
            f'            <Option name="outline_color" type="QString" value="35,35,35,255"/>\n'
            f'            <Option name="outline_width" type="QString" value="0.2"/>\n'
            f'            <Option name="outline_width_unit" type="QString" value="MM"/>\n'
            f'            <Option name="size" type="QString" value="1.7"/>\n'
            f'            <Option name="size_unit" type="QString" value="MM"/>\n'
            f'            <Option name="name" type="QString" value="circle"/>\n'
            f'          </Option>\n'
            f'        </layer>\n'
            f'      </symbol>'
        )

    qml = (
        "<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>\n"
        "<qgis version=\"3.28\" styleCategories=\"Symbology|MapTips\">\n"
        f"  <renderer-v2 type=\"categorizedSymbol\" attr=\"{field_name}\" symbollevels=\"0\" enableorderby=\"0\" forceraster=\"0\">\n"
        "    <categories>\n" + "\n".join(categories) + "\n    </categories>\n"
        "    <symbols>\n" + "\n".join(symbols) + "\n    </symbols>\n"
        "    <source-symbol>\n      <symbol alpha=\"1\" clip_to_extent=\"1\" type=\"marker\" name=\"0\"/>\n    </source-symbol>\n"
        "  </renderer-v2>\n"
        f"  <mapTip>&lt;b&gt;Hasar Durumu:&lt;/b&gt; [% \"{field_name}\" %]&lt;br/&gt;[% \"{html_field_name}\" %]</mapTip>\n"
        "</qgis>\n"
    )
    output_path.write_text(qml, encoding="utf-8")


def write_qml_styles() -> None:
    write_qml_style("HASAR_DURUMU_62", "HTML_INFO_62", OUTPUT_QML_62)
    write_qml_style("HASAR_DURUMU_75", "HTML_INFO_75", OUTPUT_QML_75)


def reorder_columns_for_qgis(buildings: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Önemli sonuç kolonlarını QGIS öznitelik tablosunun başına taşır."""
    geom_col = buildings.geometry.name
    preferred = [
        "parid", "OBJECTID", FIELD_STRUCT, FIELD_YEAR, FIELD_STORIES, FIELD_NEIGHBORHOOD,
        "sa_62", "sa_75", "frag_id", "frag_available",
        "DCLASS_62", "HASAR_DURUMU_62", "DCLASS_75", "HASAR_DURUMU_75",
        "ex_mod_62", "ex_ext_62", "ex_com_62", "none_sl_62", "p_mod_62", "p_ext_62", "p_com_62", "mdi_62",
        "ex_mod_75", "ex_ext_75", "ex_com_75", "none_sl_75", "p_mod_75", "p_ext_75", "p_com_75", "mdi_75",
        "mdi_diff", "HTML_INFO_62", "HTML_INFO_75",
    ]
    front = [c for c in preferred if c in buildings.columns]
    rest = [c for c in buildings.columns if c not in front and c != geom_col]
    return buildings[front + rest + [geom_col]]


def validate_results(buildings: gpd.GeoDataFrame) -> list[str]:
    """Run sonrası temel tutarlılık kontrollerini yapar."""
    lines = []
    lines.append("VALIDASYON RAPORU")
    lines.append("=" * 70)
    lines.append(f"Satır sayısı: {len(buildings)}")
    lines.append(f"CRS: {buildings.crs}")
    geom_counts = {str(k): int(v) for k, v in buildings.geom_type.value_counts().items()}
    lines.append(f"Geometri tipi: {geom_counts}")
    lines.append(f"Boş geometri sayısı: {int(buildings.geometry.isna().sum() + buildings.geometry.is_empty.sum())}")
    lines.append("")

    for col in ["sa_62", "sa_75"]:
        vals = pd.to_numeric(buildings[col], errors="coerce")
        lines.append(f"{col}: valid={int(vals.notna().sum())}, min={vals.min():.6f}, mean={vals.mean():.6f}, max={vals.max():.6f}")
    lines.append("")

    frag_available = buildings.get("frag_available")
    if frag_available is not None:
        lines.append(f"Fragility mapping mevcut: {int(buildings['frag_id'].notna().sum())}")
        lines.append(f"Fragility CSV'de bulunan: {int(buildings['frag_available'].sum())}")
        lines.append(f"Eşleşme yok / kullanılamaz: {int((~buildings['frag_available']).sum())}")
    lines.append("")

    for suffix in ["62", "75"]:
        ex_mod = buildings[f"ex_mod_{suffix}"]
        ex_ext = buildings[f"ex_ext_{suffix}"]
        ex_com = buildings[f"ex_com_{suffix}"]
        finite_all = ex_mod.notna() & ex_ext.notna() & ex_com.notna()
        monotonic_viol = int(((ex_mod < ex_ext) | (ex_ext < ex_com)).fillna(False).sum())
        prob_sum = buildings[[f"none_sl_{suffix}", f"p_mod_{suffix}", f"p_ext_{suffix}", f"p_com_{suffix}"]].sum(axis=1, skipna=False)
        prob_sum_valid = prob_sum[prob_sum.notna()]
        max_err = float(np.max(np.abs(prob_sum_valid - 1.0))) if len(prob_sum_valid) else np.nan
        mdi = buildings[f"mdi_{suffix}"]
        mdi_out = int(((mdi < 0) | (mdi > 1)).fillna(False).sum())
        lines.append(f"Senaryo {suffix}:")
        lines.append(f"  Olasılık hesaplanan bina: {int(finite_all.sum())}")
        lines.append(f"  Monotonluk ihlali [ex_mod >= ex_ext >= ex_com]: {monotonic_viol}")
        lines.append(f"  Ayrık olasılık toplamı max hata: {max_err:.3e}")
        lines.append(f"  MDI 0-1 dışı değer sayısı: {mdi_out}")
        lines.append(f"  Hasar sınıfı dağılımı: {buildings[f'HASAR_DURUMU_{suffix}'].value_counts(dropna=False).to_dict()}")
        lines.append("")

    if "mdi_diff" in buildings.columns:
        vals = pd.to_numeric(buildings["mdi_diff"], errors="coerce")
        lines.append(f"mdi_diff: valid={int(vals.notna().sum())}, min={vals.min():.6f}, mean={vals.mean():.6f}, max={vals.max():.6f}")

    return lines

def main() -> None:
    print("[1/10] Zip dosyaları açılıyor...")
    unzip_if_needed(ZIP_62, UNZIP_DIR)
    unzip_if_needed(ZIP_75, UNZIP_DIR)
    unzip_if_needed(ZIP_FRAG, UNZIP_DIR)

    sa62_path = find_file(SA62_NAME)
    sa75_path = find_file(SA75_NAME)
    frag_csv_path = find_file(FRAGILITY_CSV_NAME)
    mapping_xml_path = find_file(MAPPING_XML_NAME)

    if not BUILDING_SHP.exists():
        raise FileNotFoundError(f"Bina shapefile bulunamadı: {BUILDING_SHP}")

    print("[2/10] Bina shapefile okunuyor...")
    buildings = read_building_inventory(BUILDING_SHP)

    required_fields = [FIELD_STRUCT, FIELD_STORIES, FIELD_YEAR]
    missing = [f for f in required_fields if f not in buildings.columns]
    if missing:
        raise ValueError(f"Bina verisinde gerekli alanlar eksik: {missing}")

    print("[3/10] 6.2 ve 7.5 senaryo rasterları binalara örnekleniyor...")
    buildings["sa_62"] = sample_raster_at_buildings(buildings, sa62_path)
    buildings["sa_75"] = sample_raster_at_buildings(buildings, sa75_path)

    print("[4/10] HAZTURK fragility mapping XML okunuyor...")
    mappings = read_mapping_xml(mapping_xml_path)
    if not mappings:
        raise ValueError("Mapping XML içinde geçerli fragility eşleştirmesi bulunamadı.")

    print("[5/10] Her bina için fragility ID atanıyor...")
    buildings["frag_id"] = buildings.apply(lambda row: match_fragility_id(row, mappings), axis=1)

    print("[6/10] HAZTURK fragility CSV okunuyor...")
    frag_table = load_fragility_table(frag_csv_path)
    buildings["frag_available"] = buildings["frag_id"].isin(frag_table.index)

    missing_ids = sorted(set(buildings["frag_id"].dropna()) - set(frag_table.index))
    if missing_ids:
        print("UYARI: Bazı fragility ID'leri 0.2 sec Sa CSV tablosunda bulunamadı:")
        print(", ".join(missing_ids[:30]))

    print("[7/10] M6.2 ve M7.5 için hasar olasılıkları hesaplanıyor...")
    buildings = calculate_for_scenario(buildings, frag_table, "62", "sa_62")
    buildings = calculate_for_scenario(buildings, frag_table, "75", "sa_75")
    buildings["mdi_diff"] = buildings["mdi_75"] - buildings["mdi_62"]

    print("[8/10] Türkçe hasar sınıfı ve HTML popup kolonları üretiliyor...")
    buildings = add_damage_class_and_popup_columns(buildings)

    print("[9/10] Hasar sınıfı histogramları hesaplanıyor...")
    print("\nM6.2 hasar sınıfı dağılımı:")
    print(damage_histogram(buildings, "62").to_string(index=False))
    print("\nM7.5 hasar sınıfı dağılımı:")
    print(damage_histogram(buildings, "75").to_string(index=False))

    print("[10/10] GeoPackage, QML stil ve özet dosyaları yazılıyor...")
    validation_lines = validate_results(buildings)
    OUTPUT_VALIDATION.write_text("\n".join(validation_lines), encoding="utf-8")
    buildings = reorder_columns_for_qgis(buildings)
    if OUTPUT_GPKG.exists():
        OUTPUT_GPKG.unlink()
    buildings.to_file(OUTPUT_GPKG, layer="damage_results", driver="GPKG")
    write_qml_styles()
    write_summary(buildings, frag_table)

    print("\nHESAPLAMA TAMAMLANDI")
    print(f"GeoPackage çıktı : {OUTPUT_GPKG}")
    print(f"Excel özet       : {OUTPUT_XLSX}")
    print(f"Metin raporu     : {OUTPUT_REPORT}")
    print(f"Validasyon raporu: {OUTPUT_VALIDATION}")
    print(f"QGIS stil 6.2    : {OUTPUT_QML_62}")
    print(f"QGIS stil 7.5    : {OUTPUT_QML_75}")
    print("\nQGIS'te açılacak ana katman:")
    print("  CIKTILAR_FINAL/beylikduzu_damage_scenarios_final.gpkg -> layer: damage_results")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nHATA: {exc}", file=sys.stderr)
        raise
