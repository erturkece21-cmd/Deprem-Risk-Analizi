# Fragility Curve Matching Model with GIS for Earthquake Risk Analysis

A GIS-based framework that estimates **building-level earthquake damage** for the Beylikdüzü district of Istanbul by matching every building to a **HAZTURK fragility curve** and evaluating it against scenario ground-motion fields.

Undergraduate design project (GEO 4901E / GEO 4902E), Department of Geomatics Engineering, Istanbul Technical University — June 2026.

---

## Overview

The model answers, for each individual building: *how likely is it to suffer moderate, extensive, or complete structural damage in a given earthquake?* It is applied to two scenarios on the Main Marmara Fault — a moderate **Mw 6.2** and a large **Mw 7.5** event — and compares the results spatially across ~18,500 buildings.

Three data layers are integrated:

- **Exposure** — a building inventory (structural type, storeys, construction year, neighbourhood).
- **Hazard** — scenario ground-motion rasters (0.2 s spectral acceleration).
- **Vulnerability** — HAZTURK fragility curves plus a classification / mapping ruleset.

## Study Area

Beylikdüzü is a coastal district on the European side of Istanbul, close to the Main Marmara Fault — the most significant seismic source threatening the city. Its building stock is dominated by relatively recent reinforced-concrete structures, and the coastal neighbourhoods sit on softer ground that amplifies shaking. The inventory covers ten neighbourhoods.

## Data (Inputs)

| Layer | Description |
|-------|-------------|
| **Building inventory** | ESRI shapefile, **18,554 buildings** as points, WGS 84 (EPSG:4326). Attributes used: `struct_typ`, `no_stories`, `year_built`, `Mahalle`. Hazus structural classes; ~97% reinforced concrete (C3 56%, C2 41%). |
| **Scenario rasters** | Two ESRI ASCII grids of **0.2 s spectral acceleration (Sa)** — Mw 6.2 and Mw 7.5 — 1123 × 450 cells, ~150 m resolution, WGS 84, nodata −9999. |
| **Fragility library** | HAZTURK CSV (Hazus adapted to the Turkish stock); filtered to 0.2 s Sa + structural damage → **128 fragility functions**, each lognormal with ln(median) and β per damage state. |
| **Mapping rules** | XML with **86 rules** linking structural type + height class (1–3 / 4–7 / 8+) + construction period (≤1975 / 1976–97 / 1998–2006 / >2006) to a fragility ID. |

> **Note:** the input datasets are **not included** in this repository (size and data-licensing). The HAZTURK fragility library, mapping rules and scenario ground-motion fields were provided by the project advisor; the building inventory derives from the official Istanbul building database.

## Methodology

For each building:

1. **Fragility assignment** — building attributes are tested against the 86 mapping rules; the first fully-matching rule sets the fragility ID (18,553 of 18,554 buildings matched).
2. **Hazard sampling** — the Sa value is sampled from each scenario raster at the building location (with on-the-fly CRS transformation when needed).
3. **Exceedance probabilities** — from the lognormal fragility function:

   `P(DS ≥ ds | IM = x) = Φ[(ln(x) − θ) / β]`

   where θ = ln(median capacity) and β = logarithmic standard deviation for each damage state.
4. **Discrete damage-state probabilities** — obtained by successive differences (with monotonicity enforced so no probability is negative):
   - `P(None/Slight) = 1 − P(≥Moderate)`
   - `P(Moderate)    = P(≥Moderate) − P(≥Extensive)`
   - `P(Extensive)   = P(≥Extensive) − P(≥Complete)`
   - `P(Complete)    = P(≥Complete)`
5. **Mean Damage Index (MDI)** — `MDI = [2·P(Moderate) + 3·P(Extensive) + 4·P(Complete)] / 4`, on a 0–1 scale.
6. **Damage class** — the damage state with the highest probability:

   | Code | Class (TR) | Meaning | Colour |
   |------|------------|---------|--------|
   | 0 | Hasarsız / Hafif | None / Slight | 🟢 Green |
   | 1 | Orta | Moderate | 🟡 Yellow |
   | 2 | Ağır | Extensive | 🟠 Orange |
   | 3 | Çökme | Complete | 🔴 Red |

## Results (highlights)

| Metric | Mw 6.2 | Mw 7.5 |
|--------|:------:|:------:|
| Mean Sa at buildings (g) | 0.24 | 1.12 |
| Dominant state — None/Slight | 18,553 | 2 |
| Dominant state — Moderate | 0 | 12,394 |
| Dominant state — Extensive | 0 | 6,149 |
| Dominant state — Complete | 0 | 8 |
| Mean damage index | 0.18 | 0.52 |

Under the Mw 6.2 scenario the stock stays almost undamaged; under Mw 7.5 damage becomes widespread, with the highest collapse risk concentrated in the western and southern coastal neighbourhoods (Gürpınar, Dereağzı, Yakuplu). The building-by-building MDI increase never falls below 0.22, and the spatial pattern agrees with the official IBB (2020) earthquake loss estimates for the district.

## Outputs

A GeoPackage layer that keeps every original building attribute and appends **27 result fields** for both scenarios (suffixes `_62` / `_75`): sampled `sa`, `frag_id`, exceedance probabilities (`ex_mod/ext/com`), discrete probabilities (`none_sl`, `p_mod/ext/com`), `mdi`, dominant `DCLASS` with a Turkish `HASAR` label, `mdi_diff`, and ready-made HTML pop-up strings for the map. QML styles are produced for direct visualisation in QGIS.

## Tech Stack

**Python** · GeoPandas · Rasterio · pandas · NumPy · SciPy · **QGIS** (GeoPackage / QML styling)

## How to Run

```
pip install geopandas rasterio pandas numpy scipy openpyxl pyogrio
python Bitirme_kodu.py
```

Place the input files (building shapefile, the two scenario rasters, and the HAZTURK CSV + mapping XML) in the project folder. The main output layer to open in QGIS is `beylikduzu_damage_scenarios_final.gpkg` (layer `damage_results`).

> The project was originally implemented as a **QGIS Processing algorithm** inside the QGIS Graphical Modeler; this repository provides a standalone Python (GeoPandas / Rasterio) implementation of the same model.

## Authors

- **Ece Ertürk** — Geomatics Engineering, İTÜ
- **Şevval Kuşaksız** — Geomatics Engineering, İTÜ

Design Project (GEO 4901E / GEO 4902E) · Advisor: **Prof. Dr. Himmet Karaman** · Co-Advisor: **Prof. Dr. Turan Erden** · June 2026
