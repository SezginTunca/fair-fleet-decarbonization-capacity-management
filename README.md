# Mitigating atmospheric marine pollution from shared fishing fleets: multi-pollutant baselines, equity-constrained optimization, and behavioral dynamics across the Mediterranean and Black Sea

**Target Journal:** *Marine Pollution Bulletin* (Elsevier)

---

## Overview

This repository provides the clean, reproducible Python codebase (eight core analytical modules, **zero datasets**) supporting the manuscript:

> **Mitigating atmospheric marine pollution from shared fishing fleets: multi-pollutant baselines, equity-constrained optimization, and behavioral dynamics across the Mediterranean and Black Sea**

Analyzing 67,666 parameterized motorized fishing vessels across 24 Mediterranean and Black Sea coastal states, the pipeline integrates ship-resistance power scaling (`s01`), quasi-experimental policy evaluation of the 2014 European Common Fisheries Policy capacity reform (`s02`), cross-scale operational fuel accounting and structural attribution (`s03`), equity-constrained multi-objective fleet optimization (`s04`), ten-year calibrated behavioral simulation with global sensitivity analysis (`s05`), five-module component-removal testing (`s06`), downstream MARPOL Annex VI multi-pollutant inventory, Mediterranean SOx Emission Control Area (ECA) boundary analysis, spatial GSA/port hotspot mapping, and multi-pollutant co-benefits (`s03b`), plus four-source external empirical validation (`s03c`) combining Global Fishing Watch (GFW) v3.0 satellite-AIS tracking, OECD Fisheries Support Estimate (FSE) subsidies, EU Infringement Procedure (`euip`) marine-pollution cases, and World Bank ambient PM2.5 and income data.

---

## Repository Structure

```text
fair-fleet-decarbonization-capacity-management/
├── README.md
├── requirements.txt
├── LICENSE
├── .gitignore
└── scripts/
    ├── s01_hydrodynamic_validation.py          # Hydrodynamic power-tonnage scaling, material models & basin validation
    ├── s02_did_causal_robustness.py            # Quasi-experimental Difference-in-Differences & event-study diagnostics
    ├── s03_emissions_validation_and_ml.py      # Operational fuel accounting, 13-benchmark validation & fleet clustering
    ├── s03b_multipollutant_marine_inventory.py # MARPOL Annex VI multi-pollutant inventory, ECA boundaries & spatial hotspots
    ├── s03c_ais_fiscal_compliance_validation.py# External GFW v3.0 AIS, OECD FSE, EUIP & World Bank PM2.5 validation
    ├── s04_exact_momilp_and_benchmarks.py      # Exact equity-constrained multi-objective fleet optimization & benchmarks
    ├── s05_abm_calibrated_sobol.py             # Ten-year behavioral fleet simulation & 2,304-run global sensitivity
    └── s06_ablation_study.py                   # Five-module component-removal experiments (static & dynamic)
```

---

## Data Sources & Acquisition

**Important:** No raw or derived vessel-level, landings, AIS, fiscal, legal, or economic datasets are distributed in this repository. All underlying inputs are publicly accessible from the authoritative institutional sources listed below:

| Dataset / Benchmark | Source & Coverage | Access URL / Reference |
| :--- | :--- | :--- |
| **GFCM Fleet Register** | Vessel-level records (length, gross tonnage, certified engine power, gear, build year, material, port, MMSI) across Mediterranean & Black Sea contracting parties | <https://www.fao.org/gfcm/data/fleet/en> |
| **FAO FishStatJ Capture Production** | Regional marine capture landings by country and species group for fuel-intensity normalization | <https://www.fao.org/fishery/en/statistics/software/fishstatj> |
| **EU STECF Annual Economic Reports (AER 22-06, 23-07, 24-03/24-07)** & **EC COM(2023) 100 final** | Official EU Mediterranean, Italian, Spanish, Croatian, French, and Cypriot fleet fuel consumption, fuel cost shares, and operating profit margins | <https://stecf.jrc.ec.europa.eu/reports/economic> |
| **Italian Trawl Segment Fuel Audits** | Flow-meter fuel benchmarks for Italian otter and Adriatic beam trawlers (12–40 m) | Sala et al. (2022), *Scientific Data* 9, 428 (`10.1038/s41597-022-01532-x`) |
| **Croatian Purse-Seiner Telemetry** | Vessel-level fuel consumption records for Adriatic purse seiners (480–526 kW, 221 kW) | Koričan et al. (2023b), *Journal of Cleaner Production* 428, 139393 (`10.1016/j.jclepro.2023.139393`) |
| **IMO Fourth GHG Study (2020), EMEP/EEA (2023) & IMO Res. MEPC.361(79)** | Marine distillate MGO emission factors (CO2, CH4, N2O, Tier 0/I/II NOx, SOx, PM10, PM2.5, BC) and Mediterranean SOx ECA boundary (embedded as constants in `s03b`) | <https://www.imo.org> / <https://www.eea.europa.eu> |
| **Global Fishing Watch (GFW) v3.0 Fishing Vessels** | Satellite-AIS vessel identities (`fishing-vessels-v3.csv`), annual active and fishing hours, and inferred engine power (2012–2024) | Zenodo (`10.5281/zenodo.14982712`) |
| **OECD Fisheries Support Estimate (FSE)** | Government financial transfers to fisheries (fuel support, vessel buyouts, modernization, MCS) across Mediterranean OECD states (`OECD_FSE_Fisheries_Support_Panel_Raw.csv`) | <https://data-explorer.oecd.org> |
| **EU Infringement Procedure Database (`euip`)** | European Commission infringement cases and formal decisions covering Fuel Sulphur Directives, MSFD, and ship/port pollution (`infringements_raw.csv`) | Fjelstul, <https://github.com/jfjelstul/euip> |
| **World Bank Open Data API** | National ambient PM2.5 exposure (`EN.ATM.PM25.MC.M3`) and GDP per capita (`NY.GDP.PCAP.CD`) across all 24 coastal states (fetched live and cached to `data/wb_pm25_gdp_24states.csv`) | <https://api.worldbank.org/v2> |

---

## Reproducibility & Execution Order

1. **Install Python dependencies** (Python 3.10+ recommended):

```bash
pip install -r requirements.txt
```

2. **Place downloaded raw inputs** in the expected local directory layout (`data/` and `results/` relative to the repository root, as referenced by `scripts/s01`–`s06` and `s03b`). For `s03c`, place `fishing-vessels-v3.csv`, `OECD_FSE_Fisheries_Support_Panel_Raw.csv`, and `infringements_raw.csv` in `data/external/` (or pass custom locations via `EXTERNAL_DATA_DIR`, `GFW_V3_PATH`, `OECD_FSE_PATH`, and `EUIP_PATH`).

3. **Run the eight analytical modules in dependency order** (`s03b` depends on outputs of `s03`, `s04`, and `s05`; `s03c` depends on outputs of `s03`, `s04`, and `s03b`):

```bash
python3 scripts/s01_hydrodynamic_validation.py
python3 scripts/s02_did_causal_robustness.py
python3 scripts/s03_emissions_validation_and_ml.py
python3 scripts/s04_exact_momilp_and_benchmarks.py
python3 scripts/s05_abm_calibrated_sobol.py
python3 scripts/s06_ablation_study.py
python3 scripts/s03b_multipollutant_marine_inventory.py
python3 scripts/s03c_ais_fiscal_compliance_validation.py
```

---

## License

This codebase is released under the **MIT License** (see `LICENSE`).
