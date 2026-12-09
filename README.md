# Fair and effective decarbonization of shared fishing fleets: lessons for environmental capacity management

**Authors:** Sezgin Tunca$^{1,*}$, Zafer Tosunoğlu$^2$  
**Affiliations:**  
$^1$ Department of Business and Sustainability, University of Southern Denmark, Campusvej 55, 5230 Odense M, Denmark  
$^2$ Faculty of Fisheries, Ege University, 35040 Izmir, Türkiye  
**Target Journal:** *Journal of Environmental Management* (Elsevier)  
**Corresponding Author:** Dr. Sezgin Tunca (`sezgin.tunca@gmail.com`)

---

## Overview

This repository provides the clean, reproducible Python codebase (six core analytical modules, **zero datasets**) supporting the manuscript:

> **Fair and effective decarbonization of shared fishing fleets: lessons for environmental capacity management**

The pipeline integrates ship-resistance power scaling, quasi-experimental policy evaluation of the 2014 European Common Fisheries Policy capacity reform, cross-scale operational fuel accounting and structural attribution, equity-constrained multi-objective fleet optimization, ten-year calibrated behavioral simulation with global sensitivity analysis, and five-module component-removal testing across 67,666 motorized fishing vessels in 24 Mediterranean and Black Sea coastal states.

---

## Repository Structure

```text
fair-fleet-decarbonization-capacity-management/
├── README.md
├── requirements.txt
├── LICENSE
├── .gitignore
└── scripts/
    ├── s01_hydrodynamic_validation.py       # Hydrodynamic power-tonnage scaling, material models & basin validation
    ├── s02_did_causal_robustness.py         # Quasi-experimental Difference-in-Differences & event-study diagnostics
    ├── s03_emissions_validation_and_ml.py   # Operational fuel accounting, 13-benchmark validation & fleet clustering
    ├── s04_exact_momilp_and_benchmarks.py   # Exact equity-constrained multi-objective fleet optimization & benchmarks
    ├── s05_abm_calibrated_sobol.py          # Ten-year behavioral fleet simulation & 2,304-run global sensitivity
    └── s06_ablation_study.py                # Five-module component-removal experiments (static & dynamic)
```

---

## Data Sources & Acquisition

**Important:** No raw or derived vessel-level, landings, or economic datasets are distributed in this repository. All underlying inputs are publicly accessible from the authoritative institutional sources listed below:

| Dataset / Benchmark | Source & Coverage | Access URL / Reference |
| :--- | :--- | :--- |
| **GFCM Fleet Register** | Vessel-level records (length, gross tonnage, certified engine power, gear, build year, material, port) across Mediterranean & Black Sea contracting parties | <https://www.fao.org/gfcm/data/fleet/en> |
| **FAO FishStatJ Capture Production** | Regional marine capture landings by country and species group for fuel-intensity normalization | <https://www.fao.org/fishery/en/statistics/software/fishstatj> |
| **EU STECF Annual Economic Reports (AER 22-06, 23-07, 24-03/24-07)** & **EC COM(2023) 100 final** | Official EU Mediterranean, Italian, Spanish, Croatian, French, and Cypriot fleet fuel consumption, fuel cost shares, and operating profit margins | <https://stecf.jrc.ec.europa.eu/reports/economic> |
| **Italian Trawl Segment Fuel Audits** | Flow-meter fuel benchmarks for Italian otter and Adriatic beam trawlers (12–40 m) | Sala et al. (2022), *Scientific Data* 9, 428 (`10.1038/s41597-022-01532-x`) |
| **Croatian Purse-Seiner Telemetry** | Vessel-level fuel consumption records for Adriatic purse seiners (480–526 kW, 221 kW) | Koričan et al. (2023b), *Journal of Cleaner Production* 428, 139393 (`10.1016/j.jclepro.2023.139393`) |

---

## Reproducibility & Execution Order

1. **Install Python dependencies** (Python 3.10+ recommended):

```bash
pip install -r requirements.txt
```

2. **Place downloaded raw inputs** in the expected local directory layout (`data/` and `results/` relative to the repository root, as referenced by `scripts/s01`–`s06`).

3. **Run the six analytical modules sequentially:**

```bash
python3 scripts/s01_hydrodynamic_validation.py
python3 scripts/s02_did_causal_robustness.py
python3 scripts/s03_emissions_validation_and_ml.py
python3 scripts/s04_exact_momilp_and_benchmarks.py
python3 scripts/s05_abm_calibrated_sobol.py
python3 scripts/s06_ablation_study.py
```

---

## Citation

If you use this codebase, please cite:

> Tunca, S., Tosunoğlu, Z. *Fair and effective decarbonization of shared fishing fleets: lessons for environmental capacity management*. Submitted to *Journal of Environmental Management*.

---

## License

This codebase is released under the **MIT License** (see `LICENSE`).
