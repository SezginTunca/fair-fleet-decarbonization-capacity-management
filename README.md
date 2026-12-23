# Wetted-surface propulsion scaling and multi-objective fleet optimization cut exhaust emissions by two-thirds across Mediterranean and Black Sea fishing vessels

---

## Overview

This repository provides the reproducible Python codebase (**8 core analytical scripts, zero datasets**) supporting the manuscript:

> **Wetted-surface propulsion scaling and multi-objective fleet optimization cut exhaust emissions by two-thirds across Mediterranean and Black Sea fishing vessels**

Analyzing 67,666 parameterized motorized fishing vessels across 24 Mediterranean and Black Sea coastal states, 31 GFCM Geographical Subareas (GSAs), and 938 geocoded ports, the pipeline integrates:

- **Wetted-surface propulsion scaling (`s01`):** sub-linear power–tonnage scaling (trawl $`\hat{\gamma} = 0.6188`$, purse seine $0.6415$, passive $0.7087$), volumetric hull fullness, construction material models ($N = 35,346$), Froude-number regimes, and Leave-One-Basin-Out validation.
- **Quasi-experimental policy evaluation (`s02`):** Two-Way Fixed Effects Difference-in-Differences and dynamic event-study diagnostics of the 2014 EU Common Fisheries Policy capacity reform ($N = 32,034$ non-imputed builds).
- **Validated fuel, CO₂, and structural attribution (`s03`):** unified Operational Tier-2 inventory ($`3,064.94\text{ kt CO}_2\text{ yr}^{-1}`$; $`r = 0.9843`$ across 13 EU STECF AER and vessel-telemetry benchmarks), 6D GMM vessel typologies ($k = 4$), and non-circular TreeSHAP feature attribution.
- **MARPOL Annex VI multi-pollutant inventory and ECA analysis (`s03b`):** CO₂, non-CO₂ GHGs (CO₂e), engine-tier NOₓ (Tier 0/I/II), SOₓ, PM₁₀, PM₂.₅, and Black Carbon (BC); May 2025 Mediterranean SOₓ ECA boundary comparison (IMO Res. MEPC.361(79)); spatial GSA/port hotspot mapping; and multi-pollutant abatement co-benefits.
- **Four-source external empirical validation (`s03c`):** Global Fishing Watch (GFW) v3.0 satellite-AIS vessel tracking, OECD Fisheries Support Estimate (FSE) subsidies, EU Infringement Procedure (`euip`) marine-pollution cases, and World Bank ambient $\text{PM}_{2.5}$ and income data.
- **Exact equity-constrained multi-objective optimization (`s04`):** HiGHS branch-and-cut MOMILP (89,587 binary variables) enforcing national exit limits ($\Omega_c \le 20\%$) and artisanal safeguards ($\le 10\%$), cutting $`2,082.2\text{ kt CO}_2`$ ($67.9\%$) and $`37.74\text{ kt NO}_x`$ ($69.6\%$) at a €300M budget.
- **Calibrated ten-year behavioral simulation and global sensitivity (`s05`):** endogenous 2026–2035 Agent-Based Model (ABM) calibrated to STECF AER gear shares and operating margins, paired with a 2,304-run Saltelli–Sobol variance decomposition across 8 structural parameters.
- **Five-module ablation testing (`s06`):** static (€300M MILP) and dynamic (30-seed 10-year ABM) component-removal experiments isolating each modeling module's marginal contribution.

---

## Repository Structure

```text
fair-fleet-decarbonization-capacity-management/
├── README.md
├── requirements.txt
├── LICENSE
├── .gitignore
└── scripts/
    ├── s01_hydrodynamic_validation.py           # Hydrodynamic power-tonnage scaling, material models & basin validation
    ├── s02_did_causal_robustness.py             # Quasi-experimental Difference-in-Differences & event-study diagnostics
    ├── s03_emissions_validation_and_ml.py       # Operational fuel accounting, 13-benchmark validation & fleet clustering
    ├── s03b_multipollutant_marine_inventory.py  # MARPOL Annex VI multi-pollutant inventory, ECA boundaries & hotspots
    ├── s03c_ais_fiscal_compliance_validation.py # External GFW v3.0 AIS, OECD FSE, EUIP & World Bank PM2.5 validation
    ├── s04_exact_momilp_and_benchmarks.py       # Exact equity-constrained multi-objective fleet optimization & benchmarks
    ├── s05_abm_calibrated_sobol.py              # Ten-year behavioral fleet simulation & 2,304-run global sensitivity
    └── s06_ablation_study.py                    # Five-module component-removal experiments (static & dynamic)
```

---

## Equation-to-Code Alignment Matrix

Mapping of main-text equations (`Eq. 1`–`Eq. 5`) and supplementary equations (`Eq. S1`–`Eq. S12`) to their computational implementations in `scripts/`.

| Eq. | Concept / Mathematical Form | Section | Implementation Script | Core Variables & Key Output |
| :--- | :--- | :--- | :--- | :--- |
| Eq. (1) | Power-law wetted-surface scaling ($`kW_i = \alpha_g GT_i^{\gamma_g} \exp(u_i)`$) | Main Section 2.2 | `scripts/s01_hydrodynamic_validation.py` | `ln_kw ~ ln_gt` per gear (`trawl` $`\hat{\gamma}=0.6188`$, `purse_seine` $0.6415$, `passive` $0.7087$) |
| Eq. (2) | Operational Tier-2 fuel & $\text{CO}_2$ accounting ($`E_i = kW_i \cdot LF_j \cdot HR_k \cdot SFC(\text{Age}_i) \cdot EF_{\text{CO}_2} \cdot 10^{-3}`$) | Main Section 2.4 | `scripts/s03_emissions_validation_and_ml.py` | Baseline $`3,064.94\text{ kt CO}_2\text{ yr}^{-1}`$ (956.00 kt / 1,160.96 ML MGO); $r = 0.9843$ vs. 13 benchmarks |
| Eq. (3) | MARPOL Annex VI multi-pollutant exhaust accounting (NOₓ, SOₓ, PM₂.₅, PM₁₀, BC, CO₂e) | Main Section 2.4 | `scripts/s03b_multipollutant_marine_inventory.py` | 54.204 kt NOₓ (49.5% Tier 0), SOₓ $`6.823 \to 3.341\text{ kt}`$ post-Med ECA, 1.401 kt PM₂.₅, 0.363 kt BC |
| Eq. (4) | MOMILP tri-objective vector ($f_1$: remaining $\text{CO}_2$, $f_2$: public outlay, $f_3$: decommissioned $GT$) | Main Section 2.5 | `scripts/s04_exact_momilp_and_benchmarks.py` | HiGHS branch-and-cut (89,587 binary vars); €300M cut $`2,082.2\text{ kt CO}_2`$ (67.9%), $`37.74\text{ kt NO}_x`$ (69.6%) |
| Eq. (5) | ABM endogenous steaming-hour effort adjustment ($`h_{i,t} \in [0.55, 1.40] h_{i,0}`$) | Main Section 2.6 | `scripts/s05_abm_calibrated_sobol.py` | +4.94% 2026 Static Heuristic rebound vs. −13.65% 2035 Coordinated Transition adjustment |
| Eq. (S1) | Extended geometry & vessel-material specification ($`\ln kW_i = \beta_0 + \gamma \ln GT_i + \delta \ln \psi_{V,i} + \mu_{\text{gear1}} + \delta_{\text{mat}}`$) | Supplementary Section S2.1 | `scripts/s01_hydrodynamic_validation.py` | `H2_ISSCFG` ($N = 67,666$, $R^2 = 0.7148$, CV $R^2 = 0.7145$); `H3_MatSub` ($N = 35,346$, $R^2 = 0.7277$) |
| Eq. (S2) | Hydrodynamic power residual & excess power ratio ($`\Delta EII_i = \ln kW_i - \ln \hat{kW}_{i,\text{hydro}}`$; $`EPR_i = \exp(\Delta EII_i)`$) | Supplementary Section S2.1 | `scripts/s01_hydrodynamic_validation.py` | `residual_eii_v3`, `epr_v3` written to `results/hydrodynamic_v3_metrics.parquet` |
| Eq. (S3) | Two-Way Fixed Effects (TWFE) DiD for 2014 EU CFP ($`\Delta EII_{i,c,t} = \alpha_c + \lambda_t + \beta_{\text{DiD}}(\text{EU}_c \times \text{Post2014}_t) + \mathbf{X}_i'\boldsymbol{\Phi}`$) | Supplementary Section S2.1 | `scripts/s02_did_causal_robustness.py` | Non-imputed cohort ($N = 32,034$, $`\hat{\beta} = -0.2294`$, GSA $p = 0.0122$); Trawl $`\hat{\beta} = -0.2321`$ ($p = 0.0011$) |
| Eq. (S4) | Dynamic event-study specification (2-year construction bins, ref $k = -1$: 2012–2013) | Supplementary Section S2.1 | `scripts/s02_did_causal_robustness.py` | Joint 2006–2011 pre-trend Wald $F$-test ($p = 0.220$ pooled, $p = 0.702$ trawl) |
| Eq. (S5) | Bounded age-dependent specific fuel consumption ($`SFC(\text{Age}_i) = \text{clip}(0.22[1 + 0.0035 \text{Age}_i], 0.20, 0.28)`$) | Supplementary Section S2.1 | `scripts/s03_emissions_validation_and_ml.py` | `sfc_tier2`; propagated via 10,000-draw Monte Carlo (95% interval 2.180–4.599 Mt) |
| Eq. (S6) | 6D Gaussian Mixture Model typology density ($`p(\mathbf{z}_i \mid \boldsymbol{\Theta})`$) | Supplementary Section S2.1 | `scripts/s03_emissions_validation_and_ml.py` | `GaussianMixture(n_components=4)` on 6 standardized geometric features |
| Eq. (S7) | Exact game-theoretic TreeSHAP marginal feature attribution ($`\phi_j(f, \mathbf{x}_i)`$) | Supplementary Section S2.1 | `scripts/s03_emissions_validation_and_ml.py` | `shap.TreeExplainer(xgb_a)` on strictly non-power predictors (CV $R^2 = 0.3849$; fullness 16.6%) |
| Eq. (S8) | MOMILP vessel exclusivity, national exit limit ($\Omega_c \le 20\%$), and artisanal safeguard ($\le 10\%$) | Supplementary Section S2.1 | `scripts/s04_exact_momilp_and_benchmarks.py` | Max national loss 20.0% (Gini 0.098 vs. 0.324); equity carbon cost 96.3 kt (3.1%) |
| Eq. (S9) | ABM endogenous vessel operating profit ($\pi_{i,t}$) with effort elasticity (0.65) and Schaefer CPUE recovery | Supplementary Section S2.1 | `scripts/s05_abm_calibrated_sobol.py` | Calibrated to STECF AER gear shares and margins; 2035 margin +11.30% |
| Eq. (S10) | Saltelli–Sobol first-order ($S_{1,j}$) and total-order ($S_{T,j}$) sensitivity indices | Supplementary Section S2.1 | `scripts/s05_abm_calibrated_sobol.py` | `SALib` 2,304 evaluations across 8 parameters; $`\psi_{\text{tax}}`$ ($S_1 = 0.557, S_T = 0.548$) and $`\Delta P_{\text{fuel}}`$ ($S_T = 0.257$) |
| Eq. (S11) | Component-removal marginal KPI differential ($\Delta \text{KPI}_m$) | Supplementary Section S2.1 | `scripts/s06_ablation_study.py` | 5-module component-removal test across €300M MILP and 30-seed 10-year ABM |
| Eq. (S12) | Multi-pollutant MGO mass closure, MARPOL Tier 0/I/II $\text{NO}_x$, ECA $\text{SO}_x$/PM, BC, and IPCC AR6 $\text{CO}_2\text{e}$ | Supplementary Section S2.1 | `scripts/s03b_multipollutant_marine_inventory.py` | Exact 0.0000 $\text{CO}_2$ mass closure and 2,082.18 kt MOMILP parity |

---

## Data Sources & Acquisition

**Important:** No raw or derived vessel-level, landings, AIS, fiscal, legal, or economic datasets are distributed in this repository. All underlying inputs are publicly accessible from the authoritative institutional sources listed below:

| Dataset / Benchmark | Source & Coverage | Access URL / Reference |
| :--- | :--- | :--- |
| **GFCM Fleet Register** | Vessel-level records (length, gross tonnage, certified engine power, gear, build year, material, port, MMSI) across Mediterranean & Black Sea contracting parties | <https://www.fao.org/gfcm/data/fleet/en> |
| **FAO FishStatJ Capture Production** | Regional marine capture landings by country and species group for fuel-intensity normalization | <https://www.fao.org/fishery/en/statistics/software/fishstatj> |
| **EU STECF Annual Economic Reports (AER 22-06, 23-07, 24-03/24-07)** & **EC COM(2023) 100 final** | Official EU Mediterranean, Italian, Spanish, Croatian, French, and Cypriot fleet fuel consumption, fuel cost shares, and operating profit margins | <https://stecf.jrc.ec.europa.eu/reports/economic> |
| **Italian Trawl Segment Fuel Audits** | Flow-meter fuel benchmarks for Italian otter and Adriatic beam trawlers (12–40 m) | Sala et al. (2022), DOI: `10.1038/s41597-022-01532-x` |
| **Croatian Purse-Seiner Telemetry** | Vessel-level fuel consumption records for Adriatic purse seiners (480–526 kW, 221 kW) | Koričan et al. (2023b), DOI: `10.1016/j.jclepro.2023.139393` |
| **IMO Fourth GHG Study (2020), EMEP/EEA (2023) & IMO Res. MEPC.361(79)** | Marine distillate MGO emission factors (CO₂, CH₄, N₂O, Tier 0/I/II NOₓ, SOₓ, PM₁₀, PM₂.₅, BC) and Mediterranean SOₓ ECA boundary (embedded as constants in `s03b`) | <https://www.imo.org> / <https://www.eea.europa.eu> |
| **Global Fishing Watch (GFW) v3.0 Fishing Vessels** | Satellite-AIS vessel identities (`fishing-vessels-v3.csv`), annual active and fishing hours, and inferred engine power (2012–2024) | Zenodo (`10.5281/zenodo.14982712`) |
| **OECD Fisheries Support Estimate (FSE)** | Government financial transfers to fisheries (fuel support, vessel buyouts, modernization, MCS) across Mediterranean OECD states (`OECD_FSE_Fisheries_Support_Panel_Raw.csv`) | <https://data-explorer.oecd.org> |
| **EU Infringement Procedure Database (`euip`)** | European Commission infringement cases and formal decisions covering Fuel Sulphur Directives, MSFD, and ship/port pollution (`infringements_raw.csv`) | Fjelstul, <https://github.com/jfjelstul/euip> |
| **World Bank Open Data API** | National ambient $\text{PM}_{2.5}$ exposure (`EN.ATM.PM25.MC.M3`) and GDP per capita (`NY.GDP.PCAP.CD`) across all 24 coastal states (fetched live and cached to `data/wb_pm25_gdp_24states.csv`) | <https://api.worldbank.org/v2> |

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
