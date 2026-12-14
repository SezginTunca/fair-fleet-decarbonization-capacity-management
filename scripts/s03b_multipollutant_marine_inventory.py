#!/usr/bin/env python3
"""
s03b_multipollutant_marine_inventory.py
=========================================
Downstream Multi-Pollutant Marine Air-Pollution Inventory & Spatial Hotspot Module
for Marine Pollution Bulletin (Elsevier).

Preserves all s01-s06 outputs untouched while computing from the exact validated
Operational Tier-2 fuel inventory (results/fleet_v3_master.parquet, N = 67,666):
  1. Exhaust pollutants: CO2, non-CO2 GHGs (CH4, N2O -> CO2e via IPCC AR6 GWP100),
     MARPOL Annex VI engine-tier NOx (Tier 0 pre-2000, Tier I 2000-2010, Tier II 2011+
     for MSD >= 18m and HSD < 18m), SOx (as SO2), PM10, PM2.5, and Black Carbon (BC).
  2. Regulatory ECA boundary comparison under IMO Resolution MEPC.361(79):
       - Pre-2025 Asymmetric Baseline (EU 0.10% S MGO vs. non-EU 0.50% S cap)
       - Post-May 2025 Med SOx ECA (GSAs 1-27 at 0.10% S; GSAs 28-30 Marmara/Black/Azov
         outside the Dardanelles boundary: EU Bulgaria/Romania 0.10% S coastal MGO,
         non-EU GSAs 28-30 at 0.50% S)
       - Full Basin 0.10% S ECA Extension (extending 0.10% S to GSAs 28-30)
  3. Non-imputed build-year sensitivity check for MARPOL NOx tiers.
  4. Spatial marine air-pollution hotspots across all 24 countries, 31 GFCM GSAs,
     5 GFCM subregions, and 938+ geocoded ports.
  5. Exact vessel-level multi-pollutant co-benefits from the €300M equity-constrained
     MOMILP (asserting exact parity with s04's 2,082.18 kt CO2 abatement) and
     2026-2035 ABM trajectory co-benefits.
"""

import os
import sys
import json
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(BASE_DIR, "scripts")
DATA_DIR = os.path.join(BASE_DIR, "data")
RESULTS_DIR = os.path.join(BASE_DIR, "results")
sys.path.insert(0, SCRIPTS_DIR)

from s04_exact_momilp_and_benchmarks import solve_exact_milp

EU_COUNTRIES = {
    "Italy", "Greece", "Spain", "Croatia", "France",
    "Cyprus", "Malta", "Slovenia", "Bulgaria", "Romania"
}

# Unit closure with s03: EF_CO2_L = 2.64 kg CO2/L MGO; IMO (2020) distillate factor = 3.206 t CO2 / t MGO
EF_CO2_PER_KG_FUEL = 3.206  # kg CO2 / kg MGO (IMO Fourth GHG Study 2020)
MGO_DENSITY_KG_PER_L = 2.64 / EF_CO2_PER_KG_FUEL  # 0.823456 kg/L -> exact 0.0000 discrepancy with s03

# IMO Fourth GHG Study (2020) & EMEP/EEA (2023) 1.A.3.d Navigation distillate MGO factors (kg/t fuel)
EF_CH4_KG_T = 0.05
EF_N2O_KG_T = 0.18
GWP100_CH4 = 29.8   # IPCC AR6 (2021)
GWP100_N2O = 273.0  # IPCC AR6 (2021)

EF_BC_KG_T = 0.38   # IMO (2020) 4-stroke MSD/HSD distillate MGO Black Carbon

# MARPOL Annex VI NOx factors (g/kWh shaft work), IMO (2020) Table 52 & EMEP/EEA (2023)
# MSD for LOA >= 18m; HSD for LOA < 18m
NOX_G_KWH = {
    ("Tier 0", "MSD"): 13.2,
    ("Tier 0", "HSD"): 11.4,
    ("Tier I", "MSD"): 11.6,
    ("Tier I", "HSD"): 9.8,
    ("Tier II", "MSD"): 9.6,
    ("Tier II", "HSD"): 7.7,
}

# Sulphur-dependent SOx (20 * S%) and PM factors (kg/t fuel), IMO (2020) & EMEP/EEA (2023)
def sox_pm_factors(s_pct: np.ndarray):
    """Return (ef_sox, ef_pm10, ef_pm25) in kg/t fuel for fuel sulphur % array."""
    ef_sox = 20.0 * s_pct  # 2.0 kg/t at 0.10% S; 10.0 kg/t at 0.50% S
    # IMO 2020 / EMEP-EEA 2023 distillate PM scaling: 1.50 kg/t (PM10) & 1.38 kg/t (PM2.5) at 0.10% S
    # vs. 2.00 kg/t (PM10) & 1.84 kg/t (PM2.5) at 0.50% S
    ef_pm10 = np.where(s_pct <= 0.15, 1.50, 2.00)
    ef_pm25 = np.where(s_pct <= 0.15, 1.38, 1.84)
    return ef_sox, ef_pm10, ef_pm25


def normalize_gsa(val) -> str:
    if pd.isna(val):
        return "UNK"
    s = str(val).strip()
    if "." in s:
        parts = s.split(".", 1)
        return f"{parts[0].lstrip('0') or '0'}.{parts[1]}"
    return s.lstrip("0") or "0"


def assign_marpol_tier(build_year: np.ndarray) -> np.ndarray:
    tier = np.full(len(build_year), "Tier 0", dtype=object)
    tier[(build_year >= 2000) & (build_year <= 2010)] = "Tier I"
    tier[build_year >= 2011] = "Tier II"
    return tier


def compute_vessel_pollutants(df: pd.DataFrame, sulphur_pct: np.ndarray) -> pd.DataFrame:
    """Compute exact vessel-level exhaust pollutants (tonnes/yr) for a given sulphur % array."""
    fuel_t = df["fuel_tier2_t"].values
    work_kwh = df["work_kwh"].values
    nox_gkwh = df["nox_ef_gkwh"].values

    ef_sox, ef_pm10, ef_pm25 = sox_pm_factors(sulphur_pct)
    co2_t = df["co2_tier2_t"].values
    ch4_t = fuel_t * EF_CH4_KG_T * 1e-3
    n2o_t = fuel_t * EF_N2O_KG_T * 1e-3
    co2e_t = co2_t + ch4_t * GWP100_CH4 + n2o_t * GWP100_N2O

    return pd.DataFrame({
        "fuel_t": fuel_t,
        "co2_t": co2_t,
        "ch4_t": ch4_t,
        "n2o_t": n2o_t,
        "co2e_t": co2e_t,
        "nox_t": work_kwh * nox_gkwh * 1e-6,
        "sox_t": fuel_t * ef_sox * 1e-3,
        "pm10_t": fuel_t * ef_pm10 * 1e-3,
        "pm25_t": fuel_t * ef_pm25 * 1e-3,
        "bc_t": fuel_t * EF_BC_KG_T * 1e-3,
    }, index=df.index)


def main():
    print("=" * 72)
    print(" s03b_multipollutant_marine_inventory.py — Multi-Pollutant Marine Air Inventory")
    print("=" * 72)

    fv3 = pd.read_parquet(os.path.join(RESULTS_DIR, "fleet_v3_master.parquet"))
    raw = pd.read_parquet(os.path.join(DATA_DIR, "eii_constructed.parquet"))
    act_raw = raw[(raw["engine_power_kw"] > 0) & (raw["tonnage_gt"] > 0) & (raw["loa_m"] > 0)].copy().reset_index(drop=True)

    assert len(fv3) == len(act_raw) == 67666, "Fleet row count mismatch"
    assert np.allclose(fv3["engine_power_kw"].values, act_raw["engine_power_kw"].values), "Fleet alignment mismatch"

    df = fv3.copy()
    df["construction_year"] = act_raw["construction_year"].values.astype(float)
    df["construction_year_imputed"] = act_raw["construction_year_imputed"].values.astype(bool)
    df["gsa_norm"] = df["gsa_1"].apply(normalize_gsa)
    df["is_eu"] = df["country"].isin(EU_COUNTRIES)
    # IMO MEPC.361(79): northeastern boundary at Dardanelles (GSAs 28, 29, 30 are outside Med SOx ECA)
    df["in_med_eca_waters"] = ~df["gsa_norm"].isin(["28", "29", "30"])
    df["sea_zone"] = np.where(df["gsa_norm"].isin(["29", "30"]), "Black & Azov Seas (GSAs 29-30)",
                      np.where(df["gsa_norm"] == "28", "Sea of Marmara (GSA 28)", "Mediterranean Sea (GSAs 1-27)"))

    # Fuel mass (tonnes) and shaft work (kWh) closed identically to s03
    df["fuel_tier2_t"] = df["fuel_tier2_l"] * MGO_DENSITY_KG_PER_L * 1e-3
    df["work_kwh"] = df["engine_power_kw"] * df["lf_tier2"] * df["hr_tier2"]

    # Check exact CO2 parity with s03
    co2_check = df["fuel_tier2_t"] * EF_CO2_PER_KG_FUEL
    assert np.max(np.abs(co2_check.values - df["co2_tier2_t"].values)) < 1e-9, "CO2 unit closure mismatch"

    # MARPOL Annex VI NOx tiers & engine speed class
    df["marpol_tier"] = assign_marpol_tier(df["construction_year"].values)
    df["engine_speed_class"] = np.where(df["loa_m"] >= 18.0, "MSD", "HSD")
    df["nox_ef_gkwh"] = [NOX_G_KWH[(t, s)] for t, s in zip(df["marpol_tier"], df["engine_speed_class"])]

    # Sulphur % regimes
    s_uniform_050 = np.full(len(df), 0.50)
    s_pre_eca_asym = np.where(df["is_eu"], 0.10, 0.50)
    # Post-May 1, 2025 Med SOx ECA: all GSAs 1-27 at 0.10% S; GSAs 28-30: EU (Bulgaria/Romania) 0.10% S coastal MGO, non-EU 0.50% S
    s_post_med_eca = np.where(df["in_med_eca_waters"] | df["is_eu"], 0.10, 0.50)
    s_post_med_eca_strict_sea = np.where(df["in_med_eca_waters"], 0.10, 0.50)
    s_full_basin_eca = np.full(len(df), 0.10)

    p_unif050 = compute_vessel_pollutants(df, s_uniform_050)
    p_pre_eca = compute_vessel_pollutants(df, s_pre_eca_asym)
    p_post_eca = compute_vessel_pollutants(df, s_post_med_eca)
    p_post_eca_strict = compute_vessel_pollutants(df, s_post_med_eca_strict_sea)
    p_full_eca = compute_vessel_pollutants(df, s_full_basin_eca)

    # Attach Post-Med-ECA baseline columns (primary 2025/2026 baseline) + Pre-ECA SOx/PM2.5
    for col in ["co2_t", "co2e_t", "nox_t", "sox_t", "pm10_t", "pm25_t", "bc_t"]:
        df[col] = p_post_eca[col].values
    df["sox_pre_eca_t"] = p_pre_eca["sox_t"].values
    df["pm25_pre_eca_t"] = p_pre_eca["pm25_t"].values
    df["pm10_pre_eca_t"] = p_pre_eca["pm10_t"].values

    # ------------------------------------------------------------------
    # 1. Basin-Wide & MARPOL Tier Summary Table
    # ------------------------------------------------------------------
    def summarize_block(mask, name, pol_df):
        sub_df = df.loc[mask]
        sub_p = pol_df.loc[mask]
        return {
            "Scope": name,
            "Vessels": int(mask.sum()),
            "Fuel_kt": round(float(sub_p["fuel_t"].sum() / 1e3), 2),
            "CO2_kt": round(float(sub_p["co2_t"].sum() / 1e3), 2),
            "CO2e_kt": round(float(sub_p["co2e_t"].sum() / 1e3), 2),
            "NOx_kt": round(float(sub_p["nox_t"].sum() / 1e3), 3),
            "SOx_kt": round(float(sub_p["sox_t"].sum() / 1e3), 3),
            "PM25_kt": round(float(sub_p["pm25_t"].sum() / 1e3), 3),
            "PM10_kt": round(float(sub_p["pm10_t"].sum() / 1e3), 3),
            "BC_kt": round(float(sub_p["bc_t"].sum() / 1e3), 3),
        }

    all_m = pd.Series(True, index=df.index)
    act_m = df["is_registry_active"]
    nonimp_m = ~df["construction_year_imputed"]
    basin_rows = [
        summarize_block(all_m, "Full Fleet — Uniform 0.50% S Global Cap", p_unif050),
        summarize_block(all_m, "Full Fleet — Pre-2025 Asymmetric (EU 0.10% S / Non-EU 0.50% S)", p_pre_eca),
        summarize_block(all_m, "Full Fleet — Post-May 2025 Med SOx ECA (GSAs 1-27 0.10% S; EU Black Sea 0.10% S)", p_post_eca),
        summarize_block(all_m, "Full Fleet — Post-May 2025 Med SOx ECA (Strict Sea: All GSAs 28-30 at 0.50% S)", p_post_eca_strict),
        summarize_block(all_m, "Full Fleet — Full Basin 0.10% S ECA Extension (Incl. GSAs 28-30)", p_full_eca),
        summarize_block(act_m, "Active-Status Fleet — Post-May 2025 Med SOx ECA", p_post_eca),
        summarize_block(nonimp_m, "Verified Non-Imputed Build-Year Subsample (Post-Med ECA)", p_post_eca),
    ]
    for t_name in ["Tier 0", "Tier I", "Tier II"]:
        basin_rows.append(summarize_block(df["marpol_tier"] == t_name, f"MARPOL {t_name} Engines (Post-Med ECA)", p_post_eca))
    for g_name in ["trawl", "purse_seine", "passive", "other", "unknown"]:
        basin_rows.append(summarize_block(df["gear_group"] == g_name, f"Gear: {g_name} (Post-Med ECA)", p_post_eca))

    basin_df = pd.DataFrame(basin_rows)
    basin_df.to_csv(os.path.join(RESULTS_DIR, "multipollutant_basin_inventory.csv"), index=False)

    print(f"Full Fleet (N={len(df):,}):")
    print(f"  Fuel Mass = {df['fuel_tier2_t'].sum()/1e3:,.2f} kt MGO ({df['fuel_tier2_l'].sum()/1e6:,.2f} ML)")
    print(f"  CO2       = {df['co2_t'].sum()/1e3:,.2f} kt/yr | CO2e (AR6) = {df['co2e_t'].sum()/1e3:,.2f} kt/yr")
    print(f"  NOx       = {df['nox_t'].sum()/1e3:,.3f} kt/yr (Tier 0 share: {df.loc[df['marpol_tier']=='Tier 0','nox_t'].sum()/df['nox_t'].sum()*100:.1f}%)")
    print(f"  SOx       = Pre-ECA {df['sox_pre_eca_t'].sum()/1e3:,.3f} kt/yr -> Post-Med ECA {df['sox_t'].sum()/1e3:,.3f} kt/yr (Uniform 0.50% S: {p_unif050['sox_t'].sum()/1e3:,.3f} kt/yr)")
    print(f"  PM2.5     = Pre-ECA {df['pm25_pre_eca_t'].sum()/1e3:,.3f} kt/yr -> Post-Med ECA {df['pm25_t'].sum()/1e3:,.3f} kt/yr | BC = {df['bc_t'].sum()/1e3:,.3f} kt/yr")
    nonimp_t0_share = df.loc[nonimp_m & (df["marpol_tier"] == "Tier 0"), "nox_t"].sum() / df.loc[nonimp_m, "nox_t"].sum() * 100.0
    print(f"  Non-Imputed Subsample (n={nonimp_m.sum():,}) Tier 0 NOx share = {nonimp_t0_share:.1f}%")

    # ------------------------------------------------------------------
    # 2. Exact €300M Equity-Constrained MOMILP Multi-Pollutant Co-Benefits
    # ------------------------------------------------------------------
    e0 = df["co2_tier2_t"].values
    gt0 = df["tonnage_gt"].values
    kw0 = df["engine_power_kw"].values
    age = df["age_clean"].values
    is_trawl = (df["gear_group"].values == "trawl")

    kw_safe = df["kw_hydro_v3"].values * 1.25
    excess_kw = np.maximum(0.0, kw0 - kw_safe)
    elig_der = excess_kw > 15.0
    der_pct = excess_kw / np.maximum(1.0, kw0)
    ab_der = np.where(elig_der, e0 * 0.90 * der_pct, 0.0)
    co_der = np.where(elig_der, excess_kw * 60.0, 1e12)

    unit_val = np.maximum(500.0, 2200.0 * np.exp(-0.035 * age))
    co_dec = gt0 * unit_val
    ab_dec = e0.copy()

    ab_con = np.where(is_trawl, e0 * 0.55, 0.0)
    co_con = np.where(is_trawl, 45000.0, 1e12)

    params = {
        "e0": e0, "gt0": gt0,
        "elig_derate": elig_der, "abate_derate": ab_der, "cost_derate": co_der,
        "abate_decom": ab_dec, "cost_decom": co_dec,
        "elig_conv": is_trawl, "abate_conv": ab_con, "cost_conv": co_con,
    }

    sol_sub = solve_exact_milp(df, params, budget_eur=300e6, subsidiarity=True)
    bench_df = pd.read_csv(os.path.join(RESULTS_DIR, "optimization_6strategy_benchmark.csv"))
    s04_co2_kt = float(bench_df.iloc[0]["CO2_Abated_kt"])
    print(f"\n[Parity Check] s03b €300M MOMILP CO2 abated = {sol_sub['co2_abated_kt']} kt vs s04 = {s04_co2_kt} kt")
    assert abs(sol_sub["co2_abated_kt"] - s04_co2_kt) < 0.1, "MOMILP parity failure vs s04!"

    act = sol_sub["actions"]  # 0=none, 1=derate, 2=decommission, 3=convert
    # Vessel-level abatement fraction per action:
    # Derating reduces shaft power/fuel by 0.90 * der_pct; Decom reduces 100%; Trawl-to-passive conversion reduces 55%
    frac_abated = np.zeros(len(df), dtype=float)
    frac_abated[act == 1] = 0.90 * der_pct[act == 1]
    frac_abated[act == 2] = 1.0
    frac_abated[act == 3] = 0.55

    # Note: for trawl-to-passive conversion (act == 3), fuel & CO2/SOx/PM/BC drop by 55% (s04),
    # and shaft work drops proportionally (~55%) while engine NOx tier remains until repowering
    for col in ["co2_t", "co2e_t", "nox_t", "sox_t", "pm10_t", "pm25_t", "bc_t"]:
        df[f"abated_{col}"] = df[col].values * frac_abated
        df[f"rem_{col}"] = df[col].values * (1.0 - frac_abated)

    # ------------------------------------------------------------------
    # 3. Spatial Hotspots: Country, GSA/Subregion, and Geocoded Port Tables
    # ------------------------------------------------------------------
    c_grp = df.groupby("country", as_index=False).agg(
        Vessels=("country", "count"),
        EU_Member=("is_eu", "first"),
        Sea_Zone=("sea_zone", lambda s: s.mode().iloc[0]),
        Tier0_Vessels=("marpol_tier", lambda s: int((s == "Tier 0").sum())),
        Tier0_Share_Pct=("marpol_tier", lambda s: round(float((s == "Tier 0").mean() * 100.0), 1)),
        Fuel_kt=("fuel_tier2_t", lambda s: round(float(s.sum() / 1e3), 2)),
        CO2_kt=("co2_t", lambda s: round(float(s.sum() / 1e3), 2)),
        CO2e_kt=("co2e_t", lambda s: round(float(s.sum() / 1e3), 2)),
        NOx_kt=("nox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        SOx_PreECA_kt=("sox_pre_eca_t", lambda s: round(float(s.sum() / 1e3), 3)),
        SOx_PostECA_kt=("sox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        PM25_kt=("pm25_t", lambda s: round(float(s.sum() / 1e3), 3)),
        BC_kt=("bc_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_CO2_kt=("abated_co2_t", lambda s: round(float(s.sum() / 1e3), 2)),
        Abated_NOx_kt=("abated_nox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_SOx_kt=("abated_sox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_PM25_kt=("abated_pm25_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_BC_kt=("abated_bc_t", lambda s: round(float(s.sum() / 1e3), 3)),
    ).sort_values("NOx_kt", ascending=False)
    c_grp.to_csv(os.path.join(RESULTS_DIR, "multipollutant_country_hotspots.csv"), index=False)

    # GSA hotspots
    with open(os.path.join(DATA_DIR, "gsas.geojson")) as f:
        gj = json.load(f)
    gsa_names = {normalize_gsa(feat["properties"]["sect_cod"].replace("GSA", "")): feat["properties"]["smu_name"] for feat in gj["features"]}
    gsa_names["11.1"] = "Sardinia West"
    gsa_names["11.2"] = "Sardinia East"

    g_grp = df.groupby("gsa_norm", as_index=False).agg(
        Vessels=("gsa_norm", "count"),
        Sea_Zone=("sea_zone", "first"),
        In_Med_SOx_ECA=("in_med_eca_waters", "first"),
        Fuel_kt=("fuel_tier2_t", lambda s: round(float(s.sum() / 1e3), 2)),
        CO2_kt=("co2_t", lambda s: round(float(s.sum() / 1e3), 2)),
        NOx_kt=("nox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        SOx_PreECA_kt=("sox_pre_eca_t", lambda s: round(float(s.sum() / 1e3), 3)),
        SOx_PostECA_kt=("sox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        PM25_kt=("pm25_t", lambda s: round(float(s.sum() / 1e3), 3)),
        BC_kt=("bc_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_CO2_kt=("abated_co2_t", lambda s: round(float(s.sum() / 1e3), 2)),
        Abated_NOx_kt=("abated_nox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_SOx_kt=("abated_sox_t", lambda s: round(float(s.sum() / 1e3), 3)),
        Abated_PM25_kt=("abated_pm25_t", lambda s: round(float(s.sum() / 1e3), 3)),
    )
    g_grp["GSA_Name"] = g_grp["gsa_norm"].map(gsa_names).fillna("Unknown")
    g_grp["GSA"] = "GSA " + g_grp["gsa_norm"].astype(str)
    cols_g = ["GSA", "gsa_norm", "GSA_Name"] + [c for c in g_grp.columns if c not in ("GSA", "gsa_norm", "GSA_Name")]
    g_grp = g_grp[cols_g].sort_values("NOx_kt", ascending=False)
    g_grp.to_csv(os.path.join(RESULTS_DIR, "multipollutant_gsa_hotspots.csv"), index=False)

    # Port hotspots (with lat/lon, aggregated cleanly per unique port + country)
    with open(os.path.join(DATA_DIR, "port_coords.json")) as f:
        pc = json.load(f)
    df["port_key"] = df["port_of_registration"].fillna("").str.strip().str.upper() + "|||" + df["country"].fillna("").str.strip().str.upper()
    df["lat"] = df["port_key"].map(lambda k: pc[k]["lat"] if k in pc else np.nan)
    df["lon"] = df["port_key"].map(lambda k: pc[k]["lon"] if k in pc else np.nan)

    p_grp = df.groupby(["port_of_registration", "country"], as_index=False).agg(
        gsa_norm=("gsa_norm", lambda s: s.mode().iloc[0]),
        lat=("lat", "first"),
        lon=("lon", "first"),
        In_Med_SOx_ECA=("in_med_eca_waters", "mean"),
        Vessels=("country", "count"),
        Trawlers=("gear_group", lambda s: int((s == "trawl").sum())),
        Tier0_Vessels=("marpol_tier", lambda s: int((s == "Tier 0").sum())),
        CO2_kt=("co2_t", lambda s: round(float(s.sum() / 1e3), 3)),
        NOx_t=("nox_t", lambda s: round(float(s.sum()), 2)),
        SOx_PostECA_t=("sox_t", lambda s: round(float(s.sum()), 2)),
        PM25_t=("pm25_t", lambda s: round(float(s.sum()), 2)),
        BC_t=("bc_t", lambda s: round(float(s.sum()), 2)),
        Abated_NOx_t=("abated_nox_t", lambda s: round(float(s.sum()), 2)),
        Abated_PM25_t=("abated_pm25_t", lambda s: round(float(s.sum()), 2)),
    ).sort_values("NOx_t", ascending=False)
    p_grp["In_Med_SOx_ECA"] = p_grp["In_Med_SOx_ECA"] >= 0.5
    p_grp.to_csv(os.path.join(RESULTS_DIR, "multipollutant_port_hotspots.csv"), index=False)

    # ------------------------------------------------------------------
    # 4. Policy Co-Benefits Table (Static MOMILP + 2035 ABM Regimes)
    # ------------------------------------------------------------------
    abm_traj = pd.read_csv(os.path.join(RESULTS_DIR, "abm_calibrated_trajectories_30seeds.csv"))
    y2035 = abm_traj[abm_traj["year"] == 2035].set_index("regime")
    # ABM Start 2026 baseline CO2 (from abm_traj year==2026)
    co2_base_full_kt = float(df["co2_t"].sum() / 1e3)

    # Scaling ratio from ABM 2035 CO2 relative to unified Tier-2 3.065 Mt baseline
    # Note: In s05, status_quo 2035 CO2 = 3.059 Mt, static_heuristic = 2.033 Mt, coordinated = 1.030 Mt
    # Wait: let's check exact s05 values from abm_calibrated_trajectories_30seeds.csv!
    pol_rows = []
    # Baseline Pre-ECA
    pol_rows.append({
        "Policy_Regime": "1. Baseline Pre-May 2025 (Asymmetric EU 0.10% S / Non-EU 0.50% S)",
        "Horizon": "2024 Pre-ECA",
        "Fuel_kt": round(float(p_pre_eca["fuel_t"].sum() / 1e3), 2),
        "CO2_kt": round(float(p_pre_eca["co2_t"].sum() / 1e3), 2),
        "CO2e_kt": round(float(p_pre_eca["co2e_t"].sum() / 1e3), 2),
        "NOx_kt": round(float(p_pre_eca["nox_t"].sum() / 1e3), 3),
        "SOx_kt": round(float(p_pre_eca["sox_t"].sum() / 1e3), 3),
        "PM25_kt": round(float(p_pre_eca["pm25_t"].sum() / 1e3), 3),
        "PM10_kt": round(float(p_pre_eca["pm10_t"].sum() / 1e3), 3),
        "BC_kt": round(float(p_pre_eca["bc_t"].sum() / 1e3), 3),
    })
    # Baseline Post-May 2025 Med SOx ECA
    pol_rows.append({
        "Policy_Regime": "2. Baseline Post-May 2025 Med SOx ECA (GSAs 1-27 0.10% S)",
        "Horizon": "2025-2026 Post-ECA",
        "Fuel_kt": round(float(df["fuel_tier2_t"].sum() / 1e3), 2),
        "CO2_kt": round(float(df["co2_t"].sum() / 1e3), 2),
        "CO2e_kt": round(float(df["co2e_t"].sum() / 1e3), 2),
        "NOx_kt": round(float(df["nox_t"].sum() / 1e3), 3),
        "SOx_kt": round(float(df["sox_t"].sum() / 1e3), 3),
        "PM25_kt": round(float(df["pm25_t"].sum() / 1e3), 3),
        "PM10_kt": round(float(df["pm10_t"].sum() / 1e3), 3),
        "BC_kt": round(float(df["bc_t"].sum() / 1e3), 3),
    })
    # Full Basin 0.10% S ECA Extension (no fleet reduction, extending 0.10% S to Marmara & Black Sea)
    pol_rows.append({
        "Policy_Regime": "3. Full Basin 0.10% S ECA Extension (Incl. GSAs 28-30)",
        "Horizon": "Regulatory Extension",
        "Fuel_kt": round(float(p_full_eca["fuel_t"].sum() / 1e3), 2),
        "CO2_kt": round(float(p_full_eca["co2_t"].sum() / 1e3), 2),
        "CO2e_kt": round(float(p_full_eca["co2e_t"].sum() / 1e3), 2),
        "NOx_kt": round(float(p_full_eca["nox_t"].sum() / 1e3), 3),
        "SOx_kt": round(float(p_full_eca["sox_t"].sum() / 1e3), 3),
        "PM25_kt": round(float(p_full_eca["pm25_t"].sum() / 1e3), 3),
        "PM10_kt": round(float(p_full_eca["pm10_t"].sum() / 1e3), 3),
        "BC_kt": round(float(p_full_eca["bc_t"].sum() / 1e3), 3),
    })
    # Static €300M Equity MOMILP Remaining Emissions (Post-Med ECA)
    pol_rows.append({
        "Policy_Regime": "4. Exact Equity-Constrained MOMILP (€300M, Post-Med ECA)",
        "Horizon": "Static Optimum",
        "Fuel_kt": round(float((df["fuel_tier2_t"].values * (1.0 - frac_abated)).sum() / 1e3), 2),
        "CO2_kt": round(float(df["rem_co2_t"].sum() / 1e3), 2),
        "CO2e_kt": round(float(df["rem_co2e_t"].sum() / 1e3), 2),
        "NOx_kt": round(float(df["rem_nox_t"].sum() / 1e3), 3),
        "SOx_kt": round(float(df["rem_sox_t"].sum() / 1e3), 3),
        "PM25_kt": round(float(df["rem_pm25_t"].sum() / 1e3), 3),
        "PM10_kt": round(float(df["rem_pm10_t"].sum() / 1e3), 3),
        "BC_kt": round(float(df["rem_bc_t"].sum() / 1e3), 3),
    })

    # Dynamic 2035 ABM regimes (proportional fuel-activity scaling on Post-Med ECA baseline)
    for reg_key, reg_label in [
        ("Laissez-Faire Status Quo", "5. 2035 ABM Laissez-Faire Status Quo (Post-Med ECA)"),
        ("Static Heuristic Policy", "6. 2035 ABM Static Heuristic Policy (Post-Med ECA)"),
        ("Coordinated Algorithmic Transition", "7. 2035 ABM Coordinated Transition (Post-Med ECA)"),
    ]:
        c2035_kt = float(y2035.loc[reg_key, "co2_mt_mean"]) * 1e3
        # In s05, ABM simulates proportional scaling vs initial 3.065 Mt full-fleet CO2 (status quo 2026 ~ 3.059 Mt)
        ratio = c2035_kt / co2_base_full_kt
        pol_rows.append({
            "Policy_Regime": reg_label,
            "Horizon": "2035 (30-seed mean)",
            "Fuel_kt": round(float(df["fuel_tier2_t"].sum() / 1e3) * ratio, 2),
            "CO2_kt": round(c2035_kt, 2),
            "CO2e_kt": round(float(df["co2e_t"].sum() / 1e3) * ratio, 2),
            "NOx_kt": round(float(df["nox_t"].sum() / 1e3) * ratio, 3),
            "SOx_kt": round(float(df["sox_t"].sum() / 1e3) * ratio, 3),
            "PM25_kt": round(float(df["pm25_t"].sum() / 1e3) * ratio, 3),
            "PM10_kt": round(float(df["pm10_t"].sum() / 1e3) * ratio, 3),
            "BC_kt": round(float(df["bc_t"].sum() / 1e3) * ratio, 3),
        })

    pol_df = pd.DataFrame(pol_rows)
    pol_df.to_csv(os.path.join(RESULTS_DIR, "multipollutant_cobenefits_policy.csv"), index=False)

    print("\n--- Multi-Pollutant Policy Co-Benefits Summary ---")
    print(pol_df.to_string(index=False))
    print("\n--- Top 8 Countries by NOx (Post-Med ECA) ---")
    print(c_grp.head(8)[["country", "Vessels", "Tier0_Share_Pct", "CO2_kt", "NOx_kt", "SOx_PreECA_kt", "SOx_PostECA_kt", "PM25_kt", "Abated_NOx_kt"]].to_string(index=False))
    print("\n--- Sea Zone Breakdown ---")
    sz = df.groupby("sea_zone", as_index=False).agg(
        Vessels=("country", "count"),
        CO2_kt=("co2_t", lambda s: round(s.sum()/1e3, 2)),
        NOx_kt=("nox_t", lambda s: round(s.sum()/1e3, 3)),
        SOx_PreECA_kt=("sox_pre_eca_t", lambda s: round(s.sum()/1e3, 3)),
        SOx_PostECA_kt=("sox_t", lambda s: round(s.sum()/1e3, 3)),
        PM25_kt=("pm25_t", lambda s: round(s.sum()/1e3, 3)),
    )
    print(sz.to_string(index=False))


if __name__ == "__main__":
    main()
