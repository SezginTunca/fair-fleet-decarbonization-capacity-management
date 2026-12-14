#!/usr/bin/env python3
"""
s03c_ais_fiscal_compliance_validation.py
========================================
Downstream Four-Source Empirical Validation & Environmental-Justice Integration
for Marine Pollution Bulletin:

  1. Global Fishing Watch (GFW) v3.0 Satellite-AIS Vessel Validation (2012-2024):
     - Exact MMSI match against GFCM parameterized fleet (n = 3,096 active 2019-2024 vessels)
     - Comparison of modeled Tier-2 annual operating hours vs. observed AIS active & fishing hours
     - Vessel-level fuel/exhaust parity (log10 Pearson r, Spearman rho)
     - Certified registry kW vs. AIS kinematic-inferred kW across EU vs. non-EU trawlers
     - 2017-2024 satellite-AIS effort trajectory for Türkiye vs. EU Mediterranean flags
  2. OECD Fisheries Support Estimate (FSE) Fiscal Benchmark (2008-2022):
     - Fuel-consumption support (S03), buyouts (S09), modernization (S02), MCS (S15)
       across 5 Mediterranean OECD countries vs. the €300M MOMILP envelope
  3. EU Infringement Procedure Database (euip, 2002-2020):
     - Deduplicated unique cases & formal decisions across 10 EU Med/Black Sea states
       for Fuel Sulphur Directives (2016/802, 1999/32), MSFD (2008/56/EC), and ship/port pollution
  4. World Bank Ambient PM2.5 & Income Environmental-Justice Overlay (All 24 GFCM States):
     - Fetches/caches EN.ATM.PM25.MC.M3 & NY.GDP.PCAP.CD into data/wb_pm25_gdp_24states.csv
     - Links WHO 2021 air-quality exceedance, GDP/capita, fishing NOx/SOx/PM2.5, and
       unconstrained vs. equity-limited fleet depletion across EU vs. non-EU shores.
"""

import os
import ssl
import json
import time
import urllib.request
import warnings
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

warnings.filterwarnings("ignore")

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
RESULTS_DIR = os.path.join(BASE_DIR, "results")
EXTERNAL_DATA_DIR = os.environ.get("EXTERNAL_DATA_DIR", os.path.join(DATA_DIR, "external"))

GFW_V3_PATH = os.environ.get(
    "GFW_V3_PATH", os.path.join(EXTERNAL_DATA_DIR, "fishing-vessels-v3.csv")
)
OECD_FSE_PATH = os.environ.get(
    "OECD_FSE_PATH", os.path.join(EXTERNAL_DATA_DIR, "OECD_FSE_Fisheries_Support_Panel_Raw.csv")
)
EUIP_PATH = os.environ.get(
    "EUIP_PATH", os.path.join(EXTERNAL_DATA_DIR, "infringements_raw.csv")
)
WB_CACHE_PATH = os.path.join(DATA_DIR, "wb_pm25_gdp_24states.csv")

EU_COUNTRIES = {
    "Italy", "Greece", "Spain", "Croatia", "France",
    "Cyprus", "Malta", "Slovenia", "Bulgaria", "Romania"
}
EU_ISOS = {"ITA", "GRC", "ESP", "HRV", "FRA", "CYP", "MLT", "SVN", "BGR", "ROU"}

ISO_MAP = {
    "Albania": "ALB", "Algeria": "DZA", "Bulgaria": "BGR", "Croatia": "HRV",
    "Cyprus": "CYP", "Egypt": "EGY", "France": "FRA", "Georgia": "GEO",
    "Greece": "GRC", "Israel": "ISR", "Italy": "ITA", "Lebanon": "LBN",
    "Libya": "LBY", "Malta": "MLT", "Montenegro": "MNE", "Morocco": "MAR",
    "Palestine": "PSE", "Portugal": "PRT", "Romania": "ROU", "Slovenia": "SVN",
    "Spain": "ESP", "Tunisia": "TUN", "Türkiye": "TUR", "Ukraine": "UKR",
}


def run_gfw_validation():
    print("\n--- [1/4] GFW v3.0 Satellite-AIS Vessel Validation ---")
    fv3 = pd.read_parquet(os.path.join(RESULTS_DIR, "fleet_v3_master.parquet"))
    raw = pd.read_parquet(os.path.join(DATA_DIR, "eii_constructed.parquet"))
    act_raw = raw[(raw["engine_power_kw"] > 0) & (raw["tonnage_gt"] > 0) & (raw["loa_m"] > 0)].reset_index(drop=True)
    fv3["mmsi_clean"] = act_raw["mmsi_if_applicable"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
    fv3["construction_year"] = act_raw["construction_year"].values.astype(float)
    fv3["is_eu"] = fv3["country"].isin(EU_COUNTRIES)

    gfw = pd.read_csv(GFW_V3_PATH, low_memory=False)
    gfw["mmsi_clean"] = gfw["mmsi"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()

    # 2019-2024 vessel-level averages per MMSI
    gfw_rec = gfw[gfw["year"].between(2019, 2024)].copy()
    gfw_avg = gfw_rec.groupby("mmsi_clean", as_index=False).agg(
        ais_years=("year", "nunique"),
        ais_active_hours=("active_hours", "mean"),
        ais_fishing_hours=("fishing_hours", "mean"),
        kw_inferred=("engine_power_kw_inferred", "median"),
        kw_registry=("engine_power_kw_registry", "median"),
        flag_gfw=("flag_gfw", "first"),
    )

    m = fv3.merge(gfw_avg, on="mmsi_clean", how="inner")
    m["ais_fuel_l"] = m["engine_power_kw"] * m["lf_tier2"] * m["ais_active_hours"] * m["sfc_tier2"]
    valid = m[(m["ais_fuel_l"] > 0) & (m["fuel_tier2_l"] > 0)].copy()

    r_log, p_log = pearsonr(np.log10(valid["fuel_tier2_l"]), np.log10(valid["ais_fuel_l"]))
    rho_spearman, _ = spearmanr(valid["fuel_tier2_l"], valid["ais_fuel_l"])
    ratio_med = float(np.median(valid["ais_fuel_l"] / valid["fuel_tier2_l"]))

    # Stratified table by gear_group and size_class
    rows = []
    for grp_col, grp_label in [("gear_group", "Gear Group"), ("size_class", "Size Class")]:
        for k, sub in valid.groupby(grp_col):
            tr_sub = sub[sub["kw_inferred"].notna()]
            rows.append({
                "Stratification": grp_label,
                "Segment": str(k),
                "Matched_Vessels": int(len(sub)),
                "Modeled_Hours_Median": round(float(sub["hr_tier2"].median()), 1),
                "AIS_Active_Hours_Median": round(float(sub["ais_active_hours"].median()), 1),
                "AIS_Active_Hours_Mean": round(float(sub["ais_active_hours"].mean()), 1),
                "AIS_Fishing_Hours_Median": round(float(sub["ais_fishing_hours"].median()), 1),
                "GFCM_kW_Median": round(float(sub["engine_power_kw"].median()), 1),
                "AIS_Inferred_kW_Median": round(float(tr_sub["kw_inferred"].median()), 1) if len(tr_sub) else np.nan,
                "Inferred_to_Registry_kW_Ratio": round(float((tr_sub["kw_inferred"] / tr_sub["engine_power_kw"]).median()), 4) if len(tr_sub) else np.nan,
            })

    # Overall row
    tr_all = valid[valid["kw_inferred"].notna()]
    rows.append({
        "Stratification": "Overall",
        "Segment": "All MMSI-Matched GFCM Vessels (2019-2024)",
        "Matched_Vessels": int(len(valid)),
        "Modeled_Hours_Median": round(float(valid["hr_tier2"].median()), 1),
        "AIS_Active_Hours_Median": round(float(valid["ais_active_hours"].median()), 1),
        "AIS_Active_Hours_Mean": round(float(valid["ais_active_hours"].mean()), 1),
        "AIS_Fishing_Hours_Median": round(float(valid["ais_fishing_hours"].median()), 1),
        "GFCM_kW_Median": round(float(valid["engine_power_kw"].median()), 1),
        "AIS_Inferred_kW_Median": round(float(tr_all["kw_inferred"].median()), 1),
        "Inferred_to_Registry_kW_Ratio": round(float((tr_all["kw_inferred"] / tr_all["engine_power_kw"]).median()), 4),
    })

    val_tbl = pd.DataFrame(rows)
    val_tbl.to_csv(os.path.join(RESULTS_DIR, "gfw_ais_vessel_validation.csv"), index=False)

    # 2012-2024 Annual AIS effort trends for Türkiye vs. EU Mediterranean/Black Sea fleets
    gfw_med = gfw[gfw["flag_gfw"].isin(set(ISO_MAP.values()))].copy()
    gfw_med["Cohort"] = np.where(gfw_med["flag_gfw"] == "TUR", "Türkiye (Non-EU)",
                        np.where(gfw_med["flag_gfw"].isin(EU_ISOS), "EU Med & Black Sea (10 States)", "Other Non-EU GFCM"))
    tr_yr = gfw_med.groupby(["year", "Cohort"], as_index=False).agg(
        AIS_Vessels=("mmsi", "nunique"),
        Total_Active_Hours=("active_hours", "sum"),
        Total_Fishing_Hours=("fishing_hours", "sum"),
        Median_Active_Hours=("active_hours", "median"),
    )
    tr_yr.to_csv(os.path.join(RESULTS_DIR, "gfw_ais_annual_trends.csv"), index=False)

    tur_2017 = float(tr_yr.loc[(tr_yr["year"] == 2017) & (tr_yr["Cohort"] == "Türkiye (Non-EU)"), "Total_Active_Hours"].iloc[0])
    tur_2024 = float(tr_yr.loc[(tr_yr["year"] == 2024) & (tr_yr["Cohort"] == "Türkiye (Non-EU)"), "Total_Active_Hours"].iloc[0])
    tur_pct = (tur_2024 - tur_2017) / tur_2017 * 100.0

    eu_2017 = float(tr_yr.loc[(tr_yr["year"] == 2017) & (tr_yr["Cohort"] == "EU Med & Black Sea (10 States)"), "Total_Active_Hours"].iloc[0])
    eu_2024 = float(tr_yr.loc[(tr_yr["year"] == 2024) & (tr_yr["Cohort"] == "EU Med & Black Sea (10 States)"), "Total_Active_Hours"].iloc[0])
    eu_pct = (eu_2024 - eu_2017) / eu_2017 * 100.0

    print(f"  Matched GFCM-GFW vessels: n={len(valid):,} | log10 r={r_log:.4f} | Spearman rho={rho_spearman:.4f} | Med AIS/Tier2 ratio={ratio_med:.3f}")
    print(f"  2017-2024 AIS active hours change: Türkiye = {tur_pct:+.1f}% | EU-10 = {eu_pct:+.1f}%")

    return {
        "n_matched": int(len(valid)),
        "n_countries": int(valid["country"].nunique()),
        "log10_r": round(float(r_log), 4),
        "spearman_rho": round(float(rho_spearman), 4),
        "median_ais_to_tier2_ratio": round(ratio_med, 4),
        "trawl_n": int((valid["gear_group"] == "trawl").sum()),
        "trawl_ais_active_median": round(float(valid.loc[valid["gear_group"] == "trawl", "ais_active_hours"].median()), 1),
        "trawl_ais_active_mean": round(float(valid.loc[valid["gear_group"] == "trawl", "ais_active_hours"].mean()), 1),
        "trawl_inferred_kw_ratio": round(float((valid.loc[(valid["gear_group"] == "trawl") & valid["kw_inferred"].notna(), "kw_inferred"] / valid.loc[(valid["gear_group"] == "trawl") & valid["kw_inferred"].notna(), "engine_power_kw"]).median()), 4),
        "tur_ais_change_2017_2024_pct": round(tur_pct, 1),
        "eu_ais_change_2017_2024_pct": round(eu_pct, 1),
    }


def run_oecd_fse():
    print("\n--- [2/4] OECD Fisheries Support Estimate (FSE) Benchmark ---")
    fse = pd.read_csv(OECD_FSE_PATH, low_memory=False)
    med_oecd = {"ITA", "GRC", "ESP", "FRA", "TUR"}
    sub = fse[(fse["REF_AREA"].isin(med_oecd)) & (fse["UNIT_MEASURE"] == "USD") & (fse["SUPPORT_CAT"].isin(["S02", "S03", "S09", "S15"]))].copy()
    sub["Value_MUSD"] = sub["Value"] / 1e6

    grp = sub.groupby(["REF_AREA", "REF_AREA_name", "SUPPORT_CAT", "SUPPORT_CAT_name"], as_index=False).agg(
        Year_Min=("Year", "min"),
        Year_Max=("Year", "max"),
        Years_Reported=("Year", "nunique"),
        Cumulative_MUSD=("Value_MUSD", "sum"),
        Annual_Mean_MUSD=("Value_MUSD", "mean"),
    ).sort_values(["SUPPORT_CAT", "Cumulative_MUSD"], ascending=[True, False])
    grp["Cumulative_MUSD"] = grp["Cumulative_MUSD"].round(2)
    grp["Annual_Mean_MUSD"] = grp["Annual_Mean_MUSD"].round(2)
    grp.to_csv(os.path.join(RESULTS_DIR, "oecd_fse_med_subsidies.csv"), index=False)

    cat_tot = grp.groupby("SUPPORT_CAT")["Cumulative_MUSD"].sum().to_dict()
    print("  Cumulative MUSD (5 Med OECD states):", {k: round(v, 1) for k, v in cat_tot.items()})
    return {
        "s03_fuel_musd": round(float(cat_tot.get("S03", 0.0)), 1),
        "s09_buyback_musd": round(float(cat_tot.get("S09", 0.0)), 1),
        "s02_modernisation_musd": round(float(cat_tot.get("S02", 0.0)), 1),
        "s15_mcs_musd": round(float(cat_tot.get("S15", 0.0)), 1),
    }


def run_euip_compliance():
    print("\n--- [3/4] EU Marine-Pollution Infringement Compliance (euip) ---")
    inf = pd.read_csv(EUIP_PATH, low_memory=False)
    inf_m = inf[inf["member_state"].isin(EU_COUNTRIES)].copy()

    cats = [
        ("1. Fuel Sulphur Directives (2016/802 & 1999/32)", r"sulphur|sulfur|2016/802|1999/32"),
        ("2. Marine Strategy Framework Directive (2008/56/EC)", r"marine strategy|2008/56|MSFD"),
        ("3. Ship & Port Waste / Maritime Pollution Directives", r"ship|port reception|2019/883|maritime"),
    ]
    rows = []
    summary = {}
    for label, pat in cats:
        sub = inf_m[inf_m["title"].astype(str).str.contains(pat, case=False, na=False)]
        for ms, msub in sub.groupby("member_state"):
            rows.append({
                "Directive_Domain": label,
                "Member_State": ms,
                "Unique_Cases": int(msub["infringement_number"].nunique()),
                "Formal_Decisions": int(len(msub)),
                "First_Decision": str(msub["decision_date"].min()),
                "Last_Decision": str(msub["decision_date"].max()),
            })
        tot_u = int(sub["infringement_number"].nunique())
        tot_d = int(len(sub))
        rows.append({
            "Directive_Domain": label,
            "Member_State": "EU-10 Med & Black Sea Total",
            "Unique_Cases": tot_u,
            "Formal_Decisions": tot_d,
            "First_Decision": str(sub["decision_date"].min()),
            "Last_Decision": str(sub["decision_date"].max()),
        })
        summary[label] = {"unique_cases": tot_u, "decisions": tot_d}
        print(f"  {label}: {tot_u} unique cases ({tot_d} formal decisions)")

    out_df = pd.DataFrame(rows).sort_values(["Directive_Domain", "Unique_Cases"], ascending=[True, False])
    out_df.to_csv(os.path.join(RESULTS_DIR, "eu_marine_pollution_infringements.csv"), index=False)
    return summary


def fetch_wb_indicator(ind: str, date_range: str, target_isos: set, retries: int = 3) -> dict:
    ctx = ssl.create_default_context()
    url = f"https://api.worldbank.org/v2/country/all/indicator/{ind}?format=json&per_page=2500&date={date_range}"
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "MPBResearch/1.0"})
            with urllib.request.urlopen(req, timeout=45, context=ctx) as r:
                data = json.loads(r.read().decode())
            latest = {}
            for x in data[1]:
                iso = x.get("countryiso3code")
                if iso in target_isos and x.get("value") is not None:
                    yr = int(x["date"])
                    if iso not in latest or yr > latest[iso][0]:
                        latest[iso] = (yr, float(x["value"]))
            if len(latest) >= 20:
                return latest
        except Exception as e:
            print(f"    WB {ind} attempt {attempt+1} failed ({e}); retrying...")
            time.sleep(2.0)

    # Fallback: split into 12-ISO batches
    latest = {}
    iso_list = sorted(target_isos)
    for start in range(0, len(iso_list), 8):
        chunk = ";".join(iso_list[start:start + 8])
        u2 = f"https://api.worldbank.org/v2/country/{chunk}/indicator/{ind}?format=json&per_page=500&date={date_range}"
        req = urllib.request.Request(u2, headers={"User-Agent": "MPBResearch/1.0"})
        with urllib.request.urlopen(req, timeout=45, context=ctx) as r:
            data = json.loads(r.read().decode())
        for x in data[1]:
            iso = x.get("countryiso3code")
            if iso in target_isos and x.get("value") is not None:
                yr = int(x["date"])
                if iso not in latest or yr > latest[iso][0]:
                    latest[iso] = (yr, float(x["value"]))
        time.sleep(0.5)
    return latest


def run_wb_environmental_justice():
    print("\n--- [4/4] World Bank Ambient PM2.5 & Income Environmental-Justice Overlay ---")
    target_isos = set(ISO_MAP.values())
    if os.path.exists(WB_CACHE_PATH):
        wb_df = pd.read_csv(WB_CACHE_PATH)
        print(f"  Loaded cached WB data ({len(wb_df)} rows) from {WB_CACHE_PATH}")
    else:
        pm_dict = fetch_wb_indicator("EN.ATM.PM25.MC.M3", "2018:2022", target_isos)
        gdp_dict = fetch_wb_indicator("NY.GDP.PCAP.CD", "2020:2024", target_isos)
        wb_rows = []
        for country, iso in sorted(ISO_MAP.items()):
            pm_yr, pm_val = pm_dict.get(iso, (np.nan, np.nan))
            gdp_yr, gdp_val = gdp_dict.get(iso, (np.nan, np.nan))
            wb_rows.append({
                "country": country,
                "iso3": iso,
                "pm25_year": pm_yr,
                "ambient_pm25_ug_m3": round(pm_val, 2) if not np.isnan(pm_val) else np.nan,
                "who_2021_exceedance_ratio": round(pm_val / 5.0, 2) if not np.isnan(pm_val) else np.nan,
                "gdp_year": gdp_yr,
                "gdp_per_capita_usd": round(gdp_val, 1) if not np.isnan(gdp_val) else np.nan,
            })
        wb_df = pd.DataFrame(wb_rows)
        wb_df.to_csv(WB_CACHE_PATH, index=False)
        print(f"  Fetched and cached WB indicators for {wb_df['ambient_pm25_ug_m3'].notna().sum()}/24 (PM2.5) and {wb_df['gdp_per_capita_usd'].notna().sum()}/24 (GDP/cap) countries")

    mp_c = pd.read_csv(os.path.join(RESULTS_DIR, "multipollutant_country_hotspots.csv"))
    opt_c = pd.read_csv(os.path.join(RESULTS_DIR, "optimal_allocations_300m_country.csv"))

    ej = mp_c.merge(wb_df, on="country", how="left").merge(
        opt_c[["country", "sub_decom_pct", "unc_decom_pct", "budget_meur", "co2_cut_pct"]],
        on="country", how="left"
    ).sort_values("ambient_pm25_ug_m3", ascending=False)
    ej.to_csv(os.path.join(RESULTS_DIR, "wb_environmental_justice_24states.csv"), index=False)

    eu_pm = float(ej.loc[ej["EU_Member"], "ambient_pm25_ug_m3"].mean())
    noneu_pm = float(ej.loc[~ej["EU_Member"], "ambient_pm25_ug_m3"].mean())
    valid_corr = ej.dropna(subset=["ambient_pm25_ug_m3", "gdp_per_capita_usd"])
    rho_pm_gdp, p_pm_gdp = spearmanr(valid_corr["gdp_per_capita_usd"], valid_corr["ambient_pm25_ug_m3"])
    rho_unc_gdp, p_unc_gdp = spearmanr(valid_corr["gdp_per_capita_usd"], valid_corr["unc_decom_pct"])

    print(f"  Mean ambient PM2.5: EU-10 = {eu_pm:.2f} ug/m3 ({eu_pm/5:.1f}x WHO) vs Non-EU-14 = {noneu_pm:.2f} ug/m3 ({noneu_pm/5:.1f}x WHO)")
    print(f"  Spearman(GDP/cap, Ambient PM2.5): rho = {rho_pm_gdp:.3f} (p = {p_pm_gdp:.4f})")
    print(f"  Spearman(GDP/cap, Unconstrained Exit %): rho = {rho_unc_gdp:.3f} (p = {p_unc_gdp:.4f})")

    return {
        "n_pm25_countries": int(ej["ambient_pm25_ug_m3"].notna().sum()),
        "n_gdp_countries": int(ej["gdp_per_capita_usd"].notna().sum()),
        "eu_mean_pm25": round(eu_pm, 2),
        "noneu_mean_pm25": round(noneu_pm, 2),
        "all_above_who_5ug": bool((ej["ambient_pm25_ug_m3"].dropna() > 5.0).all()),
        "rho_pm25_gdp": round(float(rho_pm_gdp), 3),
        "p_pm25_gdp": round(float(p_pm_gdp), 4),
        "rho_unc_exit_gdp": round(float(rho_unc_gdp), 3),
        "p_unc_exit_gdp": round(float(p_unc_gdp), 4),
    }


def main():
    print("=" * 72)
    print(" s03c_ais_fiscal_compliance_validation.py — 4-Source External Validation")
    print("=" * 72)
    summary = {
        "gfw": run_gfw_validation(),
        "oecd_fse": run_oecd_fse(),
        "euip": run_euip_compliance(),
        "wb_ej": run_wb_environmental_justice(),
    }
    with open(os.path.join(RESULTS_DIR, "s03c_validation_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved results/s03c_validation_summary.json and all 4 validation tables cleanly.")


if __name__ == "__main__":
    main()
