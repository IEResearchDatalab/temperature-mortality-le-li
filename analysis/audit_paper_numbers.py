#!/usr/bin/env python3
"""Independent recomputation of the numbers reported in the LE65/LI65+ paper.

Requires: pooled Part 03/04 outputs under BATCH_ROOT
  (geographies/ssp<k>/<level>/<id>/03_master_table.csv,
   04_within_branch_period_decomposition.csv, 04_le_li_levels.csv)
  and the Figure 1 data CSVs under FIG1_DATA (figure01_absolute_risk_data_<geo>.csv)
  and FIG1_P95_DATA (same files for the P5/P95 threshold version).
Produces: OUT_DIR/audit_*.csv (one long table per family of numbers).
How to run (repository root on vangelis):
  BATCH_ROOT=results/europe/heatsplit_20261013 \
  FIG1_DATA=results/figure_axis_scales_20261204/data \
  FIG1_P95_DATA=results/figure_axis_scales_20261209_p05_p95/data \
  OUT_DIR=results/audit_20261211 python3 analysis/audit_paper_numbers.py
Notes: written for the 11 Dec 2026 audit. It does not reuse the earlier check
  scripts or the paper_table*.R code: life tables, lifetime risk, gains,
  heat-deleted erosion and LI65+ levels are recomputed here from the pooled
  single-age death and population counts. Horiuchi contributions are read from
  Part 04 and checked to close on the gains recomputed here.
  SSP1 uses the exploratory 0.9995 survival replacement; SSP2 bypasses the
  mortality-shape check for 12 Swiss cities.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd

BATCH = Path(os.environ.get("BATCH_ROOT", "results/europe/heatsplit_20261013"))
FIG1 = Path(os.environ.get("FIG1_DATA", "results/figure_axis_scales_20261204/data"))
FIG1_P95 = Path(os.environ.get("FIG1_P95_DATA", "results/figure_axis_scales_20261209_p05_p95/data"))
OUT = Path(os.environ.get("OUT_DIR", "results/audit_20261211"))
OUT.mkdir(parents=True, exist_ok=True)

GEOS = [("europe", "EUROPE", "Europe", "europe"),
        ("region", "Northern", "Northern Europe", "northern"),
        ("region", "Western", "Western Europe", "western"),
        ("region", "Eastern", "Eastern Europe", "eastern"),
        ("region", "Southern", "Southern Europe", "southern")]
COLD = ["ExtrCold", "ModCold"]
HEAT = ["ModHeat", "NormExtrHeat", "ExtrHeat"]
TEMP = COLD + HEAT
CAUSES = TEMP + ["rest"]
AGES = np.arange(65, 101)
PERIODS = {"2020-24": range(2020, 2025), "2055-59": range(2055, 2060), "2095-99": range(2095, 2100)}


# ---------------------------------------------------------------- life table
def life_table(mx_by_cause):
    """mx_by_cause: DataFrame index age 65..100, columns causes. Open interval at 100.
    Constant hazard within each single year; LI65+ = SD of age at death with deaths
    placed at mid-interval (x + 0.5), as in Lloyd et al. 2024a Text S1."""
    m = mx_by_cause.sum(axis=1).to_numpy()
    n = len(m)
    q = np.empty(n)
    q[:-1] = 1 - np.exp(-m[:-1])
    q[-1] = 1.0
    l = np.empty(n)
    l[0] = 1.0
    for i in range(1, n):
        l[i] = l[i - 1] * (1 - q[i - 1])
    d = l * q
    L = np.where(m > 0, d / np.where(m > 0, m, 1), l)
    e65 = L.sum() / l[0]
    x = AGES - 65 + 0.5
    li = np.sqrt((d * (x - e65) ** 2).sum())
    frac = mx_by_cause.div(mx_by_cause.sum(axis=1), axis=0)
    dc = frac.mul(d, axis=0)  # life-table deaths by cause
    return {"LE65": e65, "LI65": li,
            "lifetime_all": 100 * dc[[c for c in TEMP if c in dc]].sum().sum(),
            "lifetime_heat": 100 * dc[[c for c in HEAT if c in dc]].sum().sum(),
            "lifetime_cold": 100 * dc[[c for c in COLD if c in dc]].sum().sum()}


def schedules(master, years):
    x = master[master.year.isin(years)].copy()
    x["mx"] = x.deaths_component / x["pop"]
    s = x.groupby(["branch", "age", "range"]).mx.mean().unstack("range")
    return {b: s.loc[b][CAUSES] for b in ["with_cc", "without_cc"]}


rows_lt, rows_dec, rows_li_dec = [], [], []
for ssp in (1, 2, 3):
    for level, gid, label, short in GEOS:
        gdir = BATCH / "geographies" / f"ssp{ssp}" / level / gid
        master = pd.read_csv(gdir / "03_master_table.csv",
                             usecols=["branch", "year", "age", "range", "pop", "deaths_component"])
        # Life-table quantities by period, branch; period-mean rates.
        for p, yrs in PERIODS.items():
            sch = schedules(master, yrs)
            for b, s in sch.items():
                full = life_table(s)
                noheat = life_table(s.drop(columns=HEAT))
                rows_lt.append(dict(ssp=ssp, geography=label, period=p, branch=b, basis="period_mean_rates",
                                    **full, LE65_heat_deleted=noheat["LE65"]))
        # Mean of annual life tables (the basis of 04_le_li_levels.csv and Table 2 levels).
        for p, yrs in PERIODS.items():
            for b in ["with_cc", "without_cc"]:
                les, lis = [], []
                for y in yrs:
                    xx = master[(master.year == y) & (master.branch == b)].copy()
                    xx["mx"] = xx.deaths_component / xx["pop"]
                    s = xx.pivot(index="age", columns="range", values="mx")[CAUSES]
                    r = life_table(s)
                    les.append(r["LE65"]); lis.append(r["LI65"])
                rows_lt.append(dict(ssp=ssp, geography=label, period=p, branch=b, basis="mean_of_annual",
                                    LE65=np.mean(les), LI65=np.mean(lis)))
        # Horiuchi contributions (Part 04), with_cc and without_cc branches.
        dec = pd.read_csv(gdir / "04_within_branch_period_decomposition.csv")
        dec = dec[dec.gcm == "ENSEMBLE"].copy()
        dec["from"] = dec.period_from.str[:4].astype(int)
        dec["to"] = dec.period_to.str[:4].astype(int)
        dec = dec[(dec["from"] >= 2020) & (dec["to"] <= 2095)]
        dec["ssp"] = ssp
        dec["geography"] = label
        rows_dec.append(dec[["ssp", "geography", "branch", "from", "to", "age", "cause",
                             "le_contribution", "li_contribution"]])

lt = pd.DataFrame(rows_lt)
lt.to_csv(OUT / "audit_life_tables.csv", index=False)
dec = pd.concat(rows_dec)
dec.to_csv(OUT / "audit_decomposition_long.csv.gz", index=False)

# ---------------------------------------------------------------- LE65 / LI65 summaries
pm = lt[lt.basis == "period_mean_rates"].set_index(["ssp", "geography", "period", "branch"])
ma = lt[lt.basis == "mean_of_annual"].set_index(["ssp", "geography", "period", "branch"])
summ = []
for ssp in (1, 2, 3):
    for _, _, label, _ in GEOS:
        def v(t, p, b, col):
            return t.loc[(ssp, label, p, b), col]
        g1 = v(pm, "2095-99", "with_cc", "LE65") - v(pm, "2020-24", "with_cc", "LE65")
        g0 = v(pm, "2095-99", "without_cc", "LE65") - v(pm, "2020-24", "without_cc", "LE65")
        g1h = v(pm, "2095-99", "with_cc", "LE65_heat_deleted") - v(pm, "2020-24", "with_cc", "LE65_heat_deleted")
        g0h = v(pm, "2095-99", "without_cc", "LE65_heat_deleted") - v(pm, "2020-24", "without_cc", "LE65_heat_deleted")
        all_loss, cold_only_loss = g0 - g1, g0h - g1h
        d = dec[(dec.ssp == ssp) & (dec.geography == label) & (dec.branch == "with_cc")]
        dwo = dec[(dec.ssp == ssp) & (dec.geography == label) & (dec.branch == "without_cc")]
        le_c = d.groupby("cause").le_contribution.sum() * 12
        li_c = d.groupby("cause").li_contribution.sum() * 12
        li_with = ma.loc[(ssp, label, "2095-99", "with_cc"), "LI65"] - ma.loc[(ssp, label, "2020-24", "with_cc"), "LI65"]
        li_wo = ma.loc[(ssp, label, "2095-99", "without_cc"), "LI65"] - ma.loc[(ssp, label, "2020-24", "without_cc"), "LI65"]
        li_with_pm = v(pm, "2095-99", "with_cc", "LI65") - v(pm, "2020-24", "with_cc", "LI65")
        li_wo_pm = v(pm, "2095-99", "without_cc", "LI65") - v(pm, "2020-24", "without_cc", "LI65")
        summ.append(dict(
            ssp=ssp, geography=label,
            LE65_2020_24_with=v(pm, "2020-24", "with_cc", "LE65"),
            LE65_2095_99_with=v(pm, "2095-99", "with_cc", "LE65"),
            gain_with_years=g1, gain_without_years=g0,
            gain_with_years_mean_annual=ma.loc[(ssp, label, "2095-99", "with_cc"), "LE65"] - ma.loc[(ssp, label, "2020-24", "with_cc"), "LE65"],
            decomp_closure_years=d.le_contribution.sum() - g1,
            cold_months=le_c[COLD].sum(), heat_months=le_c[HEAT].sum(), temp_months=le_c[TEMP].sum(),
            modcold_share_of_cold_pct=100 * le_c["ModCold"] / le_c[COLD].sum(),
            cold_pct_gain=100 * le_c[COLD].sum() / (12 * g1), heat_pct_gain=100 * le_c[HEAT].sum() / (12 * g1),
            temp_pct_gain=100 * le_c[TEMP].sum() / (12 * g1),
            ModHeat_months=le_c["ModHeat"], NormExtrHeat_months=le_c["NormExtrHeat"], ExtrHeat_months=le_c["ExtrHeat"],
            warming_change_in_gain_pct=-100 * all_loss / g0,
            warming_loss_months=12 * all_loss,
            heat_alone_heat_deleted_change_pct=-100 * (all_loss - cold_only_loss) / g0,
            LI65_2020_24_with=ma.loc[(ssp, label, "2020-24", "with_cc"), "LI65"],
            LI65_2095_99_with=ma.loc[(ssp, label, "2095-99", "with_cc"), "LI65"],
            LI65_2020_24_without=ma.loc[(ssp, label, "2020-24", "without_cc"), "LI65"],
            LI65_change_with_years=li_with, LI65_change_without_years=li_wo,
            LI65_warming_effect_months=12 * (li_with - li_wo),
            LI65_warming_effect_months_period_mean=12 * (li_with_pm - li_wo_pm),
            LI65_decomp_total_months=d.li_contribution.sum() * 12,
            LI_cold_months=li_c[COLD].sum(), LI_heat_months=li_c[HEAT].sum(), LI_temp_months=li_c[TEMP].sum(),
            LI_temp_share_of_fall_pct=100 * li_c[TEMP].sum() / (12 * li_with),
            LI_cold_share_of_temp_pct=100 * li_c[COLD].sum() / li_c[TEMP].sum(),
            LI_heat_share_of_temp_pct=100 * li_c[HEAT].sum() / li_c[TEMP].sum(),
            LI_NormExtr_share_of_heat_pct=100 * li_c["NormExtrHeat"] / li_c[HEAT].sum(),
            lifetime_all_2020_24=v(pm, "2020-24", "with_cc", "lifetime_all"),
            lifetime_all_2055_59=v(pm, "2055-59", "with_cc", "lifetime_all"),
            lifetime_all_2095_99=v(pm, "2095-99", "with_cc", "lifetime_all"),
            lifetime_heat_2095_99=v(pm, "2095-99", "with_cc", "lifetime_heat"),
        ))
summ = pd.DataFrame(summ)
summ.to_csv(OUT / "audit_le_li_summary.csv", index=False)

# ---------------------------------------------------------------- decomposition details
det = []
for (ssp, label), d in dec[dec.branch == "with_cc"].groupby(["ssp", "geography"]):
    d = d.copy()
    d["grp"] = np.where(d.cause.isin(COLD), "cold", np.where(d.cause.isin(HEAT), "heat", "rest"))
    d["old"] = np.where(d.age >= 85, "85+", "65-84")
    d["interval"] = np.where(d["to"] <= 2055, "2020-55", "2055-95")
    yrs = {"2020-55": 35, "2055-95": 40}
    for (iv, old, grp), z in d.groupby(["interval", "old", "grp"]):
        det.append(dict(ssp=ssp, geography=label, kind="le_interval_age", interval=iv, age=old, group=grp,
                        months=12 * z.le_contribution.sum(),
                        months_per_decade=12 * z.le_contribution.sum() * 10 / yrs[iv]))
    for (old, grp), z in d.groupby(["old", "grp"]):
        det.append(dict(ssp=ssp, geography=label, kind="le_whole_age", interval="2020-95", age=old, group=grp,
                        months=12 * z.le_contribution.sum()))
    for (iv, grp), z in d.groupby(["interval", "grp"]):
        det.append(dict(ssp=ssp, geography=label, kind="le_interval", interval=iv, age="65+", group=grp,
                        months=12 * z.le_contribution.sum(),
                        months_per_decade=12 * z.le_contribution.sum() * 10 / yrs[iv]))
    # decade steps (pairs of five-year steps ending in each decade)
    d["decade"] = (d["to"] // 10) * 10
    for (dc, grp), z in d.groupby(["decade", "grp"]):
        det.append(dict(ssp=ssp, geography=label, kind="le_decade", interval=f"{dc}s", age="65+", group=grp,
                        months=12 * z.le_contribution.sum()))
    # 5-year bands: heat vs cold by band and interval (oldest ages where heat took more than cold added)
    d["band"] = np.minimum((d.age // 5) * 5, 95)
    for (iv, band, grp), z in d.groupby(["interval", "band", "grp"]):
        det.append(dict(ssp=ssp, geography=label, kind="le_band", interval=iv, age=str(band), group=grp,
                        months=12 * z.le_contribution.sum()))
        det.append(dict(ssp=ssp, geography=label, kind="li_band", interval=iv, age=str(band), group=grp,
                        months=12 * z.li_contribution.sum()))
    for (iv, grp, cause), z in d.groupby(["interval", "grp", "cause"]):
        pass
    # LI crossover (first 5-year band with non-negative cold contribution) and sums below/above
    for iv, z in d.groupby("interval"):
        cb = z[z.grp == "cold"].groupby("band").li_contribution.sum().sort_index()
        nonneg = cb[cb >= 0]
        cross = int(nonneg.index[0]) if len(nonneg) else None
        det.append(dict(ssp=ssp, geography=label, kind="li_crossover", interval=iv, age=str(cross), group="cold"))
    whole_cross = {}
    for iv, z in d.groupby("interval"):
        cb = z[z.grp == "cold"].groupby("band").li_contribution.sum()
        nonneg = cb[cb >= 0].sort_index()
        cross = int(nonneg.index[0]) if len(nonneg) else 999
        for grp in ["cold", "heat"]:
            zz = z[z.grp == grp]
            det.append(dict(ssp=ssp, geography=label, kind="li_below_above_crossover", interval=iv, age="below",
                            group=grp, months=12 * zz[zz.band < cross].li_contribution.sum()))
            det.append(dict(ssp=ssp, geography=label, kind="li_below_above_crossover", interval=iv, age="above",
                            group=grp, months=12 * zz[zz.band >= cross].li_contribution.sum()))
    for (old, grp), z in d.groupby(["old", "grp"]):
        det.append(dict(ssp=ssp, geography=label, kind="li_whole_age", interval="2020-95", age=old, group=grp,
                        months=12 * z.li_contribution.sum()))
det = pd.DataFrame(det)
det.to_csv(OUT / "audit_decomposition_details.csv", index=False)


# ---------------------------------------------------------------- absolute risk (Figure 1 basis)
def risk_tables(folder, tag):
    out = []
    for _, _, label, short in GEOS:
        f = pd.read_csv(folder / f"figure01_absolute_risk_data_{short}.csv")
        f["age_band"] = f.age_band.str.replace("–", "-")
        f["grp"] = np.where(f.range.isin(COLD), "cold", "heat")
        pop = f.groupby(["ssp", "year_start", "branch", "age_band"]).population.first()
        # band level
        for (ssp, ys, br, band), z in f.groupby(["ssp", "year_start", "branch", "age_band"]):
            r = z.set_index("range").risk
            an = z.set_index("range").band_an
            out.append(dict(source=tag, geography=label, ssp=ssp, year_start=ys, branch=br, age=band,
                            temp=r.sum(), cold=r[COLD].sum(), heat=r[HEAT].sum(),
                            ModCold=r["ModCold"], ExtrCold=r["ExtrCold"], ModHeat=r["ModHeat"],
                            NormExtrHeat=r["NormExtrHeat"], ExtrHeat=r["ExtrHeat"],
                            an_heat=an[HEAT].sum(), an_temp=an[TEMP].sum(), an_ExtrHeat=an["ExtrHeat"],
                            an_NormExtrHeat=an["NormExtrHeat"], an_ModHeat=an["ModHeat"],
                            an_cold=an[COLD].sum(), an_ModCold=an["ModCold"], population=pop[(ssp, ys, br, band)]))
    b = pd.DataFrame(out)
    groups = {"85+": ["85-89", "90-94", "95+"], "65-74": ["65-69", "70-74"], "75-84": ["75-79", "80-84"],
              "65+": ["65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95+"]}
    agg = []
    cols = ["temp", "cold", "heat", "ModCold", "ExtrCold", "ModHeat", "NormExtrHeat", "ExtrHeat"]
    ancols = [c for c in b.columns if c.startswith("an_")]
    for gname, bands in groups.items():
        z = b[b.age.isin(bands)]
        for keys, zz in z.groupby(["source", "geography", "ssp", "year_start", "branch"]):
            w = zz.population / zz.population.sum()
            row = dict(zip(["source", "geography", "ssp", "year_start", "branch"], keys), age=gname)
            for c in cols:
                row[c] = (zz[c] * w).sum()
            for c in ancols:
                row[c] = zz[c].sum()
            row["population"] = zz.population.sum()
            agg.append(row)
    allr = pd.concat([b, pd.DataFrame(agg)], ignore_index=True)
    # shares on both bases
    allr["heat_share_temp_risk_pct"] = 100 * allr.heat / allr.temp
    allr["episodic_reach_risk_pct"] = 100 * allr.ExtrHeat / allr.heat
    allr["sustained_reach_risk_pct"] = 100 * (allr.ExtrHeat + allr.NormExtrHeat) / allr.heat
    allr["normal_extreme_share_risk_pct"] = 100 * allr.NormExtrHeat / allr.heat
    allr["moderate_heat_share_risk_pct"] = 100 * allr.ModHeat / allr.heat
    allr["modcold_share_cold_risk_pct"] = 100 * allr.ModCold / allr.cold
    allr["heat_share_temp_an_pct"] = 100 * allr.an_heat / allr.an_temp
    allr["episodic_reach_an_pct"] = 100 * allr.an_ExtrHeat / allr.an_heat
    allr["sustained_reach_an_pct"] = 100 * (allr.an_ExtrHeat + allr.an_NormExtrHeat) / allr.an_heat
    allr["normal_extreme_share_an_pct"] = 100 * allr.an_NormExtrHeat / allr.an_heat
    allr["moderate_heat_share_an_pct"] = 100 * allr.an_ModHeat / allr.an_heat
    allr["modcold_share_cold_an_pct"] = 100 * allr.an_ModCold / allr.an_cold
    allr["beyond_episodic_risk"] = allr.heat - allr.ExtrHeat
    return allr


risk = pd.concat([risk_tables(FIG1, "P2.5_P97.5"), risk_tables(FIG1_P95, "P5_P95")], ignore_index=True)
risk.to_csv(OUT / "audit_risk_by_age.csv", index=False)

# Independent cross-check of the Figure 1 risk from the pooled single-age master tables
# (PCLM single ages summed to 5-year bands; differs from Figure 1's exact-band demography
# only through the single-age disaggregation).
chk = []
for ssp in (1, 2, 3):
    for level, gid, label, short in GEOS:
        master = pd.read_csv(BATCH / "geographies" / f"ssp{ssp}" / level / gid / "03_master_table.csv",
                             usecols=["branch", "year", "age", "range", "pop", "deaths_component"])
        for ys in (2020, 2055, 2095):
            x = master[master.year.between(ys, ys + 4)].copy()
            x["band"] = np.minimum((x.age // 5) * 5, 95)
            pop = x[x.range == "rest"].groupby(["branch", "band"])["pop"].sum()
            dth = x.groupby(["branch", "band"]).deaths_component.sum()
            grp = x.assign(g=np.where(x.range.isin(COLD), "cold", np.where(x.range.isin(HEAT), "heat", "rest"))) \
                .groupby(["branch", "band", "g"]).deaths_component.sum().unstack("g")
            p = 1 - np.exp(-dth / pop)
            for (br, band) in pop.index:
                for g in ["cold", "heat"]:
                    chk.append(dict(geography=label, ssp=ssp, year_start=ys, branch=br,
                                    age=f"{band}-{band + 4}" if band < 95 else "95+", group=g,
                                    risk_master=1e5 * grp.loc[(br, band), g] / dth[(br, band)] * p[(br, band)]))
chk = pd.DataFrame(chk)
f1 = risk[(risk.source == "P2.5_P97.5")].melt(id_vars=["geography", "ssp", "year_start", "branch", "age"],
                                              value_vars=["cold", "heat"], var_name="group", value_name="risk_fig1")
chk = chk.merge(f1, on=["geography", "ssp", "year_start", "branch", "age", "group"])
chk["rel_diff_pct"] = 100 * (chk.risk_master / chk.risk_fig1 - 1)
chk.to_csv(OUT / "audit_fig1_vs_master_risk.csv", index=False)
print("Figure 1 vs master-table band risk: max |rel diff| % =", chk.rel_diff_pct.abs().max())
print(summ[["ssp", "geography", "gain_with_years", "warming_change_in_gain_pct",
            "heat_alone_heat_deleted_change_pct", "decomp_closure_years"]].round(4).to_string())
