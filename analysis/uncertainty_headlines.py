#!/usr/bin/env python3
"""Per-run (19 GCMs x 500 ERF draws) intervals for the paper's headline numbers.

Requires: stored per-run outputs of analysis/run_erf_uncertainty.sh
  <UNC_ROOT_SSPk>/part01/ssp<k>/<GCM>/{pooled_counts,experiment_metrics}.parquet
  and the pooled central tables <BATCH_ROOT>/geographies/ssp<k>/<level>/<id>/03_master_table.csv
  (single-age population and projected all-cause deaths).
Produces: OUT_DIR/uncertainty_headline_runs_ssp<k>.parquet (one row per GCM x draw x geography),
  OUT_DIR/uncertainty_headline_summary.csv (central, 2.5/97.5 percentiles, GCM-only and ERF-only ranges),
  OUT_DIR/uncertainty_reconstruction_checks.csv (agreement with the metrics stored by the runs).
How to run (repository root on vangelis):
  BATCH_ROOT=results/europe/heatsplit_20261013 \
  UNC_ROOT_SSP3=results/europe/uncertainty_20261124_fullmetrics \
  UNC_ROOT_SSP2=results/europe/uncertainty_20261110 \
  UNC_ROOT_SSP1=results/europe/uncertainty_20261112_ssp1_sensitivity \
  CENTRAL_DIR=results/audit_20261211/fig1_corrected \
  OUT_DIR=results/uncertainty_headlines_20261211 python3 analysis/uncertainty_headlines.py
Notes: no rerun of the attribution. Where a run stored a metric itself (lifetime risk 2095-99,
  gains, erosion ratios, persistent share, SSP3 LI65+ warming effect) the stored exact value is used. Each run's pooled age-group ANs are spread over single
  ages with the pooled projected all-cause deaths (the runs stored age-group ANs only); the
  reconstruction is checked against the life-table metrics the runs computed with city-level
  weights (uncertainty_reconstruction_checks.csv). Horiuchi decompositions (Table 2 cold/heat
  shares, Figures 2-3) are not repeated per run. Central values are the canonical central
  pipeline (ERF point estimates, mean ANs over 19 GCMs) under the same definition, read from
  CENTRAL_DIR (analysis/audit_paper_numbers.py). SSP1 is the exploratory 0.9995 sensitivity;
  SSP2 bypasses the mortality-shape check for 12 Swiss cities.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BATCH = Path(os.environ.get("BATCH_ROOT", "results/europe/heatsplit_20261013"))
ROOTS = {3: Path(os.environ.get("UNC_ROOT_SSP3", "results/europe/uncertainty_20261124_fullmetrics")),
         2: Path(os.environ.get("UNC_ROOT_SSP2", "results/europe/uncertainty_20261110")),
         1: Path(os.environ.get("UNC_ROOT_SSP1", "results/europe/uncertainty_20261112_ssp1_sensitivity"))}
CENTRAL = Path(os.environ.get("CENTRAL_DIR", "results/audit_20261211/fig1_corrected"))
OUT = Path(os.environ.get("OUT_DIR", "results/uncertainty_headlines_20261211"))
SSPS = [int(x) for x in os.environ.get("SSP_SET", "3,2,1").split(",")]
OUT.mkdir(parents=True, exist_ok=True)

GEOS = {"Europe": ("europe", "EUROPE"), "Northern Europe": ("region", "Northern"),
        "Western Europe": ("region", "Western"), "Eastern Europe": ("region", "Eastern"),
        "Southern Europe": ("region", "Southern")}
RANGES = ["ExtrCold", "ModCold", "ModHeat", "NormExtrHeat", "ExtrHeat"]
COLD, HEAT = [0, 1], [2, 3, 4]
AGEGROUPS = ["65-74", "75-84", "85+"]
AGES = np.arange(65, 101)
AG_OF_AGE = np.where(AGES <= 74, 0, np.where(AGES <= 84, 1, 2))
PERIODS = {"2020-24": 2020, "2055-59": 2055, "2095-99": 2095}
BRANCHES = ["with_cc", "without_cc"]


def life_table(mx):
    """mx: [..., age, cause] with causes = 5 ranges + rest (last). Returns dict of [...] arrays."""
    m = mx.sum(-1)
    q = 1 - np.exp(-m)
    q[..., -1] = 1.0
    l = np.ones_like(m)
    l[..., 1:] = np.cumprod(1 - q[..., :-1], axis=-1)
    d = l * q
    L = np.where(m > 0, d / np.where(m > 0, m, 1), l)
    e65 = L.sum(-1)
    x = AGES - 65 + 0.5
    li = np.sqrt((d * (x - e65[..., None]) ** 2).sum(-1))
    frac = mx / m[..., None]
    dc = frac * d[..., None]
    return {"LE65": e65, "LI65": li, "lt_all": 100 * dc[..., :5].sum((-1, -2)),
            "lt_heat": 100 * dc[..., HEAT].sum((-1, -2)), "lt_cold": 100 * dc[..., COLD].sum((-1, -2))}


def demography(ssp, geo):
    level, gid = GEOS[geo]
    m = pd.read_csv(BATCH / "geographies" / f"ssp{ssp}" / level / gid / "03_master_table.csv",
                    usecols=["branch", "year", "age", "range", "pop", "death"])
    m = m[(m.range == "rest") & (m.branch == "with_cc")]
    years = sorted(m.year.unique())
    pop = m.pivot(index="year", columns="age", values="pop").loc[years, AGES].to_numpy()
    death = m.pivot(index="year", columns="age", values="death").loc[years, AGES].to_numpy()
    gdeath = np.stack([death[:, AG_OF_AGE == g].sum(1) for g in range(3)], 1)  # [year, ag]
    w = death / gdeath[:, AG_OF_AGE]  # within-group death weight per single age
    return np.array(years), pop, death, w


def run_metrics(an, years, pop, death, w):
    """an: [draw, branch, year, agegroup, range] for one geography. Returns dict of [draw] arrays."""
    out = {}
    single = an[:, :, :, AG_OF_AGE, :] * w[None, None, :, :, None]  # [draw, branch, year, age, range]
    rest = death[None] - single[:, 1].sum(-1)  # [draw, year, age]; without-CC temperature deaths
    rest = np.maximum(rest, 0)
    lt = {}
    for p, y0 in PERIODS.items():
        idx = np.where((years >= y0) & (years <= y0 + 4))[0]
        for bi, b in enumerate(BRANCHES):
            temp = single[:, bi][:, idx] / pop[idx][None, :, :, None]
            mx_temp = temp.mean(1)  # [draw, age, range]
            mx_rest = (rest[:, idx] / pop[idx][None]).mean(1)  # [draw, age]
            mx = np.concatenate([mx_temp, mx_rest[..., None]], -1)
            lt[(p, b)] = life_table(mx)
            mx_noheat = mx.copy()
            mx_noheat[..., HEAT] = 0
            lt[(p, b, "noheat")] = life_table(mx_noheat)["LE65"]
            # absolute risk by 5-year band (Figure 1 basis, pipeline demography)
            for band, (a0, a1) in {"65-69": (65, 69), "85-89": (85, 89)}.items():
                ai = np.where((AGES >= a0) & (AGES <= a1))[0]
                an_r = single[:, bi][:, idx][:, :, ai].sum((1, 2))  # [draw, range]
                # all-cause deaths in the band: rest + this branch's temperature deaths
                dtot = single[:, bi][:, idx][:, :, ai].sum((1, 2, 3)) + rest[:, idx][:, :, ai].sum((1, 2))
                py = pop[idx][:, ai].sum()
                prob = 1 - np.exp(-dtot / py)
                rk = 1e5 * an_r / dtot[:, None] * prob[:, None]
                out[f"risk_temp_{band}_{p}_{b}"] = rk.sum(-1)
                out[f"risk_cold_{band}_{p}_{b}"] = rk[:, COLD].sum(-1)
                out[f"risk_heat_{band}_{p}_{b}"] = rk[:, HEAT].sum(-1)
                if band == "85-89":
                    out[f"risk_ExtrHeat_{band}_{p}_{b}"] = rk[:, 4]
                    out[f"risk_NormExtrHeat_{band}_{p}_{b}"] = rk[:, 3]
            # 85+ shares (age-group ANs; equal to population-weighted band risks to <0.1 pp)
            a85 = an[:, bi][:, idx][:, :, 2].sum(1)  # [draw, range]
            heat = a85[:, HEAT].sum(-1)
            out[f"heat_share_85plus_{p}_{b}"] = 100 * heat / a85.sum(-1)
            out[f"episodic_reach_85plus_{p}_{b}"] = 100 * a85[:, 4] / heat
            out[f"sustained_reach_85plus_{p}_{b}"] = 100 * (a85[:, 3] + a85[:, 4]) / heat
            out[f"normal_extreme_share_85plus_{p}_{b}"] = 100 * a85[:, 3] / heat
            out[f"moderate_heat_share_85plus_{p}_{b}"] = 100 * a85[:, 2] / heat
            out[f"lifetime_risk_all_{p}_{b}"] = lt[(p, b)]["lt_all"]
            out[f"lifetime_risk_heat_{p}_{b}"] = lt[(p, b)]["lt_heat"]
            out[f"LE65_{p}_{b}"] = lt[(p, b)]["LE65"]
            out[f"LI65_{p}_{b}"] = lt[(p, b)]["LI65"]
    g1 = lt[("2095-99", "with_cc")]["LE65"] - lt[("2020-24", "with_cc")]["LE65"]
    g0 = lt[("2095-99", "without_cc")]["LE65"] - lt[("2020-24", "without_cc")]["LE65"]
    g1h = lt[("2095-99", "with_cc", "noheat")] - lt[("2020-24", "with_cc", "noheat")]
    g0h = lt[("2095-99", "without_cc", "noheat")] - lt[("2020-24", "without_cc", "noheat")]
    out["gain_with_years"] = g1
    out["gain_without_years"] = g0
    out["warming_change_in_gain_pct"] = -100 * (g0 - g1) / g0
    out["warming_change_in_gain_months"] = -12 * (g0 - g1)
    out["heat_alone_change_in_gain_pct"] = -100 * ((g0 - g1) - (g0h - g1h)) / g0
    li1 = lt[("2095-99", "with_cc")]["LI65"] - lt[("2020-24", "with_cc")]["LI65"]
    li0 = lt[("2095-99", "without_cc")]["LI65"] - lt[("2020-24", "without_cc")]["LI65"]
    out["LI65_change_with_years"] = li1
    out["LI65_warming_effect_months"] = 12 * (li1 - li0)
    for b in BRANCHES:
        for col in ["temp", "cold", "heat"]:
            out[f"risk_change_{col}_85-89_{b}_pct"] = 100 * (out[f"risk_{col}_85-89_2095-99_{b}"] /
                                                            out[f"risk_{col}_85-89_2020-24_{b}"] - 1)
        for p in PERIODS:
            out[f"ratio_temp_85-89_to_65-69_{p}_{b}"] = out[f"risk_temp_85-89_{p}_{b}"] / out[f"risk_temp_65-69_{p}_{b}"]
    out["risk_change_heat_65-69_with_cc_pct"] = 100 * (out["risk_heat_65-69_2095-99_with_cc"] / out["risk_heat_65-69_2020-24_with_cc"] - 1)
    # climate-change share: bounded alternative to the 'persistent share'
    end = np.where((years >= 2095) & (years <= 2099))[0]
    tot = an[:, :, end].sum((2, 3))  # [draw, branch, range]
    out["persistent_share_pct"] = 100 * tot[:, 1].sum(-1) / tot[:, 0].sum(-1)
    out["net_climate_change_deaths_share_pct"] = 100 * (tot[:, 0].sum(-1) - tot[:, 1].sum(-1)) / tot[:, 0].sum(-1)
    out["heat_climate_change_deaths_share_of_heat_pct"] = 100 * (tot[:, 0, HEAT].sum(-1) - tot[:, 1, HEAT].sum(-1)) / tot[:, 0, HEAT].sum(-1)
    return out


rows, checks = [], []
for ssp in SSPS:
    root = ROOTS[ssp] / "part01" / f"ssp{ssp}"
    gcms = sorted(p.name for p in root.iterdir() if (p / ".done").exists())
    if os.environ.get("GCM_LIMIT"):
        gcms = gcms[:int(os.environ["GCM_LIMIT"])]
    dem = {g: demography(ssp, g) for g in GEOS}
    for gcm in gcms:
        t = pq.read_table(root / gcm / "pooled_counts.parquet").to_pandas()
        t["draw"] = t.draw.astype(int)
        t["year"] = t.year.astype(int)
        draws = np.sort(t.draw.unique())
        stored = pq.read_table(root / gcm / "experiment_metrics.parquet").to_pandas()
        for geo in GEOS:
            years, pop, death, w = dem[geo]
            z = t[t.geography == geo]
            arr = np.zeros((len(draws), 2, len(years), 3, 5))
            di = np.searchsorted(draws, z.draw.to_numpy())
            bi = np.where(z.branch.to_numpy() == "with_cc", 0, 1)
            yi = np.searchsorted(years, z.year.to_numpy())
            gi = pd.Categorical(z.agegroup, categories=AGEGROUPS).codes
            ri = pd.Categorical(z.range, categories=RANGES).codes
            arr[di, bi, yi, gi, ri] = z.an.to_numpy()
            met = run_metrics(arr, years, pop, death, w)
            df = pd.DataFrame(met)
            df.insert(0, "draw", draws)
            df.insert(0, "geography", geo)
            df.insert(0, "gcm", gcm)
            df.insert(0, "ssp", ssp)
            rows.append(df)
            s = stored[stored.geography == geo].set_index("draw").loc[draws]
            for mine, theirs in [("lifetime_risk_all_2095-99_with_cc", "lifetime_risk_all_pct"),
                                 ("gain_with_years", "g1_years"), ("gain_without_years", "g0_years"),
                                 ("warming_change_in_gain_pct", "all_erosion_ratio_pct"),
                                 ("heat_alone_change_in_gain_pct", "heat_erosion_ratio_pct"),
                                 ("persistent_share_pct", "persistent_share_pct"),
                                 ("LI65_warming_effect_months", "LI65plus_warming_effect_on_change_months")]:
                if theirs not in s:
                    continue
                v_mine = df[mine].to_numpy()
                v_theirs = s[theirs].to_numpy()
                if theirs in ("all_erosion_ratio_pct", "heat_erosion_ratio_pct"):
                    v_theirs = -v_theirs
                checks.append(dict(ssp=ssp, gcm=gcm, geography=geo, metric=mine, stored=theirs,
                                   max_abs_diff=float(np.max(np.abs(v_mine - v_theirs))),
                                   mean_abs_diff=float(np.mean(np.abs(v_mine - v_theirs)))))
                # Use the exact value stored by the run (city-level single-age weights).
                rows[-1][mine] = v_theirs
        print(f"SSP{ssp} {gcm} done", flush=True)
    runs = pd.concat([r for r in rows if r.ssp.iloc[0] == ssp])
    runs.to_parquet(OUT / f"uncertainty_headline_runs_ssp{ssp}.parquet", index=False)

runs = pd.concat(rows)
pd.DataFrame(checks).to_csv(OUT / "uncertainty_reconstruction_checks.csv", index=False)

# ---------------------------------------------------------------- summary
metric_cols = [c for c in runs.columns if c not in ("ssp", "gcm", "geography", "draw")]
long = runs.melt(id_vars=["ssp", "gcm", "geography", "draw"], value_vars=metric_cols, var_name="metric")
q = lambda s, p: s.quantile(p)
comb = long.groupby(["ssp", "geography", "metric"]).value.agg(
    run_median="median", low=lambda s: q(s, 0.025), high=lambda s: q(s, 0.975),
    share_negative_pct=lambda s: 100 * (s < 0).mean(), n_runs="size").reset_index()
gcm = long.groupby(["ssp", "geography", "metric", "gcm"]).value.mean().groupby(["ssp", "geography", "metric"]).agg(
    gcm_low=lambda s: q(s, 0.025), gcm_high=lambda s: q(s, 0.975)).reset_index()
erf = long.groupby(["ssp", "geography", "metric", "draw"]).value.mean().groupby(["ssp", "geography", "metric"]).agg(
    erf_low=lambda s: q(s, 0.025), erf_high=lambda s: q(s, 0.975)).reset_index()
summ = comb.merge(gcm, on=["ssp", "geography", "metric"]).merge(erf, on=["ssp", "geography", "metric"])

# canonical central values (same definitions) from the audit tables
S = pd.read_csv(CENTRAL / "audit_le_li_summary.csv")
L = pd.read_csv(CENTRAL / "audit_life_tables.csv")
R = pd.read_csv(CENTRAL / "audit_risk_by_age.csv")
R = R[R.source == "P2.5_P97.5"]
cen = []
for _, s in S.iterrows():
    k = dict(ssp=s.ssp, geography=s.geography)
    cen += [dict(**k, metric="gain_with_years", central=s.gain_with_years),
            dict(**k, metric="gain_without_years", central=s.gain_without_years),
            dict(**k, metric="warming_change_in_gain_pct", central=s.warming_change_in_gain_pct),
            dict(**k, metric="warming_change_in_gain_months", central=-s.warming_loss_months),
            dict(**k, metric="heat_alone_change_in_gain_pct", central=s.heat_alone_heat_deleted_change_pct),
            dict(**k, metric="LI65_warming_effect_months", central=s.LI65_warming_effect_months_period_mean),
            dict(**k, metric="LI65_change_with_years", central=s.LI65_change_with_years)]
for _, l in L[L.basis == "period_mean_rates"].iterrows():
    k = dict(ssp=l.ssp, geography=l.geography)
    cen += [dict(**k, metric=f"lifetime_risk_all_{l.period}_{l.branch}", central=l.lifetime_all),
            dict(**k, metric=f"lifetime_risk_heat_{l.period}_{l.branch}", central=l.lifetime_heat),
            dict(**k, metric=f"LE65_{l.period}_{l.branch}", central=l.LE65)]
pmap = {2020: "2020-24", 2055: "2055-59", 2095: "2095-99"}
for _, r in R.iterrows():
    k = dict(ssp=r.ssp, geography=r.geography)
    p, b = pmap[r.year_start], r.branch
    if r.age == "85+":
        cen += [dict(**k, metric=f"heat_share_85plus_{p}_{b}", central=r.heat_share_temp_risk_pct),
                dict(**k, metric=f"episodic_reach_85plus_{p}_{b}", central=r.episodic_reach_risk_pct),
                dict(**k, metric=f"sustained_reach_85plus_{p}_{b}", central=r.sustained_reach_risk_pct),
                dict(**k, metric=f"normal_extreme_share_85plus_{p}_{b}", central=r.normal_extreme_share_risk_pct),
                dict(**k, metric=f"moderate_heat_share_85plus_{p}_{b}", central=r.moderate_heat_share_risk_pct)]
    if r.age in ("85-89", "65-69"):
        for col in ["temp", "cold", "heat"]:
            cen.append(dict(**k, metric=f"risk_{col}_{r.age}_{p}_{b}", central=r[col]))
        if r.age == "85-89":
            cen += [dict(**k, metric=f"risk_ExtrHeat_85-89_{p}_{b}", central=r.ExtrHeat),
                    dict(**k, metric=f"risk_NormExtrHeat_85-89_{p}_{b}", central=r.NormExtrHeat)]
cen = pd.DataFrame(cen)
# derived central metrics
piv = cen.set_index(["ssp", "geography", "metric"]).central
extra = []
for (ssp, geo) in S[["ssp", "geography"]].itertuples(index=False):
    for b in BRANCHES:
        for col in ["temp", "cold", "heat"]:
            extra.append(dict(ssp=ssp, geography=geo, metric=f"risk_change_{col}_85-89_{b}_pct",
                              central=100 * (piv[(ssp, geo, f"risk_{col}_85-89_2095-99_{b}")] /
                                             piv[(ssp, geo, f"risk_{col}_85-89_2020-24_{b}")] - 1)))
        for p in pmap.values():
            extra.append(dict(ssp=ssp, geography=geo, metric=f"ratio_temp_85-89_to_65-69_{p}_{b}",
                              central=piv[(ssp, geo, f"risk_temp_85-89_{p}_{b}")] / piv[(ssp, geo, f"risk_temp_65-69_{p}_{b}")]))
    extra.append(dict(ssp=ssp, geography=geo, metric="risk_change_heat_65-69_with_cc_pct",
                      central=100 * (piv[(ssp, geo, "risk_heat_65-69_2095-99_with_cc")] /
                                     piv[(ssp, geo, "risk_heat_65-69_2020-24_with_cc")] - 1)))
cen = pd.concat([cen, pd.DataFrame(extra)])
summ = summ.merge(cen, on=["ssp", "geography", "metric"], how="left")

# Reconstruction bias: apply the same single-age reconstruction to the central ensemble ANs
# (pooled age-group sums of the pipeline's single-age ANs) and compare with the canonical
# central value. Band-level risks (85-89, 65-69) are the most affected, because pooled death
# weights spread the 85+ ANs over 85-89/90-94/95+ differently from the city-level weights.
EXACT = {"lifetime_risk_all_2095-99_with_cc", "gain_with_years", "gain_without_years",
         "warming_change_in_gain_pct", "heat_alone_change_in_gain_pct", "persistent_share_pct"}
rc = []
for ssp in SSPS:
    for geo, (level, gid) in GEOS.items():
        years, pop, death, w = demography(ssp, geo)
        m = pd.read_csv(BATCH / "geographies" / f"ssp{ssp}" / level / gid / "03_master_table.csv",
                        usecols=["branch", "year", "age", "range", "an"])
        m = m[m.range != "rest"]
        m = m.assign(ag=np.where(m.age <= 74, 0, np.where(m.age <= 84, 1, 2)))
        g = m.groupby(["branch", "year", "ag", "range"]).an.sum()
        arr = np.zeros((1, 2, len(years), 3, 5))
        for (b, y, a, r), v in g.items():
            arr[0, 0 if b == "with_cc" else 1, np.searchsorted(years, y), a, RANGES.index(r)] = v
        met = run_metrics(arr, years, pop, death, w)
        rc += [dict(ssp=ssp, geography=geo, metric=k, recon_central=float(v[0])) for k, v in met.items()]
summ = summ.merge(pd.DataFrame(rc), on=["ssp", "geography", "metric"], how="left")
summ["reconstruction_bias"] = np.where(summ.metric.isin(EXACT) |
                                       ((summ.metric == "LI65_warming_effect_months") & (summ.ssp == 3)),
                                       0.0, summ.central - summ.recon_central)
summ["low_adj"] = summ.low + summ.reconstruction_bias.fillna(0)
summ["high_adj"] = summ.high + summ.reconstruction_bias.fillna(0)
summ["run_median_adj"] = summ.run_median + summ.reconstruction_bias.fillna(0)
summ["no_spread_by_construction"] = (summ.high - summ.low).abs() < 1e-9
summ["central_source"] = np.where(summ.central.isna(), "none (use run median)", "canonical central pipeline, same definition")
summ["central_inside_interval"] = (summ.central >= summ.low_adj - 1e-9) & (summ.central <= summ.high_adj + 1e-9)
summ["scenario"] = summ.ssp.map({1: "SSP1-2.6 (0.9995 sensitivity)", 2: "SSP2-4.5 (Swiss check bypassed)", 3: "SSP3-7.0"})
summ.to_csv(OUT / "uncertainty_headline_summary.csv", index=False)
print(pd.DataFrame(checks).groupby(["ssp", "metric"]).max_abs_diff.max())
print("central outside interval:", (~summ.central_inside_interval & summ.central.notna()).sum())
