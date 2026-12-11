#!/usr/bin/env python3
"""Compare every number in the 10 Dec manuscript with independently recomputed values.

Usage: python check_claims.py <audit_dir> <risk_csv> <tag> <out_csv>
  audit_dir: folder with audit_le_li_summary.csv and audit_decomposition_details.csv
  risk_csv:  audit_risk_by_age.csv built from a Figure 1 data folder
  tag:       label for the risk basis (e.g. fig1_as_published, fig1_corrected)
"""
import sys
import numpy as np
import pandas as pd

audit_dir, risk_csv, tag, out_csv = sys.argv[1:5]
S = pd.read_csv(f"{audit_dir}/audit_le_li_summary.csv").set_index(["ssp", "geography"])
D = pd.read_csv(f"{audit_dir}/audit_decomposition_details.csv")
R = pd.read_csv(risk_csv)
EU = "Europe"
REG = ["Northern Europe", "Western Europe", "Eastern Europe", "Southern Europe"]
BANDS = ["65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95+"]
rows = []


def r(geo, ssp, ys, br, age, col, src="P2.5_P97.5"):
    z = R[(R.source == src) & (R.geography == geo) & (R.ssp == ssp) & (R.year_start == ys)
          & (R.branch == br) & (R.age == age)]
    assert len(z) == 1, (geo, ssp, ys, br, age, col, src, len(z))
    return float(z[col].iloc[0])


def chg(geo, ssp, br, age, col, y0=2020, y1=2095):
    return 100 * (r(geo, ssp, y1, br, age, col) / r(geo, ssp, y0, br, age, col) - 1)


def add(loc, text, reported, computed, fmt="{:.0f}", tol=None, note="", source="", basis=None):
    """reported: string as printed; computed: float or list; fmt rounds computed for comparison."""
    if isinstance(computed, (list, tuple, np.ndarray)):
        comp_s = ", ".join(fmt.format(c) for c in computed)
    else:
        comp_s = fmt.format(computed)
    rep_norm = str(reported).replace("−", "-").replace("+", "").replace("%", "").strip()
    def _z(x):
        x = x.strip().replace("+", "")
        try:
            return x.lstrip("-") if float(x) == 0 else x
        except ValueError:
            return x
    comp_norm = ", ".join(_z(x) for x in comp_s.split(","))
    rep_norm = ", ".join(_z(x) for x in rep_norm.split(","))
    status = "MATCH" if rep_norm == comp_norm else "CHECK"
    rows.append(dict(location=loc, claim=text, reported=reported, recomputed=comp_s,
                     recomputed_raw=(computed if not isinstance(computed, (list, tuple, np.ndarray))
                                     else ";".join(f"{c:.4f}" for c in computed)),
                     status=status, basis=basis or tag, source=source, note=note))


def rng(vals, fmt="{:.0f}"):
    v = [float(fmt.format(x)) for x in vals]
    lo, hi = min(v), max(v)
    return lo, hi


def add_range(loc, text, reported, vals, fmt="{:.0f}", source="", note=""):
    lo, hi = rng(vals, fmt)
    comp = (fmt.format(lo) if lo == hi else f"{fmt.format(lo)}-{fmt.format(hi)}")
    status = "MATCH" if reported.replace("−", "-").replace("%", "").strip() == comp else "CHECK"
    rows.append(dict(location=loc, claim=text, reported=reported, recomputed=comp,
                     recomputed_raw=";".join(f"{x:.4f}" for x in vals), status=status, basis=tag,
                     source=source, note=note))


FIG = "figure01_absolute_risk_data_*.csv (risk = AN/total deaths x annual death probability)"
LT = "03_master_table.csv -> audit life tables (period-mean rates)"
LTA = "03_master_table.csv -> audit life tables (mean of annual LI65+)"
DEC = "04_within_branch_period_decomposition.csv (with_cc, ENSEMBLE)"

# ------------------------------------------------------------- Section 3.1
t = lambda ssp, ys, age, br="with_cc", g=EU: r(g, ssp, ys, br, age, "temp")
add("3.1 p2", "SSP3 2020-24 temp risk 65-69 per 100k", "71", t(3, 2020, "65-69"), source=FIG)
add("3.1 p2", "SSP3 2020-24 temp risk 85-89 per 100k", "1294", t(3, 2020, "85-89"), source=FIG)
add("3.1 p2", "SSP3 2020-24 ratio 85-89/65-69", "18", t(3, 2020, "85-89") / t(3, 2020, "65-69"), source=FIG)
add("3.1 p2", "SSP3 2095-99 ratio 85-89/65-69", "32", t(3, 2095, "85-89") / t(3, 2095, "65-69"), source=FIG)
add("3.1 p2", "SSP2 2020-24 ratio", "19", t(2, 2020, "85-89") / t(2, 2020, "65-69"), source=FIG)
add("3.1 p2", "SSP2 2095-99 ratio", "69", t(2, 2095, "85-89") / t(2, 2095, "65-69"), source=FIG)
h = lambda ssp, ys, age, br="with_cc", g=EU: r(g, ssp, ys, br, age, "heat")
c = lambda ssp, ys, age, br="with_cc", g=EU: r(g, ssp, ys, br, age, "cold")
add("3.1 p2", "SSP3 heat ratio 2020-24", "18", h(3, 2020, "85-89") / h(3, 2020, "65-69"), source=FIG)
add("3.1 p2", "SSP3 heat ratio 2095-99", "33", h(3, 2095, "85-89") / h(3, 2095, "65-69"), source=FIG)
add("3.1 p2", "SSP2 heat ratio 2020-24", "18", h(2, 2020, "85-89") / h(2, 2020, "65-69"), source=FIG)
add("3.1 p2", "SSP2 heat ratio 2095-99", "71", h(2, 2095, "85-89") / h(2, 2095, "65-69"), source=FIG)
# p3: temperature-related risk changes
for age, rep_w, rep_wo in [("65-69", "-52", "-63"), ("85-89", "-16", "-37"), ("90-94", "3", "-24"), ("95+", "26", "-8")]:
    add("3.1 p3", f"SSP3 temp risk change {age} with CC", rep_w, chg(EU, 3, "with_cc", age, "temp"), source=FIG)
    add("3.1 p3", f"SSP3 temp risk change {age} without CC", rep_wo, chg(EU, 3, "without_cc", age, "temp"), source=FIG)
for ssp in (1, 2):
    vals = [chg(EU, ssp, "with_cc", a, "temp") for a in BANDS]
    add("3.1 p3", f"SSP{ssp} temp risk fell at every age (max change %)", "<0", max(vals), fmt="{:.1f}", source=FIG,
        note="claim holds if value < 0")
# p4 cold
for age, rep_w, rep_wo in [("65-69", "-72", "-62"), ("85-89", "-54", "-36"), ("90-94", "-45", "-23"), ("95+", "-33", "-7")]:
    add("3.1 p4", f"SSP3 cold risk change {age} with CC", rep_w, chg(EU, 3, "with_cc", age, "cold"), source=FIG)
    add("3.1 p4", f"SSP3 cold risk change {age} without CC", rep_wo, chg(EU, 3, "without_cc", age, "cold"), source=FIG)
add_range("3.1 p4", "cold share of temp risk at 85+ in 2020-24 (all SSPs)", "83-87",
          [100 - r(EU, s, 2020, "with_cc", "85+", "heat_share_temp_risk_pct") for s in (1, 2, 3)], source=FIG)
add("3.1 p4", "SSP3 2095-99 cold share at 85+", "45", 100 - r(EU, 3, 2095, "with_cc", "85+", "heat_share_temp_risk_pct"), source=FIG)
add_range("3.1 p4", "moderate cold share of cold risk at 85+ (93-98%)", "93-98",
          [r(EU, s, y, "with_cc", "85+", "modcold_share_cold_risk_pct") for s in (1, 2, 3) for y in (2020, 2055, 2095)],
          source=FIG, note="range over SSPs and the three periods, 85+")
add_range("3.1 p4", "moderate cold share of cold risk, all age bands 65+", "93-98",
          [r(EU, s, y, "with_cc", a, "modcold_share_cold_risk_pct") for s in (1, 2, 3) for y in (2020, 2055, 2095) for a in BANDS],
          source=FIG, note="same claim if read over every age band")
# p5 heat
add("3.1 p5", "SSP3 heat change 65-69 with CC", "50", chg(EU, 3, "with_cc", "65-69", "heat"), source=FIG)
add("3.1 p5", "SSP3 heat change 85-89 with CC", "171", chg(EU, 3, "with_cc", "85-89", "heat"), source=FIG)
add("3.1 p5", "SSP3 heat 85-89 2020-24", "218", h(3, 2020, "85-89"), source=FIG)
add("3.1 p5", "SSP3 heat 85-89 2095-99", "590", h(3, 2095, "85-89"), source=FIG)
add("3.1 p5", "SSP3 heat change 65-69 without CC", "-68", chg(EU, 3, "without_cc", "65-69", "heat"), source=FIG)
add("3.1 p5", "SSP3 heat change 85-89 without CC", "-44", chg(EU, 3, "without_cc", "85-89", "heat"), source=FIG)
add("3.1 p5", "SSP3 2095-99 cold 85-89", "499", c(3, 2095, "85-89"), source=FIG)
add("3.1 p5", "SSP3 2095-99 heat > cold at every age (min heat-cold)", ">0",
    min(h(3, 2095, a) - c(3, 2095, a) for a in BANDS), fmt="{:.1f}", source=FIG, note="claim holds if > 0")
add("3.1 p5", "SSP1 heat fell at every age (max change)", "<0",
    max(chg(EU, 1, "with_cc", a, "heat") for a in BANDS), fmt="{:.1f}", source=FIG, note="claim holds if < 0")
add("3.1 p5", "SSP2 heat change 65-69", "-87", chg(EU, 2, "with_cc", "65-69", "heat"), source=FIG)
add("3.1 p5", "SSP2 heat change 85-89", "-48", chg(EU, 2, "with_cc", "85-89", "heat"), source=FIG)
add("3.1 p5", "SSP2 heat change 90-94", "-8", chg(EU, 2, "with_cc", "90-94", "heat"), source=FIG)
add("3.1 p5", "SSP2 heat change 95+ (should be >0)", ">0", chg(EU, 2, "with_cc", "95+", "heat"), fmt="{:.1f}", source=FIG)
for age, reps in [("90-94", ["215", "314", "197"]), ("85-89", ["159", "190", "83"]), ("95+", ["258", "470", "505"])]:
    for ys, rep in zip((2020, 2055, 2095), reps):
        add("3.1 p5", f"SSP2 heat {age} {ys}", rep, h(2, ys, age), source=FIG)
# p6 reach
ep = lambda s, y, br="with_cc", g=EU, a="85+": r(g, s, y, br, a, "episodic_reach_risk_pct")
su = lambda s, y, br="with_cc", g=EU, a="85+": r(g, s, y, br, a, "sustained_reach_risk_pct")
ne = lambda s, y, br="with_cc", g=EU, a="85+": r(g, s, y, br, a, "normal_extreme_share_risk_pct")
mo = lambda s, y, br="with_cc", g=EU, a="85+": r(g, s, y, br, a, "moderate_heat_share_risk_pct")
add_range("3.1 p6", "episodic reach 85+ 2020-24", "60-62", [ep(s, 2020) for s in (1, 2, 3)], source=FIG)
add_range("3.1 p6", "episodic reach 85+ 2055-59", "42-48", [ep(s, 2055) for s in (1, 2, 3)], source=FIG)
add("3.1 p6", "episodic reach 85+ 2095-99 SSP1/2/3", "39, 36, 30", [ep(s, 2095) for s in (1, 2, 3)], source=FIG)
add_range("3.1 p6", "episodic reach without CC throughout", "62-64",
          [ep(s, y, "without_cc") for s in (1, 2, 3) for y in (2020, 2055, 2095)], source=FIG)
add("3.1 p6", "SSP3 within-episodic risk 85-89 2020-24", "132", r(EU, 3, 2020, "with_cc", "85-89", "ExtrHeat"), source=FIG)
add("3.1 p6", "SSP3 within-episodic risk 85-89 2095-99", "178", r(EU, 3, 2095, "with_cc", "85-89", "ExtrHeat"), source=FIG)
add("3.1 p6", "SSP3 beyond-episodic risk 85-89 2020-24", "86", r(EU, 3, 2020, "with_cc", "85-89", "beyond_episodic_risk"), source=FIG)
add("3.1 p6", "SSP3 beyond-episodic risk 85-89 2095-99", "413", r(EU, 3, 2095, "with_cc", "85-89", "beyond_episodic_risk"), source=FIG)
ext_rise = [a for a in BANDS if r(EU, 3, 2095, "with_cc", a, "ExtrHeat") > r(EU, 3, 2020, "with_cc", a, "ExtrHeat")]
add("3.1 p6", "SSP3 within-episodic level rose from 80y (first band rising)", "80-84", 0, fmt=ext_rise[0] if ext_rise else "none",
    source=FIG, note="bands where it rose: " + ",".join(ext_rise))
add_range("3.1 p6", "normal extreme share 85+ 2020-24", "8-17", [ne(s, 2020) for s in (1, 2, 3)], source=FIG)
add("3.1 p6", "normal extreme share 85+ 2095-99", "44, 52, 65", [ne(s, 2095) for s in (1, 2, 3)], source=FIG)
add_range("3.1 p6", "sustained reach 85+ 2020-24", "70-77", [su(s, 2020) for s in (1, 2, 3)], source=FIG)
add("3.1 p6", "sustained reach 85+ 2095-99", "83, 88, 95", [su(s, 2095) for s in (1, 2, 3)], source=FIG)
add_range("3.1 p6", "moderate heat share 85+ 2020-24", "23-30", [mo(s, 2020) for s in (1, 2, 3)], source=FIG)
add("3.1 p6", "moderate heat share 85+ 2095-99", "17, 12, 5", [mo(s, 2095) for s in (1, 2, 3)], source=FIG)
grp = ["65-74", "75-84", "85+"]
de = max(max(ep(s, y, "with_cc", EU, a) for a in grp) - min(ep(s, y, "with_cc", EU, a) for a in grp)
         for s in (1, 2, 3) for y in (2020, 2055, 2095))
ds = max(max(su(s, y, "with_cc", EU, a) for a in grp) - min(su(s, y, "with_cc", EU, a) for a in grp)
         for s in (1, 2, 3) for y in (2020, 2055, 2095))
add("3.1 p6", "max difference in episodic reach between age groups (pp)", "5", de, source=FIG,
    note="ERF age groups 65-74/75-84/85+, Europe, with CC, three periods")
add("3.1 p6", "max difference in sustained reach between age groups (pp)", "10", ds, source=FIG)
# p7 regions
for ssp in (1, 2):
    mx = max(chg(g, ssp, "with_cc", a, col) for g in REG for a in BANDS for col in ("temp", "cold"))
    add("3.1 p7", f"SSP{ssp}: temp and cold risk fell at every age in every region (max change)", "<0", mx, fmt="{:.1f}", source=FIG)
add("3.1 p7", "SSP3: cold fell at every age in every region (max change)", "<0",
    max(chg(g, 3, "with_cc", a, "cold") for g in REG for a in BANDS), fmt="{:.1f}", source=FIG)
for g in REG:
    rising = [a for a in BANDS if chg(g, 3, "with_cc", a, "temp") > 0]
    add("3.1 p7", f"SSP3 {g}: bands where temperature-related risk rose", "see text", 0, fmt=";".join(rising) or "none", source=FIG,
        note="text: Southern from 90y; Western and Eastern at 95y+; Northern none")
add("3.1 p7", "SSP3 Southern 85-89 temp change with CC", "4", chg("Southern Europe", 3, "with_cc", "85-89", "temp"), source=FIG)
add("3.1 p7", "SSP3 Southern 85-89 temp change without CC", "-39", chg("Southern Europe", 3, "without_cc", "85-89", "temp"), source=FIG)
add("3.1 p7", "SSP3 Northern 85-89 temp change with CC", "-36", chg("Northern Europe", 3, "with_cc", "85-89", "temp"), source=FIG)
add("3.1 p7", "SSP3 Northern 85-89 temp change without CC", "-36", chg("Northern Europe", 3, "without_cc", "85-89", "temp"), source=FIG)
add("3.1 p7", "SSP3 heat rose at every age in every region (min change)", ">0",
    min(chg(g, 3, "with_cc", a, "heat") for g in REG for a in BANDS), fmt="{:.1f}", source=FIG)
for g in REG:
    exceed = [a for a in BANDS if h(3, 2095, a, g=g) > c(3, 2095, a, g=g)]
    add("3.1 p7", f"SSP3 2095-99 {g}: bands where heat > cold", "see text", 0, fmt=";".join(exceed) or "none", source=FIG,
        note="text: every age in Southern and Western; no age in Eastern and Northern")
ok = all(ep(s, 2095, g=g) < ep(s, 2020, g=g) and su(s, 2095, g=g) > su(s, 2020, g=g) for g in REG for s in (1, 2, 3))
add("3.1 p7", "85+: episodic fell and sustained rose in every region and scenario", "True", 0, fmt=str(ok), source=FIG)
add_range("3.1 p7", "SSP3 sustained reach 85+ 2095-99, regions", "92-98", [su(3, 2095, g=g) for g in REG], source=FIG)
add("3.1 p7", "SSP3 Southern episodic 85+ 2020-24", "54", ep(3, 2020, g="Southern Europe"), source=FIG)
add("3.1 p7", "SSP3 Southern episodic 85+ 2095-99", "23", ep(3, 2095, g="Southern Europe"), source=FIG)
add("3.1 p7", "SSP3 Southern beyond-episodic 85-89 2020-24", "185", r("Southern Europe", 3, 2020, "with_cc", "85-89", "beyond_episodic_risk"), source=FIG)
add("3.1 p7", "SSP3 Southern beyond-episodic 85-89 2095-99", "764", r("Southern Europe", 3, 2095, "with_cc", "85-89", "beyond_episodic_risk"), source=FIG)
add("3.1 p7", "SSP3 Southern within-episodic 85-89 2020-24", "219", r("Southern Europe", 3, 2020, "with_cc", "85-89", "ExtrHeat"), source=FIG)
add("3.1 p7", "SSP3 Southern within-episodic 85-89 2095-99", "227", r("Southern Europe", 3, 2095, "with_cc", "85-89", "ExtrHeat"), source=FIG)
# lifetime risk
add_range("3.1 p3", "lifetime risk from 65, 2020-24 (Europe, SSP1-3)", "7.9-8.1",
          [S.loc[(s, EU), "lifetime_all_2020_24"] for s in (1, 2, 3)], fmt="{:.1f}", source=LT)
add_range("3.1 p3", "lifetime risk from 65, 2055-59", "8.4-8.7",
          [S.loc[(s, EU), "lifetime_all_2055_59"] for s in (1, 2, 3)], fmt="{:.1f}", source=LT)
add("3.1 p3", "lifetime risk SSP3 2095-99", "11.0", S.loc[(3, EU), "lifetime_all_2095_99"], fmt="{:.1f}", source=LT)

# ------------------------------------------------------------- Table 1
T1 = {  # Simon's draft table (261210)
    1: {"Europe": ("8.8", "-97", "-97", "-97", "-97", "-97", "-97", "17", "22", "60", "39", "77", "83"),
        "Northern Europe": ("10.5", "-99", "-99", "-99", "-99", "-97", "-97", "5", "7", "78", "54", "87", "92"),
        "Western Europe": ("6.4", "-100", "-100", "-100", "-100", "-100", "-100", "14", "20", "77", "56", "88", "90"),
        "Eastern Europe": ("10.7", "-88", "-88", "-89", "-88", "-83", "-88", "12", "17", "60", "45", "70", "77"),
        "Southern Europe": ("9.1", "-99", "-99", "-99", "-99", "-99", "-99", "31", "40", "52", "29", "74", "81")},
    2: {"Europe": ("9.0", "-76", "-78", "-81", "-78", "-48", "-81", "13", "31", "62", "36", "70", "88"),
        "Northern Europe": ("10.2", "-79", "-78", "-80", "-78", "-34", "-79", "3", "11", "79", "49", "84", "94"),
        "Western Europe": ("6.8", "-82", "-84", "-86", "-84", "-54", "-85", "12", "32", "79", "45", "85", "93"),
        "Eastern Europe": ("10.8", "-62", "-64", "-68", "-64", "-8", "-64", "11", "26", "61", "34", "68", "84"),
        "Southern Europe": ("9.9", "-78", "-82", "-86", "-82", "-52", "-83", "22", "49", "54", "28", "63", "85")},
    3: {"Europe": ("11.0", "-16", "-37", "-54", "-36", "171", "-44", "17", "55", "61", "30", "77", "95"),
        "Northern Europe": ("10.4", "-36", "-36", "-52", "-36", "322", "-42", "4", "28", "79", "42", "87", "98"),
        "Western Europe": ("8.4", "-17", "-41", "-58", "-40", "244", "-43", "13", "56", "77", "37", "87", "97"),
        "Eastern Europe": ("12.3", "-15", "-32", "-48", "-32", "254", "-33", "11", "46", "61", "33", "69", "92"),
        "Southern Europe": ("13.6", "4", "-39", "-60", "-39", "145", "-41", "31", "74", "54", "23", "75", "94")}}
for ssp, geos in T1.items():
    for g, v in geos.items():
        loc = f"Table 1 SSP{ssp} {g.split()[0]}"
        add(loc, "lifetime risk 2095-99", v[0], S.loc[(ssp, g), "lifetime_all_2095_99"], fmt="{:.1f}", source=LT)
        for k, (col, br) in enumerate([("temp", "with_cc"), ("temp", "without_cc"), ("cold", "with_cc"),
                                       ("cold", "without_cc"), ("heat", "with_cc"), ("heat", "without_cc")]):
            add(loc, f"{col} change 85-89 {br}", v[1 + k], chg(g, ssp, br, "85-89", col), source=FIG)
        add(loc, "heat share 85+ 2020-24", v[7], r(g, ssp, 2020, "with_cc", "85+", "heat_share_temp_risk_pct"), source=FIG)
        add(loc, "heat share 85+ 2095-99", v[8], r(g, ssp, 2095, "with_cc", "85+", "heat_share_temp_risk_pct"), source=FIG)
        add(loc, "episodic 85+ 2020-24", v[9], ep(ssp, 2020, g=g), source=FIG)
        add(loc, "episodic 85+ 2095-99", v[10], ep(ssp, 2095, g=g), source=FIG)
        add(loc, "sustained 85+ 2020-24", v[11], su(ssp, 2020, g=g), source=FIG)
        add(loc, "sustained 85+ 2095-99", v[12], su(ssp, 2095, g=g), source=FIG)

# ------------------------------------------------------------- Section 3.2 and Table 2
add("3.2 p1", "LE65 gain SSP1/2/3 Europe (years)", "19.0, 10.9, 4.6",
    [S.loc[(s, EU), "gain_with_years"] for s in (1, 2, 3)], fmt="{:.1f}", source=LT)
add("3.2 p1", "rest of the gain >90% in every scenario (min share of other causes, %)", ">90",
    min(100 - S.loc[(s, g), "temp_pct_gain"] for s in (1, 2, 3) for g in [EU] + REG), fmt="{:.1f}", source=DEC)
add("3.2 p2", "cold % of gain SSP1/2/3", "6, 7, 8", [S.loc[(s, EU), "cold_pct_gain"] for s in (1, 2, 3)], source=DEC)
add("3.2 p2", "cold months SSP3", "4.6", S.loc[(3, EU), "cold_months"], fmt="{:.1f}", source=DEC)
add("3.2 p2", "cold months SSP2", "8.7", S.loc[(2, EU), "cold_months"], fmt="{:.1f}", source=DEC)
add_range("3.2 p2", "moderate cold share of what cold added", "90-94",
          [S.loc[(s, EU), "modcold_share_of_cold_pct"] for s in (1, 2, 3)], source=DEC)
dd = D.set_index(["ssp", "geography", "kind", "interval", "age", "group"])
cold_dec_pos = all(D[(D.kind == "le_decade") & (D.group == "cold") & (D.geography == EU)].months > 0)
add("3.2 p2", "cold added in every scenario and every decade (Europe)", "True", 0, fmt=str(cold_dec_pos), source=DEC)
add("3.2 p3", "heat % of gain SSP1/2", "2, 1", [S.loc[(s, EU), "heat_pct_gain"] for s in (1, 2)], source=DEC)
add("3.2 p3", "SSP2 heat months", "1.2", S.loc[(2, EU), "heat_months"], fmt="{:.1f}", source=DEC)
s2 = D[(D.kind == "le_decade") & (D.group == "heat") & (D.geography == EU) & (D.ssp == 2)].set_index("interval").months
add("3.2 p3", "SSP2 heat months from the 2070s onwards / total", "almost all",
    s2[[i for i in s2.index if int(i[:4]) >= 2070]].sum() / s2.sum() * 100, fmt="{:.0f}", source=DEC,
    note="% of SSP2 heat months that fall in steps ending 2070s-2090s")
for g in [EU] + REG:
    s3 = D[(D.kind == "le_decade") & (D.group == "heat") & (D.geography == g) & (D.ssp == 3)].set_index("interval").months
    neg = all(s3[[i for i in s3.index if int(i[:4]) >= 2030]] < 0)
    add("3.2 p3", f"SSP3 heat took from the gain in every decade from 2030s ({g})", "True", 0, fmt=str(neg), source=DEC,
        note=" ".join(f"{i}:{v:.2f}" for i, v in s3.items()))
add("3.2 p3", "SSP3 heat months", "-2.4", S.loc[(3, EU), "heat_months"], fmt="{:.1f}", source=DEC)
add("3.2 p3", "SSP3 heat % of gain", "-4", S.loc[(3, EU), "heat_pct_gain"], source=DEC)
pd3 = lambda iv, grp, age="65+", g=EU, s=3, k="le_interval": dd.loc[(s, g, k, iv, age, grp), "months_per_decade"]
add("3.2 p3", "SSP3 heat per decade before 2055-59", "-0.2", pd3("2020-55", "heat"), fmt="{:.1f}", source=DEC)
add("3.2 p3", "SSP3 heat per decade after 2055-59", "-0.4", pd3("2055-95", "heat"), fmt="{:.1f}", source=DEC)
add("3.2 p4", "SSP3 normal extreme heat months", "-2.4", S.loc[(3, EU), "NormExtrHeat_months"], fmt="{:.1f}", source=DEC)
add("3.2 p4", "SSP3 extreme heat months", "-0.2", S.loc[(3, EU), "ExtrHeat_months"], fmt="{:.1f}", source=DEC)
add("3.2 p4", "SSP3 moderate heat months", "0.2", S.loc[(3, EU), "ModHeat_months"], fmt="{:.1f}", source=DEC)
pa = lambda iv, grp, age, g=EU: dd.loc[(3, g, "le_interval_age", iv, age, grp), "months_per_decade"]
add("3.2 p4", "SSP3 heat 85+ per decade before/after", "-0.15, -0.31", [pa("2020-55", "heat", "85+"), pa("2055-95", "heat", "85+")], fmt="{:.2f}", source=DEC)
add("3.2 p4", "SSP3 heat <85 per decade before/after", "-0.09, -0.08", [pa("2020-55", "heat", "65-84"), pa("2055-95", "heat", "65-84")], fmt="{:.2f}", source=DEC)
sh = lambda iv, g=EU: 100 * pa(iv, "heat", "85+", g) / (pa(iv, "heat", "85+", g) + pa(iv, "heat", "65-84", g))
add("3.2 p4", "85+ share of what heat took before/after (%)", "60, 80", [sh("2020-55"), sh("2055-95")], source=DEC)
w85 = dd.loc[(3, EU, "le_whole_age", "2020-95", "85+", "heat"), "months"]
wlt = dd.loc[(3, EU, "le_whole_age", "2020-95", "65-84", "heat"), "months"]
add("3.2 p4", "85+ share over whole period (about three-quarters)", "75", 100 * w85 / (w85 + wlt), source=DEC)
add("3.2 p4", "Eastern heat <85 per decade before/after", "-0.16, -0.25",
    [pa("2020-55", "heat", "65-84", "Eastern Europe"), pa("2055-95", "heat", "65-84", "Eastern Europe")], fmt="{:.2f}", source=DEC)
e85 = dd.loc[(3, "Eastern Europe", "le_whole_age", "2020-95", "85+", "heat"), "months"]
elt = dd.loc[(3, "Eastern Europe", "le_whole_age", "2020-95", "65-84", "heat"), "months"]
add("3.2 p4", "Eastern 85+ share of what heat took (about half)", "50", 100 * e85 / (e85 + elt), source=DEC)
add("3.2 p5", "temp % of gain SSP1/2/3", "8, 8, 4", [S.loc[(s, EU), "temp_pct_gain"] for s in (1, 2, 3)], source=DEC)
add("3.2 p5", "SSP3 cold+heat months", "2.2", S.loc[(3, EU), "temp_months"], fmt="{:.1f}", source=DEC)
add("3.2 p5", "SSP3 cold-heat difference per decade before/after", "0.4, 0.2",
    [pd3("2020-55", "cold") + pd3("2020-55", "heat"), pd3("2055-95", "cold") + pd3("2055-95", "heat")], fmt="{:.1f}", source=DEC)
add("3.2 p5", "SSP3 temp months Southern, Western, Eastern, Northern", "0.4, 1.4, 2.7, 5.0",
    [S.loc[(3, g), "temp_months"] for g in ["Southern Europe", "Western Europe", "Eastern Europe", "Northern Europe"]], fmt="{:.1f}", source=DEC)
for g in ["Southern Europe", "Western Europe"]:
    z = D[(D.kind == "le_decade") & (D.geography == g) & (D.ssp == 3)].pivot(index="interval", columns="group", values="months")
    add("3.2 p5", f"SSP3 {g}: cold+heat by decade", "S: heat>cold in 2070s, 2090s; W: ~equal in 2090s", 0,
        fmt=" ".join(f"{i}:{v:+.2f}" for i, v in (z.cold + z.heat).items()), source=DEC)
for g in [EU, "Southern Europe"]:
    for iv in ["2020-55", "2055-95"]:
        z = D[(D.kind == "le_band") & (D.geography == g) & (D.ssp == 3) & (D.interval == iv)].pivot(index="age", columns="group", values="months")
        z.index = z.index.astype(int)
        first = [a for a in sorted(z.index) if (z.loc[a, "heat"] + z.loc[a, "cold"]) < 0]
        add("3.2 p5", f"SSP3 {g} {iv}: first band where heat took more than cold added", "E: 95/90; S: 90/85",
            0, fmt=";".join(str(a) for a in first) or "none", source=DEC)
add("3.2 p5", "85+ heat vs cold whole period (months)", "-1.8, 1.8",
    [w85, dd.loc[(3, EU, "le_whole_age", "2020-95", "85+", "cold"), "months"]], fmt="{:.1f}", source=DEC)
add("3.2 p6", "warming change in gain SSP1/2/3", "-0.1, -0.4, -4.3",
    [S.loc[(s, EU), "warming_change_in_gain_pct"] for s in (1, 2, 3)], fmt="{:.1f}", source=LT)
add("3.2 p6", "SSP3 Southern", "-8.9", S.loc[(3, "Southern Europe"), "warming_change_in_gain_pct"], fmt="{:.1f}", source=LT)
add("3.2 p6", "SSP3 Northern", "0.1", S.loc[(3, "Northern Europe"), "warming_change_in_gain_pct"], fmt="{:.1f}", source=LT)
T2 = {1: [("Europe", "19.0", "6", "2", "8", "-0.1"), ("Northern Europe", "18.6", "10", "1", "10", "0.1"),
          ("Western Europe", "19.9", "5", "1", "6", "0.0"), ("Eastern Europe", "16.5", "9", "1", "10", "0.0"),
          ("Southern Europe", "19.2", "5", "3", "9", "-0.3")],
      2: [("Europe", "10.9", "7", "1", "8", "-0.4"), ("Northern Europe", "10.3", "10", "0", "10", "0.3"),
          ("Western Europe", "11.4", "5", "1", "5", "-0.3"), ("Eastern Europe", "9.5", "9", "1", "10", "-0.4"),
          ("Southern Europe", "11.0", "6", "2", "7", "-1.2")],
      3: [("Europe", "4.6", "8", "-4", "4", "-4.3"), ("Northern Europe", "4.5", "12", "-3", "9", "0.1"),
          ("Western Europe", "5.2", "6", "-3", "2", "-3.4"), ("Eastern Europe", "4.0", "12", "-6", "6", "-4.8"),
          ("Southern Europe", "4.3", "8", "-7", "1", "-8.9")]}
for ssp, rowsT in T2.items():
    for g, gain, cp, hp, tp, wr in rowsT:
        loc = f"Table 2 SSP{ssp} {g.split()[0]}"
        add(loc, "gain (years)", gain, S.loc[(ssp, g), "gain_with_years"], fmt="{:.1f}", source=LT)
        add(loc, "cold %", cp, S.loc[(ssp, g), "cold_pct_gain"], source=DEC)
        add(loc, "heat %", hp, S.loc[(ssp, g), "heat_pct_gain"], source=DEC)
        add(loc, "cold and heat %", tp, S.loc[(ssp, g), "temp_pct_gain"], source=DEC)
        add(loc, "change due to warming %", wr, S.loc[(ssp, g), "warming_change_in_gain_pct"], fmt="{:.1f}", source=LT)

# ------------------------------------------------------------- Section 3.3
add("3.3 p1", "LI65+ 2020-24 SSP1/2/3", "8.3, 8.4, 8.5", [S.loc[(s, EU), "LI65_2020_24_with"] for s in (1, 2, 3)], fmt="{:.1f}", source=LTA)
add("3.3 p1", "LI65+ fall by 2095-99 (years)", "-1.7, -2.6, -0.8", [S.loc[(s, EU), "LI65_change_with_years"] for s in (1, 2, 3)], fmt="{:.1f}", source=LTA)
for s in (1, 2, 3):
    for iv in ["2020-55", "2055-95"]:
        cr = D[(D.kind == "li_crossover") & (D.ssp == s) & (D.geography == EU) & (D.interval == iv)].age.iloc[0]
        add("3.3 p2", f"crossover age SSP{s} {iv}", "80-85 then 85-90", 0, fmt=str(cr), source=DEC)
add("3.3 p3", "cold+heat share of LI65+ fall", "5.6, 6.8, 9.0", [S.loc[(s, EU), "LI_temp_share_of_fall_pct"] for s in (1, 2, 3)], fmt="{:.1f}", source=DEC)
add("3.3 p3", "cold+heat months", "-1.1, -2.1, -0.9", [S.loc[(s, EU), "LI_temp_months"] for s in (1, 2, 3)], fmt="{:.1f}", source=DEC)
add("3.3 p3", "cold share of contribution SSP1/2", "91, 69", [S.loc[(s, EU), "LI_cold_share_of_temp_pct"] for s in (1, 2)], source=DEC)
add("3.3 p3", "cold months SSP1/2", "-1.0, -1.4", [S.loc[(s, EU), "LI_cold_months"] for s in (1, 2)], fmt="{:.1f}", source=DEC)
add("3.3 p3", "SSP3 cold share / months", "12, -0.1", [S.loc[(3, EU), "LI_cold_share_of_temp_pct"], S.loc[(3, EU), "LI_cold_months"]], fmt="{:.1f}", source=DEC,
    note="text: 12% (0.1 months)")
ba = D[(D.kind == "li_below_above_crossover") & (D.ssp == 3) & (D.geography == EU)]
cb = ba[ba.group == "cold"].groupby("age").months.sum()
hb = ba[ba.group == "heat"].groupby("age").months.sum()
add("3.3 p3", "SSP3 cold below / above crossover (months)", "-1.2, 1.1", [cb["below"], cb["above"]], fmt="{:.1f}", source=DEC)
add("3.3 p4", "SSP3 heat share / months", "88, -0.8", [S.loc[(3, EU), "LI_heat_share_of_temp_pct"], S.loc[(3, EU), "LI_heat_months"]], fmt="{:.1f}", source=DEC)
add("3.3 p4", "SSP3 heat above/below crossover ratio (about five times)", "5", -hb["above"] / hb["below"], fmt="{:.1f}", source=DEC,
    note=f"below {hb['below']:.2f}, above {hb['above']:.2f} months")
add("3.3 p4", "normal extreme share of heat contribution", "72", S.loc[(3, EU), "LI_NormExtr_share_of_heat_pct"], source=DEC)
add("3.3 p4", "SSP2 heat months", "-0.7", S.loc[(2, EU), "LI_heat_months"], fmt="{:.1f}", source=DEC)
add_range("3.3 p5", "regional LI65+ 2020-24", "8.1-8.6", [S.loc[(s, g), "LI65_2020_24_with"] for s in (1, 2, 3) for g in REG], fmt="{:.1f}", source=LTA)
add("3.3 p5", "Eastern SSP3 fall (least)", "-0.1", S.loc[(3, "Eastern Europe"), "LI65_change_with_years"], fmt="{:.1f}", source=LTA)
falls = [S.loc[(s, g), "LI65_change_with_years"] for s in (1, 2, 3) for g in REG]
add("3.3 p5", "LI65+ fell in every region and scenario (max change)", "<0", max(falls), fmt="{:.2f}", source=LTA)
vals = [S.loc[(s, g), "LI_temp_months"] for s in (1, 2, 3) for g in REG if not (s == 1 and g == "Western Europe")]
add_range("3.3 p5", "cold+heat lowered LI65+ by (months, regions, excl. Western SSP1)", "-2.5--0.2", vals, fmt="{:.1f}", source=DEC)
add("3.3 p5", "Western SSP1 cold+heat (exception, should be >0)", ">0", S.loc[(1, "Western Europe"), "LI_temp_months"], fmt="{:.2f}", source=DEC)
add("3.3 p5", "SSP3 heat LI months Southern / Northern", "-1.3, -0.4",
    [S.loc[(3, "Southern Europe"), "LI_heat_months"], S.loc[(3, "Northern Europe"), "LI_heat_months"]], fmt="{:.1f}", source=DEC)
add("3.3 p6", "warming effect on LI65+ Europe (months)", "-0.2, -0.1, -0.2",
    [S.loc[(s, EU), "LI65_warming_effect_months"] for s in (1, 2, 3)], fmt="{:.1f}", source=LTA)
reg_w = {(s, g): S.loc[(s, g), "LI65_warming_effect_months"] for s in (1, 2, 3) for g in REG}
others = [abs(v) for k, v in reg_w.items() if k not in [(1, "Southern Europe"), (1, "Northern Europe")]]
add("3.3 p6", "regional warming effect max |months| excluding SSP1 S/N", "0.3", max(others), fmt="{:.1f}", source=LTA)
add("3.3 p6", "SSP1 Southern / Northern warming effect", "-1.1, 0.3",
    [reg_w[(1, "Southern Europe")], reg_w[(1, "Northern Europe")]], fmt="{:.1f}", source=LTA)

# ------------------------------------------------------------- Abstract / Discussion
add_range("Abstract", "beyond episodic reach 85+ 2095-99", "61-70", [100 - ep(s, 2095) for s in (1, 2, 3)], source=FIG)
add_range("Abstract", "beyond episodic reach 85+ 2020-24", "38-40", [100 - ep(s, 2020) for s in (1, 2, 3)], source=FIG)
add("Abstract", "SSP3 heat 85-89 ratio 2095/2020 (almost tripled)", "2.7", r(EU, 3, 2095, "with_cc", "85-89", "heat") / r(EU, 3, 2020, "with_cc", "85-89", "heat"), fmt="{:.1f}", source=FIG)
add("Abstract", "years of progress lost Europe / Southern (of 75)", "3, 7",
    [-S.loc[(3, EU), "warming_change_in_gain_pct"] * 0.75, -S.loc[(3, "Southern Europe"), "warming_change_in_gain_pct"] * 0.75], source=LT)
add("4.1 p2", "episodic reach 2095-99, Southern/Eastern/Western/Northern", "23, 33, 37, 42",
    [ep(3, 2095, g=g) for g in ["Southern Europe", "Eastern Europe", "Western Europe", "Northern Europe"]], source=FIG)
lv = all(r(EU, s, 2095, "with_cc", a, "ExtrHeat") < r(EU, s, 2020, "with_cc", a, "ExtrHeat") for s in (1, 2) for a in BANDS[:-1])
add("4.1 p2", "SSP1/2 within-episodic level fell at every age below 95", "True", 0, fmt=str(lv), source=FIG)
add("4.1 p3", "HHAP 15-25% x episodic reach 2020-24", "9-16",
    [0.15 * min(ep(s, 2020) for s in (1, 2, 3)), 0.25 * max(ep(s, 2020) for s in (1, 2, 3))], source=FIG)
add("4.1 p3", "HHAP 15-25% x episodic reach 2095-99", "5-10",
    [0.15 * min(ep(s, 2095) for s in (1, 2, 3)), 0.25 * max(ep(s, 2095) for s in (1, 2, 3))], source=FIG)
add("4.1 p4", "SSP3 normal extreme 85-89 risk 2020-24 / 2095-99", "34, 380",
    [r(EU, 3, 2020, "with_cc", "85-89", "NormExtrHeat"), r(EU, 3, 2095, "with_cc", "85-89", "NormExtrHeat")], source=FIG)
add("4.1 p5", "heat change 85-89 without CC SSP2 / SSP3", "-81, -44",
    [chg(EU, 2, "without_cc", "85-89", "heat"), chg(EU, 3, "without_cc", "85-89", "heat")], source=FIG)
add("4.1 p6", "cold share 85+ 2095-99 SSP1/2/3", "78, 69, 45",
    [100 - r(EU, s, 2095, "with_cc", "85+", "heat_share_temp_risk_pct") for s in (1, 2, 3)], source=FIG)
add_range("4.1 p7", "temp risk ratio 85-89/65-69 in 2020-24", "18-19",
          [t(s, 2020, "85-89") / t(s, 2020, "65-69") for s in (1, 2, 3)], source=FIG)
add("4.1 p7", "ratio without CC 2095-99 SSP3 / SSP2", "31, 68",
    [t(3, 2095, "85-89", "without_cc") / t(3, 2095, "65-69", "without_cc"),
     t(2, 2095, "85-89", "without_cc") / t(2, 2095, "65-69", "without_cc")], source=FIG)
add("4.2 p1", "SSP2 85+ heat rose until mid-century (bands 85-89/90-94/95+ 2020->2055 change)", ">0",
    min(chg(EU, 2, "with_cc", a, "heat", 2020, 2055) for a in ["85-89", "90-94", "95+"]), fmt="{:.1f}", source=FIG)
add("4.2 p3", "net reduction SSP3 (months)", "2.5", S.loc[(3, EU), "warming_loss_months"], fmt="{:.1f}", source=LT)
add("4.2 p3", "SSP1/2 reduction <0.5%", "<0.5", max(-S.loc[(s, EU), "warming_change_in_gain_pct"] for s in (1, 2)), fmt="{:.2f}", source=LT)
add("4.2 p3", "Northern Europe SSP3: warming did not reduce the gain", ">=0", S.loc[(3, "Northern Europe"), "warming_change_in_gain_pct"], fmt="{:.2f}", source=LT)

out = pd.DataFrame(rows)
out.to_csv(out_csv, index=False)
print(out.status.value_counts())
print(out[out.status != "MATCH"][["location", "claim", "reported", "recomputed"]].to_string())
