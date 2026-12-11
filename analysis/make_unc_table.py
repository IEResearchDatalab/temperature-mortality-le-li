import sys, pandas as pd, numpy as np
s = pd.read_csv(sys.argv[1]); out = sys.argv[2]
sel = [
 ("lifetime_risk_all_2020-24_with_cc", "Lifetime risk from 65y, 2020-24 (%)", 1, "3.1"),
 ("lifetime_risk_all_2055-59_with_cc", "Lifetime risk from 65y, 2055-59 (%)", 1, "3.1"),
 ("lifetime_risk_all_2095-99_with_cc", "Lifetime risk from 65y, 2095-99 (%)", 1, "3.1, Table 1, abstract"),
 ("lifetime_risk_heat_2095-99_with_cc", "Lifetime risk from 65y, heat only, 2095-99 (%)", 1, "Table S"),
 ("risk_temp_65-69_2020-24_with_cc", "Temperature risk 65-69, 2020-24 (per 100 000)", 0, "3.1"),
 ("risk_temp_85-89_2020-24_with_cc", "Temperature risk 85-89, 2020-24 (per 100 000)", 0, "3.1"),
 ("ratio_temp_85-89_to_65-69_2020-24_with_cc", "Ratio 85-89 / 65-69, 2020-24", 0, "3.1, 4.1"),
 ("ratio_temp_85-89_to_65-69_2095-99_with_cc", "Ratio 85-89 / 65-69, 2095-99", 0, "3.1, 4.1"),
 ("risk_change_temp_85-89_with_cc_pct", "Change in temperature risk 85-89, 2020-24 to 2095-99 (%)", 0, "Table 1"),
 ("risk_change_temp_85-89_without_cc_pct", "Same, without climate change (%)", 0, "Table 1"),
 ("risk_change_cold_85-89_with_cc_pct", "Change in cold risk 85-89 (%)", 0, "Table 1"),
 ("risk_change_cold_85-89_without_cc_pct", "Same, without climate change (%)", 0, "Table 1"),
 ("risk_change_heat_85-89_with_cc_pct", "Change in heat risk 85-89 (%)", 0, "Table 1, abstract"),
 ("risk_change_heat_85-89_without_cc_pct", "Same, without climate change (%)", 0, "Table 1"),
 ("risk_heat_85-89_2020-24_with_cc", "Heat risk 85-89, 2020-24 (per 100 000)", 0, "3.1"),
 ("risk_heat_85-89_2095-99_with_cc", "Heat risk 85-89, 2095-99 (per 100 000)", 0, "3.1"),
 ("risk_cold_85-89_2095-99_with_cc", "Cold risk 85-89, 2095-99 (per 100 000)", 0, "3.1"),
 ("heat_share_85plus_2020-24_with_cc", "Heat share of temperature risk, 85+, 2020-24 (%)", 0, "Table 1"),
 ("heat_share_85plus_2095-99_with_cc", "Heat share of temperature risk, 85+, 2095-99 (%)", 0, "Table 1"),
 ("episodic_reach_85plus_2020-24_with_cc", "Episodic reach, 85+, 2020-24 (%)", 0, "Table 1, 3.1, abstract"),
 ("episodic_reach_85plus_2055-59_with_cc", "Episodic reach, 85+, 2055-59 (%)", 0, "3.1"),
 ("episodic_reach_85plus_2095-99_with_cc", "Episodic reach, 85+, 2095-99 (%)", 0, "Table 1, 3.1, abstract"),
 ("sustained_reach_85plus_2095-99_with_cc", "Sustained reach, 85+, 2095-99 (%)", 0, "Table 1"),
 ("normal_extreme_share_85plus_2095-99_with_cc", "Normal extreme heat share, 85+, 2095-99 (%)", 0, "3.1, 4.1"),
 ("moderate_heat_share_85plus_2095-99_with_cc", "Moderate heat share, 85+, 2095-99 (%)", 0, "3.1"),
 ("gain_with_years", "Gain in LE65, 2020-24 to 2095-99 (years)", 1, "Table 2"),
 ("warming_change_in_gain_pct", "Change in the LE65 gain due to warming, all temperatures (%)", 1, "Table 2, 3.2, abstract"),
 ("warming_change_in_gain_months", "Same, in months", 1, "4.2"),
 ("heat_alone_change_in_gain_pct", "Change in the LE65 gain due to warming through heat alone (heat-deleted, %)", 1, "Table S (3.2)"),
 ("LI65_change_with_years", "Change in LI65+, 2020-24 to 2095-99 (years)", 1, "3.3"),
 ("LI65_warming_effect_months", "Effect of warming on the LI65+ change (months)", 1, "3.3"),
 ("persistent_share_pct", "Persistent share, 2095-99 (%; can exceed 100)", 0, "not in text"),
 ("net_climate_change_deaths_share_pct", "Net climate-change share of temperature deaths, 2095-99 (%; signed)", 0, "proposed replacement"),
]
rows = []
for m, lab, dec, where in sel:
    z = s[s.metric == m]
    for _, r in z.iterrows():
        f = lambda x: f"{x:.{dec}f}"
        sign = ""
        rows.append(dict(scenario=r.scenario, geography=r.geography, quantity=lab, where_used=where, metric=m,
                         central=r.central, low=r.low_adj, high=r.high_adj, run_median=r.run_median_adj,
                         gcm_low=r.gcm_low + (r.reconstruction_bias if pd.notna(r.reconstruction_bias) else 0),
                         gcm_high=r.gcm_high + (r.reconstruction_bias if pd.notna(r.reconstruction_bias) else 0),
                         erf_low=r.erf_low + (r.reconstruction_bias if pd.notna(r.reconstruction_bias) else 0),
                         erf_high=r.erf_high + (r.reconstruction_bias if pd.notna(r.reconstruction_bias) else 0),
                         share_of_runs_below_zero_pct=r.share_negative_pct,
                         reconstruction_bias=r.reconstruction_bias,
                         text=f"{f(r.central)} [{f(r.low_adj)}, {f(r.high_adj)}]" if not r.no_spread_by_construction else f"{f(r.central)} (no climate/ERF spread)"))
t = pd.DataFrame(rows)
order = {"Europe": 0, "Northern Europe": 1, "Western Europe": 2, "Eastern Europe": 3, "Southern Europe": 4}
t["o"] = t.geography.map(order)
t = t.sort_values(["scenario", "o"], ascending=[False, True], kind="stable").drop(columns="o")
t.to_csv(out, index=False)
print(t[t.geography == "Europe"][["scenario", "quantity", "text"]].to_string())
