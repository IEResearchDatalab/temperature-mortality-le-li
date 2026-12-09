#!/usr/bin/env Rscript

################################################################################
# Lifetime risk from 65y of a temperature-attributable death, by period.
# Requires: <BATCH_ROOT>/geographies/ssp<SSP>/<level>/<id>/03_master_table.csv
# (Parts 00-04 and pooling done). Sources analysis/decade_decomposition.R.
# Produces: <OUT_DIR>/lifetime_risk_periods.csv and lifetime_risk_periods_checks.csv
# How to run: BATCH_ROOT=results/europe/heatsplit_20261013 \
#   OUT_DIR=results/lifetime_risk_periods_20261209 \
#   TABLE1_FULL=results/paper_outputs_final_20261124_driver/table1/table1_full.csv \
#   Rscript analysis/lifetime_risk_periods.R
# Notes: same competing-risk calculation as lifetime_risk() in paper_table1.R
#   (period life table from mean annual cause-specific mx over the five years,
#   ENSEMBLE ANs), applied to 2020-24, 2055-59 and 2095-99, with and without
#   climate change. The 2095-99 with-CC value must equal Table 1.
################################################################################

suppressPackageStartupMessages(library(data.table))
source("analysis/decade_decomposition.R")

batch_root <- Sys.getenv("BATCH_ROOT", "results/europe/heatsplit_20261013")
out_dir <- Sys.getenv("OUT_DIR", "results/lifetime_risk_periods_20261209")
table1_full <- Sys.getenv("TABLE1_FULL", "")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

temp_causes <- decade_cause_levels[1:5]
heat_causes <- c("ModHeat", "NormExtrHeat", "ExtrHeat")
cold_causes <- c("ExtrCold", "ModCold")
periods <- list(`2020-24` = 2020:2024, `2055-59` = 2055:2059, `2095-99` = 2095:2099)

# Copied unchanged from analysis/paper_table1.R (lifetime_risk), plus cold.
lifetime_risk <- function(mx_by_cause) {
  m <- dcast(mx_by_cause, age ~ cause, value.var = "mx")[order(age)]
  m_tot <- rowSums(m[, ..decade_cause_levels])
  q <- 1 - exp(-m_tot * decade_nx)
  l <- head(cumprod(c(1, 1 - q)), -1)
  d_cause <- l * q * (m[, ..decade_cause_levels] / m_tot)
  c(all = 100 * sum(d_cause[, ..temp_causes]),
    heat = 100 * sum(d_cause[, ..heat_causes]),
    cold = 100 * sum(d_cause[, ..cold_causes]))
}

geos <- rbindlist(lapply(1:3, function(s) {
  root <- file.path(batch_root, "geographies", paste0("ssp", s))
  rbindlist(lapply(c("europe", "region", "country"), function(lv) {
    ids <- list.dirs(file.path(root, lv), full.names = FALSE, recursive = FALSE)
    if (!length(ids)) return(NULL)
    data.table(ssp = s, level = lv, id = ids)
  }))
}))

res <- rbindlist(lapply(seq_len(nrow(geos)), function(i) {
  g <- geos[i]
  f <- file.path(batch_root, "geographies", paste0("ssp", g$ssp), g$level, g$id,
                 "03_master_table.csv")
  if (!file.exists(f)) return(NULL)
  master <- fread(f, select = c("label", "branch", "year", "age", "range",
                                "deaths_component", "pop"))
  rbindlist(lapply(names(periods), function(p) {
    rbindlist(lapply(c("with_cc", "without_cc"), function(b) {
      sched <- master[year %in% periods[[p]] & age %in% decade_age_levels & branch == b,
                      .(year, age, cause = range, mx = deaths_component / pop)][
        , .(mx = mean(mx)), by = .(age, cause)]
      r <- lifetime_risk(sched)
      data.table(ssp = g$ssp, level = g$level, id = g$id, geography = master$label[1],
                 period = p, branch = b, lifetime_risk_all_pct = r[["all"]],
                 lifetime_risk_heat_pct = r[["heat"]], lifetime_risk_cold_pct = r[["cold"]])
    }))
  }))
}))
res[, scenario := c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0")[ssp]]
setcolorder(res, c("ssp", "scenario"))
fwrite(res, file.path(out_dir, "lifetime_risk_periods.csv"))

checks <- data.table(check = "heat + cold = all",
                     max_abs_diff = res[, max(abs(lifetime_risk_heat_pct + lifetime_risk_cold_pct -
                                                    lifetime_risk_all_pct))])
if (nzchar(table1_full) && file.exists(table1_full)) {
  t1 <- fread(table1_full)[, .(ssp, level, id, t1_all = lifetime_risk_pct, t1_heat = lifetime_risk_heat_pct)]
  cmp <- merge(res[period == "2095-99" & branch == "with_cc"], t1, by = c("ssp", "level", "id"))
  checks <- rbind(checks, data.table(
    check = c("2095-99 with CC all = Table 1", "2095-99 with CC heat = Table 1", "geographies compared"),
    max_abs_diff = c(cmp[, max(abs(lifetime_risk_all_pct - t1_all))],
                     cmp[, max(abs(lifetime_risk_heat_pct - t1_heat))], nrow(cmp))))
}
fwrite(checks, file.path(out_dir, "lifetime_risk_periods_checks.csv"))
print(checks)
print(res[level != "country", .(scenario, geography, period, branch,
                                all = round(lifetime_risk_all_pct, 2),
                                heat = round(lifetime_risk_heat_pct, 2))])
