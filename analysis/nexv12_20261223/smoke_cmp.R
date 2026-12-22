suppressMessages(library(data.table))
S <- path.expand("~/claude_scratch/261223_overnight/smoke/root"); E <- path.expand("~/SHARED/temperature-mortality-le-li/results")
cmp <- function(a, b) { x <- fread(a); y <- fread(b); num <- names(x)[vapply(x, is.numeric, TRUE)]
  if (!identical(dim(x), dim(y))) return("DIM DIFFERS"); signif(max(abs(as.matrix(x[, ..num]) - as.matrix(y[, ..num])), na.rm=TRUE), 3) }
pairs <- list(
 c("main/ssp3/ES001C/ENSEMBLE/01_attribution_grouped.csv", "europe/heatsplit_20261222_edgefix/ssp3/ES001C/ENSEMBLE/01_attribution_grouped.csv"),
 c("main/ssp3/ES001C/ENSEMBLE/04_le_li_levels.csv", "europe/heatsplit_20261222_edgefix/ssp3/ES001C/ENSEMBLE/04_le_li_levels.csv"),
 c("main/ssp3/ES001C/GFDL_ESM4/04_le_li_levels.csv", "europe/heatsplit_20261222_edgefix/ssp3/ES001C/GFDL_ESM4/04_le_li_levels.csv"),
 c("main/ssp1/ES001C/ENSEMBLE/01_attribution_grouped.csv", "ssp1_assr_as_given_20261221/run/ssp1/ES001C/ENSEMBLE/01_attribution_grouped.csv"),
 c("main/ssp1/ES001C/ENSEMBLE/04_le_li_levels.csv", "ssp1_assr_as_given_20261221/run/ssp1/ES001C/ENSEMBLE/04_le_li_levels.csv"),
 c("p95/ssp3/ES001C/ENSEMBLE/03_master_table.csv", "europe/p95_edgefix_20261222/ssp3/ES001C/ENSEMBLE/03_master_table.csv"),
 c("p95/ssp3/ES001C/GFDL_ESM4/01_attribution_grouped.csv", "europe/threshold_sensitivities_20261104/trailing15_p95_p05/ssp3/ES001C/GFDL_ESM4/01_attribution_grouped.csv"),
 c("w30/ssp3/ES001C/GFDL_ESM4/01_attribution_grouped.csv", "europe/threshold_sensitivities_20261104/trailing30_p975/ssp3/ES001C/GFDL_ESM4/01_attribution_grouped.csv"))
for (p in pairs) { a <- file.path(S, p[1]); b <- file.path(E, p[2])
  cat(sprintf("%-55s %s\n", p[1], if (file.exists(a) && file.exists(b)) cmp(a, b) else paste("MISSING", file.exists(a), file.exists(b)))) }
