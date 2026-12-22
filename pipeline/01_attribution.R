#!/usr/bin/env Rscript

################################################################################
#
# Temperature-related mortality and its impact on life expectancy and
# lifespan inequality at older ages in European cities
#
# Pipeline Part 01: Attributable numbers by age group and temperature range
#   Requires: Part 00's <batch>/shared/prep_data.RData and city
#   00_demography_grouped.csv; data/tmeanproj.gz.parquet, data/coefs.csv and
#   data/city_results.csv. ENSEMBLE also requires all 19 GCM Part 01 outputs.
#   Produces: <batch>/ssp<SSP>/<city>/<GCM>/01_attribution_grouped.csv,
#   01_extreme_heat_days.csv and checks; ENSEMBLE also writes 01_gcm_spread.csv.
#   How to run: BUILD_PREP_CACHE=1 N_HORIUCHI=400 \
#   BATCH_ROOT_OVERRIDE=results/europe/sensitivities/paper_run \
#   ./run_pipeline.sh 3 all 32
#   Notes: SSP1 replacement and SSP1/SSP2 shape-check bypasses are exploratory.
#
#   Follows Masselot & Gasparrini (2025) 03_attribution.R for one city, one
#   SSP and the central ERF coefficients. For an individual GCM it follows
#   Masselot's attribution calculation; with GCM=ENSEMBLE it averages the
#   completed GCM-specific attributable numbers, as in Masselot's impact code.
#
#   Individual GCM calculation:
#     - ISIMIP3BASD calibration of the GCM series by month x calibration period
#     - `with_cc` = calibrated series; `without_cc` = Masselot's `demo` series
#       (each 5-year block recalibrated to the 2010-2014 distribution)
#     - AN = (1 - 1/RR) x daily deaths, RR >= 1, 29 February removed
#   Departure from Masselot: cold follows Lloyd et al. (2024), while heat is
#   split into moderate, normal-extreme and extreme ranges for this study.
#   Static P2.5/P97.5 use ERA5-Land 2000-2014. For year t, the moving P97.5
#   is the observed ERA5-Land baseline plus the change in the P97.5 of
#   Masselot's calibrated historical/future GCM `full` series:
#     ERA5 P97.5(2000-2014) +
#       [GCM P97.5(t-15:t-1) - GCM P97.5(2000-2014)].
#   This observed-baseline-plus-model-change rule follows Masselot's calibration
#   principle while removing residual GCM-specific baseline offsets. It is
#   clamped at the static P97.5. The without-CC branch uses the static P97.5,
#   so NormExtrHeat is empty.
#
################################################################################

source("pipeline/00_pkg_params.R")

if (gcm_name == "ENSEMBLE") {
  message(sprintf("\n[01] Ensemble-mean ANs for %s %s...", city_name, ssplabs[ssp_name]))

  gcm_files <- file.path(dirname(out_dir), gcmlist, "01_attribution_grouped.csv")
  missing <- gcmlist[!file.exists(gcm_files)]
  if (length(missing)) {
    stop(sprintf("Missing Part 01 outputs for: %s", paste(missing, collapse = ", ")), call. = FALSE)
  }

  an_all <- rbindlist(lapply(gcm_files, fread))
  keys <- c("branch", "year", "agegroup", "range")
  domain <- an_all[, .N, by = keys]
  if (any(domain$N != length(gcmlist)) || uniqueN(an_all$gcm) != length(gcmlist)) {
    stop("Per-GCM AN domains differ; cannot calculate the ensemble mean.", call. = FALSE)
  }

  ensemble <- an_all[, .(an = mean(an)), by = c(
    keys, "geo_id", "label", "ssp", "days_in_year", "annualization_rule"
  )]
  ensemble[, gcm := "ENSEMBLE"]
  setcolorder(ensemble, names(an_all))
  setorderv(ensemble, c("branch", "year", "agegroup", "range"))

  spread <- an_all[, .(
    an_mean = mean(an),
    an_sd = sd(an),
    an_min = min(an),
    an_max = max(an)
  ), by = keys]

  fwrite(ensemble, file.path(out_dir, "01_attribution_grouped.csv"))
  fwrite(spread, file.path(out_dir, "01_gcm_spread.csv"))

  day_files <- file.path(dirname(out_dir), gcmlist, "01_extreme_heat_days.csv")
  missing_day_files <- gcmlist[!file.exists(day_files)]
  if (!length(missing_day_files)) {
    day_all <- rbindlist(lapply(day_files, fread))
    day_keys <- c("branch", "year")
    day_domain <- day_all[, .N, by = day_keys]
    if (any(day_domain$N != length(gcmlist)) || uniqueN(day_all$gcm) != length(gcmlist)) {
      stop("Per-GCM extreme-heat-day domains differ; cannot calculate the ensemble mean.", call. = FALSE)
    }
    ensemble_days <- day_all[, .(
      extreme_heat_days = mean(extreme_heat_days),
      extreme_heat_threshold = mean(extreme_heat_threshold),
      mean_temperature = mean(mean_temperature)
    ), by = c(day_keys, "geo_id", "label", "ssp")]
    ensemble_days[, gcm := "ENSEMBLE"]
    setorder(ensemble_days, branch, year)
    fwrite(ensemble_days, file.path(out_dir, "01_extreme_heat_days.csv"))
  } else {
    warning("Extreme-heat-day files are unavailable for one or more GCMs; ensemble ANs were still written.")
  }
  message("Saved ensemble-mean ANs over ", length(gcmlist), " GCMs.")
  quit(save = "no")
}

path_tmean <- "data/tmeanproj.gz.parquet"
if (!gcm_name %in% gcmlist) stop(sprintf("Part 01 runs one GCM of gcmlist; got %s.", gcm_name), call. = FALSE)
extreme_heat_days_only <- tolower(Sys.getenv("EXTREME_HEAT_DAYS_ONLY", "0")) %chin%
  c("1", "true", "yes")

message(sprintf(
  "\n[01] Building %s %s %s...",
  city_name, ssplabs[ssp_name],
  if (extreme_heat_days_only) "extreme-heat-day counts" else "grouped attributable numbers"
))

grouped_file <- file.path(out_dir, "01_attribution_grouped.csv")
extreme_heat_days_file <- file.path(out_dir, "01_extreme_heat_days.csv")
checks_file <- file.path(check_dir, "01_attribution_checks.csv")
failures_file <- file.path(check_dir, "01_attribution_failures.csv")

# Masselot (2025) removes 29 February from all daily series and uses 365-day years.
annualization_rule_text <- "sum(daily AN) / 365 (29 Feb removed)"

#----- Load prepared thresholds/observations and verify the city identity

load(prep_data_file)
setDT(thresholds)
setDT(obs_data)

if (!extreme_heat_days_only) {
  city_meta <- fread("data/city_results.csv")
  city_meta <- unique(city_meta[URAU_CODE == city_id & LABEL == city_name & agegroup %in% agelabs])
  if (nrow(city_meta) != 3L) {
    stop(sprintf("City identifier verification failed for %s.", city_id), call. = FALSE)
  }
  city_meta <- city_meta[match(agelabs, agegroup)]
}

#----- Load the demographic domain built in Part 00

if (!extreme_heat_days_only) {
  demography <- fread(file.path(dem_dir, "00_demography_grouped.csv"))
  demography <- demography[geo_id == city_id & ssp == as.integer(ssp_name)]
  if (!nrow(demography)) {
    stop("Demographic domain for the city is empty; run 00_prep_data.R first.", call. = FALSE)
  }
}

city_thresholds <- thresholds[URAU_CODE == city_id & agegroup %in% agelabs]
if (nrow(city_thresholds) != 3L) stop(sprintf("Missing city threshold rows in prep_data.RData for %s.", city_id), call. = FALSE)
if (anyNA(city_thresholds)) stop("City thresholds contain NA values.", call. = FALSE)

#----- Load the city's historical (ERA5) observed temperature series

obs_city <- obs_data[URAU_CODE == city_id]
if (!nrow(obs_city)) stop("Historical observed temperatures for the city are missing.", call. = FALSE)
obs_city[, `:=`(
  year = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m")),
  month_day = format(date, "%m-%d")
)]
#----- Load and bias-correct projected (GCM) temperature

proj_ds <- open_dataset(path_tmean)
tmean_all <- proj_ds %>%
  filter(URAU_CODE == city_id, ssp %in% c("hist", ssp_name)) %>%
  collect() %>%
  as.data.table()

if (!(paste0("tas_", gcm_name) %in% names(tmean_all))) {
  stop(sprintf("Projected temperature column tas_%s not found.", gcm_name), call. = FALSE)
}

tmean_all <- tmean_all[, .(date, ssp, tmean = get(paste0("tas_", gcm_name)))]
tmean_all[, `:=`(
  year = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m")),
  month_day = format(date, "%m-%d")
)]

tmean_all <- tmean_all[month_day != "02-29"]
# Masselot (2025) 03_attribution.R: IITM_ESM has no SSP3 values for 2099; they
# are filled with the 2098 series.
if (gcm_name == "IITM_ESM" && ssp_name == "3") {
  fill_2098 <- tmean_all[ssp == ssp_name & year == 2098L, .(month_day, fill = tmean)]
  tmean_all <- merge(tmean_all, fill_2098, by = "month_day", all.x = TRUE, sort = FALSE)
  tmean_all[ssp == ssp_name & year == 2099L, tmean := fill]
  tmean_all[, fill := NULL]
  setorder(tmean_all, date)
}
tmean_future <- tmean_all[ssp == ssp_name & year %in% future_years]
hist_sim <- tmean_all[ssp == "hist" & year %between% histrange]
if (!nrow(tmean_future)) stop("Projected future temperature data are empty after city/GCM/year filtering.", call. = FALSE)
if (!nrow(hist_sim)) stop("Historical model temperatures for bias correction are missing from the projection table.", call. = FALSE)

#----- ISIMIP3 trend-preserving quantile mapping (Masselot & Gasparrini, 2025)

isimip3 <- function(obshist, simhist, simfut, yearobshist, yearsimhist, yearsimfut, detrend = TRUE) {
  if (detrend) {
    obstrend <- lm(obshist ~ yearobshist, na.action = na.exclude) |> predict() |> scale(scale = FALSE)
    simhisttrend <- lm(simhist ~ yearsimhist, na.action = na.exclude) |> predict() |> scale(scale = FALSE)
    simfuttrend <- lm(simfut ~ yearsimfut, na.action = na.exclude) |> predict() |> scale(scale = FALSE)

    obshist <- obshist - obstrend
    simhist <- simhist - simhisttrend
    simfut <- simfut - simfuttrend
  }

  ecdfobs <- ecdf(obshist)(obshist)
  deltaadd <- quantile(simfut, ecdfobs, na.rm = TRUE) - quantile(simhist, ecdfobs, na.rm = TRUE)
  obsfut <- deltaadd + obshist
  simfutcdf <- pnorm(simfut, mean(simfut, na.rm = TRUE), sd(simfut, na.rm = TRUE))
  calsimfut <- qnorm(p = simfutcdf, mean = mean(obsfut, na.rm = TRUE), sd = sd(obsfut, na.rm = TRUE))

  if (detrend) calsimfut <- calsimfut + simfuttrend
  calsimfut
}

#----- Exposure-response basis (bs, shared across variants and age groups)

obs_hist <- obs_city[year %between% histrange & month_day != "02-29"]
obs_repeat <- obs_city[year %in% hist_years_counterfactual, .(
  source_year = year,
  month_day,
  tmean_hist = tmean_obs
)]
if (anyDuplicated(obs_repeat, by = c("source_year", "month_day"))) {
  stop("Historical observed temperatures contain duplicate calendar dates.", call. = FALSE)
}
if (any(!is.finite(obs_repeat$tmean_hist))) {
  stop("Historical observed temperatures contain non-finite values.", call. = FALSE)
}

if (!extreme_heat_days_only) {
  # ERF basis: knots and boundaries must be those used to estimate the ERFs, i.e.
  # percentiles of the city's FULL observed ERA5-Land series (1990-2019), as in
  # Masselot & Gasparrini (2025) 03_attribution.R (`tper`). Using any other window
  # changes the shape of the published exposure-response function.
  tper <- quantile(obs_city$tmean_obs, predper / 100, na.rm = TRUE)
  knots <- tper[paste0(varper, ".0%")]
  bound <- range(tper)

  #----- Validation fixture: reproduce Masselot et al. (2023) published historical
  # excess deaths (city_results.csv) for this city's 65+ age groups from ERA5,
  # the published coefficients and MMT. Checks the ERF reconstruction end to end.
  fixture_rows <- list()
  coef_fix <- fread("data/coefs.csv")[URAU_CODE == city_id]
  for (agegrp in agelabs) {
    cm <- city_meta[agegroup == agegrp]
    bfix <- as.matrix(coef_fix[agegroup == agegrp, .(b1, b2, b3, b4, b5)])
    bx <- suppressWarnings(onebasis(obs_city$tmean_obs, fun = varfun, degree = vardegree, knots = knots, Bound = bound))
    bc <- scale(bx, center = onebasis(cm$mmt, fun = varfun, degree = vardegree, knots = knots, Bound = bound), scale = FALSE)
    rr_fix <- exp(as.numeric(bc %*% t(bfix)))
    an_fix <- (1 - 1 / rr_fix) * cm$death / 365.25
    n_years <- uniqueN(obs_city$year)
    fixture_rows[[agegrp]] <- data.table(
      agegroup = agegrp,
      heat = sum(an_fix[obs_city$tmean_obs > cm$mmt]) / n_years,
      cold = sum(an_fix[obs_city$tmean_obs <= cm$mmt]) / n_years,
      pub_heat = cm$excess_heat_est,
      pub_cold = cm$excess_cold_est
    )
  }
  fixture <- rbindlist(fixture_rows)
  fixture[, max_rel_error := pmax(abs(heat / pub_heat - 1), abs(cold / pub_cold - 1))]
  fixture_tolerance <- 1e-3

  coef_dt <- fread("data/coefs.csv")[URAU_CODE == city_id & agegroup %in% agelabs]
}

city_results <- list()
extreme_heat_day_results <- list()
assemble_extreme_heat_days <- function(results) {
  ans <- rbindlist(results, use.names = TRUE)
  setcolorder(ans, c(
    "branch", "year", "extreme_heat_days", "extreme_heat_threshold",
    "mean_temperature", "geo_id", "label", "ssp", "gcm"))
  setorder(ans, branch, year)
  ans
}

#----- Build the two temperature variants, then loop age groups within each

#----- Calibrated series (Masselot 2025): "full" = with climate change,
# "demo" = recalibrated without additional warming

# A longer threshold sensitivity needs model years before 2000. They are
# calibrated with the same 2000-2014 observed/model reference distribution;
# the canonical 15-year setting still starts at 2000 and is unchanged.
calibration_start <- min(histrange[1], min(future_years) - 5L - ext_window)
cal_src <- rbind(
  tmean_all[ssp == "hist" & year %between% c(calibration_start, histrange[2])],
  tmean_all[ssp == ssp_name & year >= min(projrange)]
)
cal_src[, calperiod := cut(year, c(calibration_start, projrange), right = FALSE)]
if (anyNA(cal_src$calperiod)) stop("Temperature years fall outside the calibration periods.", call. = FALSE)
cal_src[, full := {
  m <- .BY$month
  obs_m <- obs_hist[month == m]
  sim_h_m <- hist_sim[month == m]
  isimip3(
    obshist = obs_m$tmean_obs, simhist = sim_h_m$tmean, simfut = tmean,
    yearobshist = obs_m$year, yearsimhist = sim_h_m$year, yearsimfut = year
  )
}, by = .(month, calperiod)]
cal_src[, year5 := (year %/% 5L) * 5L]
cal_src[, demo := {
  m <- .BY$month
  ref <- cal_src[month == m & year5 == counterfactual_ref_year5]
  isimip3(
    obshist = ref$full, simhist = full, simfut = full,
    yearobshist = ref$year, yearsimhist = year, yearsimfut = year
  )
}, by = .(month, year5)]

# Moving extreme-heat threshold. The 2000-2014 portion is the calibrated
# historical GCM `full` series used by Masselot; projected years use the
# corresponding calibrated future `full` series. The modelled change from the
# GCM's own 2000-2014 P97.5 is added to the observed ERA5-Land 2000-2014 P97.5.
# Masselot does not have this study-specific heat split, but the anchoring
# applies his observed-baseline-plus-simulated-change calibration principle.
static_p97_values <- unique(city_thresholds$p97_5)
if (length(static_p97_values) != 1L) {
  stop("Static P97.5 is not unique across city age-group rows.", call. = FALSE)
}
static_p97 <- static_p97_values[[1L]]
model_baseline_p97 <- as.numeric(quantile(
  cal_src[year %between% threshold_years, full],
  extreme_probs[["p97_5"]], na.rm = TRUE
))
moving_years <- seq.int(min(future_years) - 5L, max(future_years))
moving_thresholds <- rbindlist(lapply(moving_years, function(target_year) {
  window <- cal_src[year %between% c(target_year - ext_window, target_year - 1L)]
  data.table(
    year = target_year,
    window_start = target_year - ext_window,
    window_end = target_year - 1L,
    n_years = uniqueN(window$year),
    n_days = nrow(window),
    moving_p97_5_raw = as.numeric(quantile(window$full, extreme_probs[["p97_5"]], na.rm = TRUE))
  )
}))
if (any(moving_thresholds$n_years != ext_window) || any(moving_thresholds$n_days != ext_window * 365L)) {
  stop(sprintf(
    "A moving heat-threshold window is incomplete; expected %d complete 365-day years.",
    ext_window
  ), call. = FALSE)
}
moving_thresholds[, `:=`(
  static_p97_5 = static_p97,
  model_baseline_p97_5 = model_baseline_p97,
  moving_delta_p97_5 = moving_p97_5_raw - model_baseline_p97,
  moving_p97_5_anchored_raw = static_p97 +
    (moving_p97_5_raw - model_baseline_p97)
)]
moving_thresholds[, `:=`(
  clamped = moving_p97_5_anchored_raw < static_p97,
  moving_p97_5 = pmax(moving_p97_5_anchored_raw, static_p97)
)]
moving_2015_diff <- moving_thresholds[year == 2015L, abs(moving_p97_5_anchored_raw - static_p97)]
moving_match_tol <- 1e-8
clamp_count <- moving_thresholds[clamped == TRUE, .N]

# Diagnostic: warming signal by decade in each branch (vs the 2010-2014 reference)
ref_mean <- cal_src[year5 == counterfactual_ref_year5, mean(full)]
warming_tbl <- cal_src[year >= min(future_years), .(
  full_minus_ref = mean(full) - ref_mean,
  demo_minus_ref = mean(demo) - ref_mean
), by = .(decade = (year %/% 10L) * 10L)]
max_demo_drift <- max(abs(warming_tbl$demo_minus_ref))

for (variant in branch_levels) {
  t_work <- copy(tmean_future)
  t_work[, days_in_year := 365L]
  coverage <- t_work[, .(rows = .N, unique_dates = uniqueN(date), expected_days = unique(days_in_year)), by = year]
  if (any(coverage$rows != coverage$expected_days) || any(coverage$unique_dates != coverage$expected_days)) {
    bad <- coverage[rows != expected_days | unique_dates != expected_days][1L]
    stop(sprintf("Incomplete daily temperature coverage for %s: year=%d, rows=%d, unique_dates=%d, expected=%d.", variant, bad$year, bad$rows, bad$unique_dates, bad$expected_days), call. = FALSE)
  }
  if (variant == "with_cc") {
    # Masselot (2025): calibrated by month x calibration period against ERA5 2000-2014
    t_work <- merge(t_work, cal_src[, .(date, tmean_variant = full)], by = "date", all.x = TRUE, sort = FALSE)
    t_work <- merge(t_work, moving_thresholds[, .(year, moving_p97_5)], by = "year", all.x = TRUE, sort = FALSE)
    t_work[, temp_branch := "with_cc"]
  } else if (counterfactual == "masselot_demo") {
    t_work <- merge(t_work, cal_src[, .(date, tmean_variant = demo)], by = "date", all.x = TRUE, sort = FALSE)
    t_work[, moving_p97_5 := static_p97]
    t_work[, temp_branch := "without_cc"]
  } else if (counterfactual == "era5_cycle") {
    t_work[, source_year := min(hist_years_counterfactual) + ((year - min(future_years)) %% length(hist_years_counterfactual))]
    t_work <- merge(t_work, obs_repeat, by = c("source_year", "month_day"), all.x = TRUE, sort = FALSE)
    t_work[, tmean_variant := tmean_hist]
    t_work[, moving_p97_5 := static_p97]
    t_work[, temp_branch := "without_cc"]
    t_work[, c("source_year", "tmean_hist") := NULL]
  } else {
    stop(sprintf("Unknown counterfactual '%s'.", counterfactual), call. = FALSE)
  }

  if (anyNA(t_work$tmean_variant)) {
    stop(sprintf("Temperature variant %s contains NA values after construction.", variant), call. = FALSE)
  }

  # Age-independent warning-day proxy: days at or above the same annual
  # extreme-heat threshold used to delimit the study's extreme-heat range.
  day_result <- t_work[, .(
    extreme_heat_days = sum(tmean_variant >= moving_p97_5),
    extreme_heat_threshold = unique(moving_p97_5),
    mean_temperature = mean(tmean_variant)
  ), by = year]
  day_result[, `:=`(
    branch = variant,
    geo_id = city_id,
    label = city_name,
    ssp = as.integer(ssp_name),
    gcm = gcm_name)]
  extreme_heat_day_results[[variant]] <- day_result

  if (extreme_heat_days_only) next

  #----- Per age group: classify temperature range, compute AF/AN, annualise
  for (agegrp in agelabs) {
    age_row <- city_thresholds[agegroup == agegrp]
    if (nrow(age_row) != 1L) stop(sprintf("Missing city threshold row for age group %s.", agegrp), call. = FALSE)

    p2_5 <- age_row[["p2_5"]]
    p97_5 <- age_row[["p97_5"]]
    mmt <- age_row[["mmt"]]
    death_annual <- demography[agegroup == agegrp, .(year, death)]
    setorder(death_annual, year)
    age_work <- merge(copy(t_work), death_annual, by = "year", all.x = TRUE, sort = FALSE)
    if (nrow(age_work) != nrow(t_work) || !identical(names(age_work)[names(age_work) == "death"], "death")) {
      stop(sprintf("Annual-death join changed the temperature domain for %s/%s.", city_id, agegrp), call. = FALSE)
    }
    if (anyNA(age_work$death)) stop(sprintf("Missing annual deaths for %s/%s.", city_id, agegrp), call. = FALSE)

    # Split at the MMT first. Cold uses the static P2.5. Heat below the static
    # P97.5 is moderate, heat between static and moving P97.5 is normal-extreme,
    # and heat at/above the moving P97.5 is extreme. The same rule applies when
    # the MMT exceeds the static P97.5: moderate heat is then empty, and heat
    # days are still split at the moving threshold (no blanket edge rule, which
    # would count normal-extreme heat as extreme).
    tv <- age_work$tmean_variant
    heat_idx <- fifelse(
      tv < p97_5,
      "ModHeat",
      fifelse(
        age_work$moving_p97_5 <= p97_5 | tv >= age_work$moving_p97_5,
        "ExtrHeat",
        "NormExtrHeat"
      )
    )
    range_idx <- fifelse(
      tv < mmt,
      fifelse(tv < p2_5, "ExtrCold", "ModCold"),
      heat_idx
    )

    b_fut <- onebasis(age_work$tmean_variant, fun = varfun, degree = vardegree, knots = knots, Bound = bound)
    b_mmt <- onebasis(mmt, fun = varfun, degree = vardegree, knots = knots, Bound = bound)
    b_centered <- scale(b_fut, center = b_mmt, scale = FALSE)

    age_coefs <- as.matrix(coef_dt[agegroup == agegrp, .(b1, b2, b3, b4, b5)])
    if (nrow(age_coefs) != 1L) stop(sprintf("Missing central coefficients for %s/%s.", city_id, agegrp), call. = FALSE)

    log_rr <- as.numeric(b_centered %*% t(age_coefs))
    # Masselot (2025): RR not allowed below 1 (`rr <- pmax(exp(bcen %*% coef), 1)`),
    # so extrapolated tails cannot produce negative ANs. Simon's methods draft 2.4.1.
    rr <- pmax(exp(log_rr), 1)
    af <- 1 - 1 / rr
    an_daily <- af * age_work$death

    annual <- data.table(
      year = age_work$year,
      agegroup = agegrp,
      range = range_idx,
      an = an_daily,
      branch = variant,
      days_in_year = age_work$days_in_year
    )
    annual <- annual[, .(an = sum(an) / unique(days_in_year)), by = .(year, agegroup, range, branch)]
    annual[, `:=`(geo_id = city_id, label = city_name, ssp = as.integer(ssp_name), gcm = gcm_name)]
    city_results[[length(city_results) + 1L]] <- annual
  }
}

extreme_heat_days <- assemble_extreme_heat_days(extreme_heat_day_results)
expected_day_rows <- length(branch_levels) * length(future_years)
if (extreme_heat_days_only) {
  domain_ok <- nrow(extreme_heat_days) == expected_day_rows &&
    uniqueN(extreme_heat_days[, .(branch, year)]) == expected_day_rows
  range_ok <- !any(!is.finite(unlist(extreme_heat_days[, .(
    extreme_heat_days, extreme_heat_threshold, mean_temperature)]))) &&
    all(extreme_heat_days$extreme_heat_days %between% c(0, 365))
  day_checks <- data.table(
    check_name = c("extreme_heat_days_domain", "extreme_heat_days_range"),
    status = c(if (domain_ok) "PASS" else "FAIL", if (range_ok) "PASS" else "FAIL"),
    value = c(
      sprintf("%d rows", nrow(extreme_heat_days)),
      sprintf("%.0f to %.0f days/year", min(extreme_heat_days$extreme_heat_days),
              max(extreme_heat_days$extreme_heat_days))
    ),
    threshold = c(
      sprintf("%d branch-year rows", expected_day_rows),
      "finite values and 0 to 365 extreme-heat days per year"
    )
  )
  fwrite(day_checks, file.path(check_dir, "01_extreme_heat_days_checks.csv"))
  if (!domain_ok || !range_ok) {
    stop("Extreme-heat-day-only validation failed.", call. = FALSE)
  }
  fwrite(extreme_heat_days, extreme_heat_days_file)
  message("Saved extreme-heat days to ", extreme_heat_days_file)
  quit(save = "no")
}

#----- Assemble the full (branch x year x agegroup x range) domain, zero-filled

grouped <- rbindlist(city_results, use.names = TRUE)
setorder(grouped, branch, year, agegroup, range)

if (any(!grouped$range %in% range_levels)) stop("Unexpected temperature range labels produced.", call. = FALSE)

full_domain <- CJ(branch = branch_levels, year = future_years, agegroup = agelabs, range = range_levels)
grouped <- merge(full_domain, grouped, by = c("branch", "year", "agegroup", "range"), all.x = TRUE, sort = FALSE)
grouped[is.na(an), an := 0]
grouped[, `:=`(geo_id = city_id, label = city_name, ssp = as.integer(ssp_name), gcm = gcm_name)]

year_days_tbl <- data.table(year = sort(unique(grouped$year)))
year_days_tbl[, days_in_year := 365L]

grouped <- merge(grouped, year_days_tbl, by = "year", all.x = TRUE, sort = FALSE)
grouped[, annualization_rule := annualization_rule_text]

#----- Invariant checks (project convention: a failing check stops the run)

checks <- data.table(
  check_name = c(
    "city_identifier_unique",
    "projected_gcm_present",
    "annualization_rule_documented",
    "year_specific_day_counts",
    "domain_complete_with_cc",
    "domain_complete_without_cc",
    "finite_signed_an",
    "masselot2023_fixture",
    "counterfactual_no_warming",
    "moving_windows_complete",
    "moving_2015_equals_static",
    "without_cc_normextr_empty",
    "extreme_heat_days_domain",
    "extreme_heat_days_range",
    "moving_threshold_clamp_count"
  ),
  status = c(
    if (nrow(city_meta) == 3L) "PASS" else "FAIL",
    if (uniqueN(grouped$gcm) == 1L && unique(grouped$gcm) == gcm_name) "PASS" else "FAIL",
    if (all(grouped$annualization_rule == annualization_rule_text)) "PASS" else "FAIL",
    if (all(year_days_tbl$days_in_year == 365L)) "PASS" else "FAIL",
    if (nrow(unique(grouped[branch == "with_cc"], by = c("year", "agegroup", "range"))) == nrow(full_domain[branch == "with_cc"]) ) "PASS" else "FAIL",
    if (nrow(unique(grouped[branch == "without_cc"], by = c("year", "agegroup", "range"))) == nrow(full_domain[branch == "without_cc"]) ) "PASS" else "FAIL",
    if (!any(!is.finite(grouped$an)) && all(grouped$an >= 0)) "PASS" else "FAIL",
    if (all(fixture$max_rel_error <= fixture_tolerance)) "PASS" else "FAIL",
    if (counterfactual != "masselot_demo" || max_demo_drift <= 0.25) "PASS" else "FAIL",
    if (all(moving_thresholds$n_years == ext_window) && all(moving_thresholds$n_days == ext_window * 365L)) "PASS" else "FAIL",
    if (ext_window != 15L ||
        (length(moving_2015_diff) == 1L && moving_2015_diff <= moving_match_tol)) "PASS" else "FAIL",
    if (sum(grouped[branch == "without_cc" & range == "NormExtrHeat", an]) == 0) "PASS" else "FAIL",
    if (nrow(extreme_heat_days) == expected_day_rows &&
        uniqueN(extreme_heat_days[, .(branch, year)]) == expected_day_rows) "PASS" else "FAIL",
    if (!any(!is.finite(unlist(extreme_heat_days[, .(
          extreme_heat_days, extreme_heat_threshold, mean_temperature)]))) &&
        all(extreme_heat_days$extreme_heat_days %between% c(0, 365))) "PASS" else "FAIL",
    "PASS"
  ),
  value = c(
    nrow(city_meta),
    unique(grouped$gcm),
    annualization_rule_text,
    paste(sort(unique(year_days_tbl$days_in_year)), collapse = ","),
    nrow(grouped[branch == "with_cc"]),
    nrow(grouped[branch == "without_cc"]),
    sprintf("min_an=%g; max_an=%g", min(grouped$an), max(grouped$an)),
    sprintf("max_rel_error=%.2e", max(fixture$max_rel_error)),
    sprintf("%s; max |decadal mean - 2010-14 mean| = %.3f C (with_cc 2090s: %+.2f C)", counterfactual, max_demo_drift, warming_tbl[decade == 2090, full_minus_ref]),
    sprintf("%d windows; %d years and %d days each", nrow(moving_thresholds), ext_window, ext_window * 365L),
    sprintf("abs diff = %.12g C", moving_2015_diff),
    sprintf("sum AN = %.12g", sum(grouped[branch == "without_cc" & range == "NormExtrHeat", an])),
    sprintf("%d rows", nrow(extreme_heat_days)),
    sprintf("%.0f to %.0f days/year", min(extreme_heat_days$extreme_heat_days),
            max(extreme_heat_days$extreme_heat_days)),
    sprintf("%d of %d years", clamp_count, nrow(moving_thresholds))
  ),
  threshold = c(
    "unique city identifier",
    gcm_name,
    annualization_rule_text,
    "365-day years (29 Feb removed)",
    sprintf("%d rows", nrow(full_domain[branch == "with_cc"])),
    sprintf("%d rows", nrow(full_domain[branch == "without_cc"])),
    "finite and non-negative AN (RR clamped at 1)",
    sprintf("<= %g vs published heat/cold excess (Masselot 2023)", fixture_tolerance),
    "<= 0.25 C decadal drift in the without-CC series",
    sprintf("every window has %d years and %d days", ext_window, ext_window * 365L),
    if (ext_window == 15L) sprintf("absolute difference <= %g C", moving_match_tol) else
      "informational for non-canonical trailing-window sensitivity",
    "exactly zero attributable deaths",
    sprintf("%d branch-year rows", expected_day_rows),
    "finite values and 0 to 365 extreme-heat days per year",
    "informational count; moving P97.5 is clamped to static P97.5"
  )
)

failures <- data.table()
if (any(checks$status == "FAIL")) {
  failures <- rbindlist(lapply(which(checks$status == "FAIL"), function(i) {
    data.table(
      failing_check = checks$check_name[i],
      observed_value = checks$value[i],
      expected_bound = checks$threshold[i]
    )
  }), fill = TRUE)
}

#----- Persist checks before exposing primary outputs

fwrite(checks, checks_file)
fwrite(moving_thresholds, file.path(check_dir, "01_moving_heat_thresholds.csv"))
if (nrow(failures)) {
  fwrite(failures, failures_file)
  stop(sprintf("01_attribution.R failed %d invariant(s); see %s", nrow(failures), failures_file), call. = FALSE)
} else {
  if (file.exists(failures_file)) file.remove(failures_file)
  invisible(file.create(failures_file))
}

fwrite(grouped, grouped_file)
fwrite(extreme_heat_days, extreme_heat_days_file)

message("Saved grouped AN to ", grouped_file)
message("Saved extreme-heat days to ", extreme_heat_days_file)
message("Saved checks to ", checks_file)
