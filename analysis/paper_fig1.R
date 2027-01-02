#!/usr/bin/env Rscript

################################################################################
# Figure 1: annual absolute risk by age and temperature range.
# Requires: Parts 00-04 for all three SSPs, 854 cities and 19 GCMs; pooled
# <batch>/geographies/ssp<SSP>/<level>/<id>/03_master_table.csv;
# <batch>/ssp<SSP>/<city>/ENSEMBLE/01_attribution_grouped.csv;
# <batch>/ssp3/<city>/demography/00_demography_single_age.csv;
# data/city_results.csv, data/wittgenstein_pop.csv, data/wittgenstein_assr.csv
# and analysis/output_names.R. ATTRIBUTION_ROOT can select another Part 01 root.
# Produces: FIGURE_ROOT/{figures,figures_pdf,data}/figure01_* and Figure 1 checks.
# How to run: BATCH_ROOT=results/europe/heatsplit_20261013 \
#   FIGURE_ROOT=results/paper_output_new GEO_LEVEL=all SSP_SET=1,2,3 \
#   Rscript analysis/paper_fig1.R
# Notes: SSP1 uses Wittgenstein survival ratios as given. SSP1 and SSP2 bypass the
#   shape check; see README.md.
################################################################################
source("analysis/output_names.R")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

batch_root <- Sys.getenv("BATCH_ROOT", "results/europe/heatsplit_20261013")
attribution_root <- Sys.getenv("ATTRIBUTION_ROOT", batch_root)
figure_root <- Sys.getenv("FIGURE_ROOT", "results/figures_simon_20oct")
geo_level <- tolower(Sys.getenv("GEO_LEVEL", "all"))
geo_id_filter <- Sys.getenv("GEO_ID", "")
extreme_cold_prob <- as.numeric(Sys.getenv("EXTREME_COLD_PROB", "0.025"))
extreme_heat_prob <- as.numeric(Sys.getenv("EXTREME_HEAT_PROB", "0.975"))
extreme_window_years <- as.integer(Sys.getenv("EXTREME_WINDOW_YEARS", "15"))
figure_title_suffix <- trimws(Sys.getenv("FIGURE_TITLE_SUFFIX", ""))
if (anyNA(c(extreme_cold_prob, extreme_heat_prob, extreme_window_years)) ||
    extreme_cold_prob <= 0 || extreme_cold_prob >= 1 ||
    extreme_heat_prob <= 0 || extreme_heat_prob >= 1 || extreme_window_years < 1L) {
  stop("Invalid extreme-temperature threshold configuration.", call. = FALSE)
}
format_percentile <- function(prob) format(100 * prob, trim = TRUE, scientific = FALSE)
cold_percentile <- format_percentile(extreme_cold_prob)
heat_percentile <- format_percentile(extreme_heat_prob)
title_suffix <- if (nzchar(figure_title_suffix)) paste0(" (", figure_title_suffix, ")") else ""
ssp_set <- as.integer(strsplit(Sys.getenv("SSP_SET", "1,2,3"), ",", fixed = TRUE)[[1]])
if (!length(ssp_set) || anyNA(ssp_set) || any(!ssp_set %in% 1:3))
  stop("SSP_SET must be a comma-separated subset of 1,2,3.", call. = FALSE)
if (!geo_level %chin% c("all", "europe", "region"))
  stop("GEO_LEVEL must be all, europe, or region.", call. = FALSE)
dir.create(file.path(figure_root, "data"), recursive = TRUE, showWarnings = FALSE)

ranges <- c("ExtrCold", "ModCold", "ModHeat", "NormExtrHeat", "ExtrHeat")
range_labels <- c(ExtrCold = "Extreme cold", ModCold = "Moderate cold",
                  ModHeat = "Moderate heat", NormExtrHeat = "Normal extreme heat",
                  ExtrHeat = "Extreme heat")
range_colours <- c(ExtrCold = "#24558A", ModCold = "#86BCE2",
                   ModHeat = "#F3C623", NormExtrHeat = "#F06B18", ExtrHeat = "#AD1A2B")
stack_order <- c("ModCold", "ExtrCold", "ModHeat", "NormExtrHeat", "ExtrHeat")
ssp_labels <- c(`1` = "SSP1–2.6", `2` = "SSP2–4.5", `3` = "SSP3–7.0")
period_labels <- c(`2020` = "2020–24", `2055` = "2055–59", `2095` = "2095–99")
source_bands <- c("65--69", "70--74", "75--79", "80--84",
                  "85--89", "90--94", "95--99", "100+")
age_levels <- c("65–69", "70–74", "75–79", "80–84", "85–89", "90–94", "95+")
age_map <- data.table(
  source_band = source_bands,
  age_band = c(age_levels[1:6], "95+", "95+"),
  agegroup = c(rep("65-74", 2), rep("75-84", 2), rep("85+", 4))
)
starts <- c(2020L, 2055L, 2095L)
figure_years <- unlist(lapply(starts, function(start) start:(start + 4L)), use.names = FALSE)
period_start <- function(year) {
  ans <- rep(NA_integer_, length(year))
  for (start in starts) ans[year %in% start:(start + 4L)] <- start
  ans
}

needed <- c("data/city_results.csv", "data/wittgenstein_pop.csv", "data/wittgenstein_assr.csv")
if (any(!file.exists(needed))) stop("Missing input: ", paste(needed[!file.exists(needed)], collapse = ", "))

message("[Figure 1] Preparing exact-band demography...")
city_results <- fread("data/city_results.csv")
meta <- unique(city_results[, .(
  city = URAU_CODE, city_name = LABEL, country = CNTR_CODE,
  country_name = cntr_name, region
)])
if (nrow(meta) != 854L || anyDuplicated(meta$city)) stop("Expected 854 cities.")
# City population and deaths for each ERF age group. The city-to-country factors
# are age group-specific, as in Part 00 (pipeline/00_prep_data.R) and Masselot
# et al. (2025). Before 11 Dec 2026 this script used the 75-84 factors for every
# age group, which mis-scaled population and deaths at 65-74y and 85y+.
city_groups <- unique(city_results[agegroup %chin% c("65-74", "75-84", "85+"), .(
  city = URAU_CODE, agegroup, city_pop = agepop, city_death = death
)])
if (nrow(city_groups) != 3L * 854L || anyDuplicated(city_groups, by = c("city", "agegroup")))
  stop("Expected one calibration row per city and age group 65-74, 75-84, 85+.")

pop <- fread("data/wittgenstein_pop.csv")[
  ssp %in% ssp_set & age %chin% source_bands & sex %chin% c("Female", "Male"),
  .(ssp = as.integer(ssp), country = CNTR_CODE, source_band = as.character(age), sex,
    year_start = as.integer(year), pop_k = as.numeric(pop))]
assr <- fread("data/wittgenstein_assr.csv")[
  ssp %in% ssp_set & age %chin% source_bands & sex %chin% c("Female", "Male"),
  .(ssp = as.integer(ssp), country = CNTR_CODE, source_band = as.character(age), sex,
    year_start = as.integer(sub("^([0-9]{4}).*$", "\\1", period)), assr = as.numeric(assr))]
country_band <- merge(pop, assr, by = c("ssp", "country", "source_band", "sex", "year_start"))
country_band <- merge(country_band, age_map, by = "source_band", all.x = TRUE)
if (!nrow(country_band) || anyNA(country_band[, .(pop_k, assr, agegroup)]))
  stop("The demographic source tables did not merge cleanly.")

# The three snapshots are each held for five years in the 2000–2014 calibration.
calibration <- country_band[
  year_start %in% c(2000L, 2005L, 2010L),
  .(country_pop = sum(pop_k) * 1000,
    country_death = sum(pop_k * (1 - assr) / 5) * 1000),
  by = .(ssp, country, agegroup, year_start)
][, .(country_pop = mean(country_pop), country_death = mean(country_death), n = .N),
  by = .(ssp, country, agegroup)]
if (any(calibration$n != 3L) || any(calibration$country_death <= 0))
  stop("The 2000–2014 calibration snapshots are incomplete.")
factors <- merge(merge(meta, city_groups, by = "city"), calibration,
                 by = c("country", "agegroup"), allow.cartesian = TRUE)
factors[, `:=`(popfac = city_pop / country_pop, dfac = city_death / country_death)]
if (nrow(factors) != 3L * 854L * length(ssp_set) || any(!is.finite(factors$popfac + factors$dfac)))
  stop("City calibration factors are incomplete.")

future <- country_band[year_start %in% starts,
  .(country_pop = sum(pop_k) * 1000,
    country_deaths_5y = sum(pop_k * (1 - assr)) * 1000),
  by = .(ssp, country, year_start, source_band, age_band, agegroup)]
bands <- merge(factors[, .(city, city_name, country, country_name, region, ssp, agegroup, popfac, dfac)],
               future, by = c("ssp", "country", "agegroup"), allow.cartesian = TRUE)
bands[, `:=`(population = country_pop * popfac, deaths_5y = country_deaths_5y * dfac)]
bands <- bands[, .(population = sum(population), deaths_5y = sum(deaths_5y)),
  by = .(city, city_name, country, country_name, region, ssp, year_start, age_band, agegroup)]
if (any(bands$population <= 0) || any(bands$deaths_5y < 0)) stop("Invalid band demography.")
# SSP1 survival ratios stored as exactly 1 (kept as given) can leave a whole ERF age group with zero deaths. Its
# attributable deaths are then zero too, so the band weights fall back to population weights (bookkeeping only;
# same rule as pipeline/00_prep_data.R).
weights <- bands[, .(age_band, death_weight = if (sum(deaths_5y) > 0) deaths_5y / sum(deaths_5y) else population / sum(population)),
                 by = .(city, ssp, year_start, agegroup)]
weight_sums <- weights[, sum(death_weight), by = .(city, ssp, year_start, agegroup)]$V1
if (max(abs(weight_sums - 1)) > 1e-12) stop("Band death weights do not sum to one.")

message("[Figure 1] Reading 19-GCM ensemble attribution outputs...")
read_city <- function(ssp, city) {
  path <- file.path(attribution_root, paste0("ssp", ssp), city, "ENSEMBLE", "01_attribution_grouped.csv")
  if (!file.exists(path)) stop("Missing attribution file: ", path)
  x <- fread(path)[
    year %in% figure_years & branch %chin% c("with_cc", "without_cc") & range %chin% ranges,
    .(an = sum(an)),
    by = .(city = geo_id, branch, agegroup, range,
           year_start = period_start(year))]
  x[, ssp := as.integer(ssp)]
  x
}
attribution <- rbindlist(lapply(ssp_set, function(s) {
  root <- file.path(attribution_root, paste0("ssp", s))
  cities <- sort(list.dirs(root, recursive = FALSE, full.names = FALSE))
  cities <- cities[file.exists(file.path(root, cities, "ENSEMBLE", "01_attribution_grouped.csv"))]
  if (length(cities) != 854L) stop("Expected 854 ensemble city files for SSP", s, ".")
  rbindlist(lapply(cities, function(city) read_city(s, city)))
}))
expected <- length(ssp_set) * 854L * 2L * 3L * 5L * length(starts)
if (nrow(attribution) != expected || any(!is.finite(attribution$an))) stop("Incomplete attribution domain.")

allocated <- merge(attribution, weights, by = c("city", "ssp", "year_start", "agegroup"),
                   allow.cartesian = TRUE)
allocated[, band_an := an * death_weight]
allocation_check <- merge(
  attribution[, .(source_an = sum(an)), by = .(ssp, year_start, city, branch, agegroup, range)],
  allocated[, .(allocated_an = sum(band_an)), by = .(ssp, year_start, city, branch, agegroup, range)],
  by = c("ssp", "year_start", "city", "branch", "agegroup", "range"))
allocation_check[, absolute_difference := abs(source_an - allocated_an)]
if (max(allocation_check$absolute_difference) > 1e-10) stop("Band allocation changed attribution totals.")

specs <- rbind(
  data.table(level = "europe", id = "EUROPE", label = "Europe", region = NA_character_),
  data.table(level = "region", id = c("Northern", "Western", "Eastern", "Southern"),
             label = paste(c("Northern", "Western", "Eastern", "Southern"), "Europe"),
             region = c("Northern", "Western", "Eastern", "Southern")))
if (geo_level == "europe") specs <- specs[level == "europe"]
if (geo_level == "region") {
  specs <- specs[level == "region" & (!nzchar(geo_id_filter) | id == geo_id_filter)]
  if (!nrow(specs)) stop("Unknown region GEO_ID: ", geo_id_filter)
}

pool_geo <- function(spec) {
  cities <- if (spec$level == "europe") meta$city else meta[region == spec$region, city]
  base <- bands[city %chin% cities, .(population = sum(population), deaths_5y = sum(deaths_5y)),
                by = .(ssp, year_start, age_band)]
  a <- allocated[city %chin% cities, .(band_an = sum(band_an)),
                 by = .(ssp, year_start, age_band, branch, range)]
  climate <- a[, .(climate_adjustment = sum(band_an[branch == "with_cc"]) -
                                          sum(band_an[branch == "without_cc"])),
               by = .(ssp, year_start, age_band)]
  d <- merge(a, merge(base, climate, by = c("ssp", "year_start", "age_band")),
             by = c("ssp", "year_start", "age_band"))
  d[, total_deaths_5y := fifelse(branch == "with_cc", deaths_5y + climate_adjustment, deaths_5y)]
  d[, annual_probability := 1 - exp(-total_deaths_5y / (5 * population))]
  # A band with no deaths (SSP1 survival ratios of 1, kept as given) has no attributable deaths either: risk 0
  # (the limit as deaths go to 0). Any other 0/0 still fails the check below.
  d[, risk := fifelse(total_deaths_5y == 0 & band_an == 0, 0, band_an / total_deaths_5y * annual_probability * 1e5)]
  d[, old_rate := band_an / (5 * population) * 1e5]
  d[, `:=`(geo_level = spec$level, geo_id = spec$id, geography = spec$label)]
  d
}
plot_data <- rbindlist(lapply(seq_len(nrow(specs)), function(i) pool_geo(specs[i])))
if (any(!is.finite(plot_data$risk)) || any(plot_data$risk < 0)) stop("Invalid Figure 1 risks.")

# Full-domain totals must reproduce the ensemble pooled master inputs.
master_checks <- rbindlist(lapply(seq_len(nrow(specs)), function(i) {
  spec <- specs[i]
  rbindlist(lapply(ssp_set, function(s) {
    path <- file.path(batch_root, "geographies", paste0("ssp", s), spec$level, spec$id,
                      "03_master_table.csv")
    x <- fread(path)[year %in% figure_years & range %chin% ranges,
      .(master_an = sum(an)), by = .(ssp, branch, year_start = period_start(year))]
    y <- plot_data[geo_id == spec$id & ssp == s, .(figure_an = sum(band_an)),
                   by = .(ssp, branch, year_start)]
    merge(x, y, by = c("ssp", "branch", "year_start"))[
      , `:=`(geo_id = spec$id, absolute_difference = abs(master_an - figure_an))]
  }))
}))
if (max(master_checks$absolute_difference) > 1e-8) stop("Pooled attribution totals do not match master tables.")

# Exact source population versus the pipeline PCLM population, SSP3, one band
# in each ERF age group (65–69, 80–84, 85–89), so a scaling error in any group fails.
# The restored 2020 baseline has a slightly larger open-age PCLM approximation;
# preserve the existing 0.1% future-period guard and allow at most 0.3% at baseline.
check_bands <- data.table(age_band = c("65–69", "80–84", "85–89"),
                          lo = c(65L, 80L, 85L), hi = c(69L, 84L, 89L))
population_checks <- rbindlist(lapply(meta$city, function(city_id) {
  path <- file.path(batch_root, "ssp3", city_id, "demography", "00_demography_single_age.csv")
  single <- fread(path)[year %in% starts]
  rbindlist(lapply(seq_len(nrow(check_bands)), function(k) {
    cb <- check_bands[k]
    pclm <- single[age %between% c(cb$lo, cb$hi),
                   .(pclm_population = sum(pop)), by = .(city = geo_id, year_start = year)]
    exact <- bands[city == city_id & ssp == 3L & age_band == cb$age_band,
                   .(city, year_start, age_band, exact_population = population)]
    merge(exact, pclm, by = c("city", "year_start"))
  }))
}))
population_checks[, relative_difference_percent :=
                    100 * (exact_population - pclm_population) / pclm_population]
population_summary <- population_checks[, .(
  maximum_absolute_difference_percent = max(abs(relative_difference_percent))), by = .(year_start, age_band)]
# 85–89 sits next to the open age interval, where PCLM is least exact (0.18% in 2055).
population_summary[, maximum_allowed_percent := fifelse(year_start == 2020L | age_band == "85–89", 0.3, 0.1)]
print(population_summary)
if (any(population_summary$maximum_absolute_difference_percent >
        population_summary$maximum_allowed_percent))
  stop("Exact-band and PCLM population exceed the period-specific tolerance.")

# Required nonlinear pooling example.
ex_demo <- bands[ssp == 3L & year_start == 2095L & age_band == "85–89"]
ex_an <- allocated[ssp == 3L & year_start == 2095L & age_band == "85–89",
                   .(band_an = sum(band_an)), by = .(city, branch, range)]
ex_wide <- dcast(ex_an, city + range ~ branch, value.var = "band_an")
ex_climate <- ex_wide[, .(climate_adjustment = sum(with_cc - without_cc)), by = city]
ex_full <- ex_an[branch == "with_cc", .(band_an = sum(band_an)), by = city]
ex_city <- Reduce(function(x, y) merge(x, y, by = "city"),
                  list(ex_demo[, .(city, population, deaths_5y)], ex_climate, ex_full))
ex_city[, total_deaths_5y := deaths_5y + climate_adjustment]
ex_city[, city_risk := band_an / total_deaths_5y *
          (1 - exp(-total_deaths_5y / (5 * population))) * 1e5]
pooling_example <- data.table(
  pooled_risk = plot_data[geo_id == "EUROPE" & ssp == 3L & year_start == 2095L &
                            age_band == "85–89" & branch == "with_cc", sum(risk)],
  population_weighted_city_risk = weighted.mean(ex_city$city_risk, ex_city$population),
  unweighted_mean_city_risk = mean(ex_city$city_risk))
pooling_example[, `:=`(
  pooled_minus_population_weighted = pooled_risk - population_weighted_city_risk,
  pooled_minus_unweighted = pooled_risk - unweighted_mean_city_risk)]
print(pooling_example)
if (abs(pooling_example$pooled_minus_population_weighted) < 1e-12)
  stop("The pooling check did not demonstrate a nonlinear difference.")

fwrite(allocation_check, file.path(figure_root, "data", "figure1_allocation_checks.csv"))
fwrite(master_checks, file.path(figure_root, "data", "figure1_master_total_checks.csv"))
fwrite(population_checks, file.path(figure_root, "data", "figure1_population_checks.csv"))
fwrite(pooling_example, file.path(figure_root, "data", "figure1_pooling_example.csv"))

footnote <- paste(
  "Absolute risk is the annual probability of a temperature-attributable death among people alive at the start of the year, by 5-year age group; deaths at all non-optimal temperatures are included, not only those attributable to climate change.",
  sprintf("Heat ranges: moderate = MMT to historical (2000–2014) P%s; normal extreme = historical to projected P%s; extreme = above projected P%s.", heat_percentile, heat_percentile, heat_percentile),
  sprintf("Cold ranges: extreme = below historical P%s; moderate = historical P%s to MMT. Pale bars use the same colours as the upper bars.", cold_percentile, cold_percentile),
  sprintf("Projected P%s is the historical P%s plus the change in the calibrated GCM P%s over the %d preceding years. Without climate change, the normal extreme band is empty or nearly so.", heat_percentile, heat_percentile, heat_percentile, extreme_window_years),
  "95+ includes 100+. Central estimates, mean of 19 GCMs; no uncertainty intervals.",
  sep = "\n")

make_plot <- function(d) {
  label <- unique(d$geography)
  d <- copy(d)
  d[, `:=`(
    age_band = factor(age_band, levels = age_levels),
    scenario = factor(ssp_labels[as.character(ssp)], levels = ssp_labels[as.character(ssp_set)]),
    period = factor(period_labels[as.character(year_start)], levels = period_labels),
    range_stack = factor(range, levels = stack_order),
    legend_key = factor(
      paste(branch, range, sep = ":"),
      levels = c(paste("with_cc", ranges, sep = ":"),
                 paste("without_cc", ranges, sep = ":"))),
    direction = fifelse(range %chin% c("ExtrCold", "ModCold"), "cold", "heat"),
    y = as.numeric(factor(age_band, levels = age_levels)) + fifelse(branch == "with_cc", 0.16, -0.16))]
  setorder(d, scenario, period, branch, age_band, direction, range_stack)
  d[, `:=`(stack_end = cumsum(risk), stack_start = cumsum(risk) - risk),
    by = .(scenario, period, branch, age_band, direction)]

  round_up_500 <- function(x) 500 * ceiling(x / 500)
  limits_by_period <- d[, .(
    cold_limit = round_up_500(max(stack_end[direction == "cold"], na.rm = TRUE)),
    heat_limit = round_up_500(max(stack_end[direction == "heat"], na.rm = TRUE))
  ), by = year_start]

  legend_values <- c(
    setNames(range_colours[ranges], paste("with_cc", ranges, sep = ":")),
    setNames(grDevices::adjustcolor(range_colours[ranges], alpha.f = 0.32),
             paste("without_cc", ranges, sep = ":")))
  legend_labels <- c(
    paste0(range_labels[ranges], " (with CC)"),
    paste0(range_labels[ranges], " (without CC)"))

  make_period_panel <- function(period_start, panel_index) {
    pd <- copy(d[year_start == period_start])
    period_limits <- limits_by_period[year_start == period_start]
    cold_limit <- period_limits$cold_limit
    heat_limit <- period_limits$heat_limit
    pd[direction == "heat", `:=`(xmin = stack_start, xmax = stack_end)]
    pd[direction == "cold", `:=`(
      xmin = -stack_end,
      xmax = -stack_start)]

    bar_labels <- if (panel_index == 1L) {
      unique(pd[age_band == "95+", .(scenario, branch, y)])[
        , `:=`(x = -0.98 * cold_limit,
               text = fifelse(branch == "with_cc", "with climate change", "without climate change"))]
    } else {
      data.table(scenario = factor(), branch = character(), y = numeric(), x = numeric(), text = character())
    }
    sides <- unique(pd[, .(scenario)])
    sides <- rbind(
      sides[, .(scenario, x = -0.5 * cold_limit, y = 7.65, text = "Cold")],
      sides[, .(scenario, x = 0.5 * heat_limit, y = 7.65, text = "Heat")])

    heat_step <- if (heat_limit <= 500) 250 else 500
    cold_ticks <- seq(-cold_limit, 0, by = 500)
    heat_ticks <- seq(heat_step, heat_limit, by = heat_step)
    axis_breaks <- c(cold_ticks, heat_ticks)
    axis_labels <- format(c(abs(cold_ticks), heat_ticks), big.mark = ",", trim = TRUE)

    p <- ggplot(pd) +
      geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.135, ymax = y + 0.135,
                    fill = legend_key), colour = NA) +
      geom_vline(xintercept = 0, linewidth = 0.35, colour = "#333333") +
      geom_text(data = bar_labels, aes(x, y, label = text), inherit.aes = FALSE,
                hjust = 0, size = 2.15, colour = "#333333") +
      geom_text(data = sides, aes(x, y, label = text), inherit.aes = FALSE,
                fontface = "bold", size = 2.8, colour = "#333333") +
      facet_grid(scenario ~ ., switch = "y") +
      scale_x_continuous(
        limits = c(-cold_limit, heat_limit), breaks = axis_breaks, labels = axis_labels,
        expand = expansion(mult = 0)) +
      scale_y_continuous(
        breaks = seq_along(age_levels), labels = age_levels,
        limits = c(0.6, 7.9), expand = expansion(mult = 0)) +
      scale_fill_manual(
        values = legend_values, labels = legend_labels,
        breaks = names(legend_values), drop = FALSE, name = NULL) +
      guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
      labs(
        title = period_labels[as.character(period_start)],
        x = if (panel_index == 2L)
          "Annual risk of temperature-attributable death per 100,000 people (cold to the left; heat to the right)"
          else NULL,
        y = if (panel_index == 1L) "Age group" else NULL) +
      theme_minimal(base_size = 10.5) +
      theme(
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        strip.placement = "outside", strip.background = element_blank(),
        strip.text = element_text(face = "bold", colour = "black"),
        strip.text.y.left = if (panel_index == 1L)
          element_text(angle = 0, hjust = 1) else element_blank(),
        axis.text.y = if (panel_index == 1L) element_text() else element_blank(),
        axis.ticks.y = if (panel_index == 1L) element_line() else element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
        legend.position = "bottom", legend.box = "vertical",
        panel.spacing.y = unit(0.75, "lines"),
        plot.margin = margin(
          5.5,
          if (panel_index < length(starts)) 34 else 5.5,
          5.5,
          if (panel_index > 1L) 34 else 5.5))
    p
  }

  panels <- lapply(seq_along(starts), function(i) make_period_panel(starts[i], i))
  # Column widths follow each column's axis length (cold + heat), so one unit of
  # risk has the same length in every column and time slices compare directly.
  column_lengths <- limits_by_period[match(starts, year_start), cold_limit + heat_limit]
  p <- wrap_plots(panels, nrow = 1, widths = column_lengths, guides = "collect") &
    theme(legend.position = "bottom")

  list(
    plot = p,
    scales = limits_by_period[match(starts, year_start)])
}

message("[Figure 1] Rendering figures...")
figure_width <- 5 + 4.5 * length(starts)
for (i in seq_len(nrow(specs))) {
  spec <- specs[i]
  d <- plot_data[geo_id == spec$id]
  built <- make_plot(d)
  stem <- "figure01_absolute_risk"
  fpath <- function(filename) figure_file(figure_root, filename, spec$id)
  ggsave(fpath(paste0(stem, ".png")), built$plot, width = figure_width, height = 14, units = "in", dpi = 300)
  ggsave(fpath(paste0(stem, ".pdf")), built$plot, width = figure_width, height = 14, units = "in", device = cairo_pdf)
  d[, `:=`(scenario = ssp_labels[as.character(ssp)], period = period_labels[as.character(year_start)])]
  fwrite(d, fpath(paste0(stem, "_data.csv")))
  cat(spec$label, " scales:\n", sep = "")
  print(built$scales)
}

readme <- c(
  "# Paper figures and tables", "", "## Figure 1", "",
  paste("Figure 1 uses exact Wittgenstein five-year age bands at each period start.",
        "City population and deaths use separate Masselot calibration factors for each ERF age group (65-74, 75-84, 85+), as in Part 00.",
        "Each five-year death total is spread over 1,825 modelled days.",
        "Attributable deaths are averaged over 19 GCMs before cities are pooled and annual risk is calculated.",
        "The 65–69 and 70–74 bands use the 65–74 exposure-response function.",
        "The 75–79 and 80–84 bands use 75–84. The 85–89, 90–94 and 95+ bands use 85+."),
  "", paste("SSP2–4.5 includes 12 Swiss cities with within-age-band mortality-shape warnings; the maximum decline is 11.09%."),
  "", "## Extreme-temperature thresholds", "",
  paste(sprintf("This build uses historical P%s for extreme cold and historical/projected P%s for extreme heat, with a %d-year trailing window.", cold_percentile, heat_percentile, extreme_window_years),
        "The early Europe Version A maximum is set by Benidorm (ES044C), Spain.",
        "Clamp counts and annual shares are reported in the threshold data CSV files and the run console output.",
        "The figure does not include a clamp strip."))
writeLines(readme, file.path(figure_root, "README.md"), useBytes = TRUE)
message("Figure 1 complete. Outputs: ", figure_root)
