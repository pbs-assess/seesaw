# Values cited in the manuscript text, as LaTeX macros in tables/values.tex.
# Use with \input{tables/values} in the preamble, then e.g. \medANorwayFactorYear.
#
# Each section recomputes what a paper figure shows, with the same filtering
# and summaries as its fig-*.R script. Macro names are letters only (LaTeX
# does not allow digits), built from the abbreviations below.

library(dplyr, warn.conflicts = FALSE)
library(tidyr)
library(purrr)
source(here::here("analysis/R/seesaw-metrics.R"))

model_abbrev <- c(
  "IID RF, factor(year)" = "FactorYear",
  "IID RF, RW year" = "RWYear",
  "RW RF, RW year" = "RWRFRWYear",
  "AR1 RF, RW year" = "ARRFRWYear",
  "RW RF" = "RWRF"
)
ref_model <- "IID RF, factor(year)"

# e.g., "atlantic cod" -> "AtlanticCod"
species_abbrev <- \(x) gsub("[^A-Za-z]", "", tools::toTitleCase(x))

fmt <- function(x, digits = 0) {
  x <- round(x, digits)
  x[x == 0] <- 0 # no "-0"
  formatC(x, format = "f", digits = digits, big.mark = ",")
}

# One row per macro
values <- \(name, value) tibble(name = name, value = value)

# Case studies -------------------------------------------------------------------
# As in fig-case-study-seesaw.R and fig-case-study-seesaw-bc-trawl-coverage.R:
# maximum seesaw amplitude A (%) across 10-year windows, per species x model

seesaw_window <- 10L
read_case_study <- \(name) readRDS(here::here("data-generated", paste0("case-study-", name, ".rds")))$indexes

case_studies <- list(
  GoaBc = read_case_study("goa-bc-trawl"),
  Norway = read_case_study("norway") |> filter(design == "all"),
  BcTrawl = read_case_study("bc-trawl"),
  BcLongline = read_case_study("bc-longline"),
  BcTrawlAll = read_case_study("bc-trawl-all")
)

max_A <- map(case_studies, \(out) {
  out |>
    arrange(species, model, year) |>
    summarise(A = max(moving_window(est, year, phase, window = seesaw_window)$A), .by = c(species, model))
}) |>
  bind_rows(.id = "case_study") |>
  mutate(model = model_abbrev[model])

case_A <- max_A |>
  summarise(med = median(A), mean = mean(A), min = min(A), max = max(A), .by = c(case_study, model))

# The four surveys in the main figure pooled (not the all-coverage BC trawl
# fits, which share species with the perfectly biennial ones)
pooled_A <- max_A |>
  filter(case_study != "BcTrawlAll") |>
  summarise(med = median(A), mean = mean(A), max = max(A), .by = model)

# Range of the per-survey medians, across the four surveys in the main figure
survey_med_range <- case_A |>
  filter(case_study != "BcTrawlAll") |>
  summarise(lo = min(med), hi = max(med), .by = model)

pooled_reduction <- pooled_A |>
  mutate(reduction = 100 * (1 - med / med[model == "FactorYear"])) |>
  filter(model != "FactorYear")

case_top_species <- max_A |>
  filter(model == "FactorYear") |>
  slice_max(A, n = 1, by = case_study)

case_values <- bind_rows(
  values(paste0("medA", case_A$case_study, case_A$model), fmt(case_A$med)),
  values(paste0("meanA", case_A$case_study, case_A$model), fmt(case_A$mean)),
  values(paste0("minA", case_A$case_study, case_A$model), fmt(case_A$min)),
  values(paste0("maxA", case_A$case_study, case_A$model), fmt(case_A$max)),
  values(paste0("medAAll", pooled_A$model), fmt(pooled_A$med)),
  values(paste0("meanAAll", pooled_A$model), fmt(pooled_A$mean)),
  values(paste0("maxAAll", pooled_A$model), fmt(pooled_A$max)),
  # A as a fold difference between the alternating years
  values(paste0("maxFoldAll", pooled_A$model), fmt(1 + pooled_A$max / 100, 1)),
  # % lower median A than factor(year)
  values(paste0("medAMinSurvey", survey_med_range$model), fmt(survey_med_range$lo)),
  values(paste0("medAMaxSurvey", survey_med_range$model), fmt(survey_med_range$hi)),
  values(paste0("medAReductionAll", pooled_reduction$model), fmt(pooled_reduction$reduction)),
  values(paste0("maxASpecies", case_top_species$case_study), tools::toTitleCase(case_top_species$species)),
  max_A |>
    filter(model == "FactorYear") |>
    count(case_study) |>
    with(values(paste0("nSpp", case_study), as.character(n)))
)

# Gradient mechanism -------------------------------------------------------------
# As in fig-gradient-mechanism.R: signed seesaw error (%) across the
# north:south density contrast, sigma_O = 1, and the example replicate

source(here::here("analysis/R/gradient-sim.R")) # loads sdmTMB for predict()

grad_sigma_O <- 1
delta_abbrev <- c("0" = "Zero", "0.5" = "Half", "1" = "One", "2" = "Two")

grid_metrics <- gradient_grid_metrics(readRDS(here::here("data-generated/gradient-grid.rds")), window = 8L)
grid_cells <- grid_metrics$by_cell |>
  filter(sigma_O == grad_sigma_O) |>
  mutate(suffix = paste0(model_abbrev[model], "Delta", delta_abbrev[as.character(delta)]))

example_rep <- grid_metrics$by_seed |>
  filter(delta == 2, sigma_O == grad_sigma_O, seed == 1)

# North:south fold difference in the mean spatial effect of the example's true
# and estimated fields (the step at the region border in panels a and b)
example <- readRDS(here::here("data-generated/gradient-example.rds"))
g1 <- gradient_grid[gradient_grid$year == 1L, ]
example_steps <- bind_rows(
  example$s |> filter(year == 1L) |> transmute(field = "Truth", Y, omega = eta - epsilon_st),
  imap_dfr(example$fits, \(f, m) {
    transmute(predict(f, newdata = g1), field = model_abbrev[m], Y, omega = omega_s)
  })
) |>
  summarise(
    ratio = exp(mean(omega[Y >= region_cutoff]) - mean(omega[Y < region_cutoff])),
    .by = field
  )

gradient_values <- bind_rows(
  values(paste0("gradRatioDelta", delta_abbrev), fmt(exp(as.numeric(names(delta_abbrev))), 1)),
  values(paste0("gradSeesaw", grid_cells$suffix), fmt(grid_cells$seesaw_med)),
  values(paste0("gradSeesawLo", grid_cells$suffix), fmt(grid_cells$seesaw_lo)),
  values(paste0("gradSeesawHi", grid_cells$suffix), fmt(grid_cells$seesaw_hi)),
  values(paste0("gradExampleSeesaw", model_abbrev[example_rep$model]), fmt(example_rep$seesaw_error)),
  values(paste0("gradExampleRatio", example_steps$field), fmt(example_steps$ratio, 1)),
  values("gradNSeeds", as.character(max(grid_cells$n)))
)

# Self-tests ---------------------------------------------------------------------
# As in fig-self-tests.R: species summarised across replicates (median for
# seesaw error and year-to-year SD, mean otherwise), then the median across
# species (the crossbars)

metric_abbrev <- c(
  seesaw_abs_error = "Seesaw", rmse_ratio = "RMSE", coverage_50 = "Coverage", variability = "SD"
)

# Seesaw error is in %; the rest are ratios or proportions
fmt_metric <- \(x, metric) if_else(metric == "seesaw_abs_error", fmt(x), fmt(x, 2))

summary_median_metrics <- c("seesaw_abs_error", "variability") # as in plotting.R

species_summary <- function(rep_metrics, groups) {
  rep_metrics |>
    pivot_longer(names(metric_abbrev), names_to = "metric") |>
    drop_na(value) |>
    summarise(
      value = if (first(metric) %in% summary_median_metrics) median(value) else mean(value),
      .by = all_of(c("species", groups, "metric"))
    )
}

# Range across species of the replicates kept by common_replicates()
rep_range_values <- function(indexes, prefix) {
  n <- summarise(indexes, n = n_distinct(rep), .by = species)$n
  values(paste0(prefix, "NReps", c("Min", "Max")), as.character(range(n)))
}

self_test_values <- function(file, prefix, window) {
  results <- readRDS(here::here("data-generated", file))
  fit_status <- filter(results$fit_status, design %in% c("full", "alternating"))
  indexes <- results$indexes |>
    semi_join(fit_status, by = c("design", "model")) |>
    common_replicates(fit_status)
  rep_metrics <- self_test_rep_metrics(indexes, window) |>
    mutate(model = if_else(design == "full", "Full", model_abbrev[model]))
  crossbars <- species_summary(rep_metrics, "model") |>
    summarise(value = median(value), .by = c(model, metric))
  sign_agreement <- indexes |>
    filter(design == "alternating", model == ref_model) |>
    arrange(species, rep, year) |>
    summarise(agree = window_sign_agreement(est, true_est, year, phase, window), .by = c(species, rep))
  values <- bind_rows(
    values(paste0(prefix, crossbars$model, metric_abbrev[crossbars$metric]), fmt_metric(crossbars$value, crossbars$metric)),
    values(paste0(prefix, "NSpp"), as.character(n_distinct(indexes$species))),
    values(paste0(prefix, "NReps"), as.character(n_distinct(indexes$rep))),
    rep_range_values(indexes, prefix),
    # the seesaw error of an index with no seesaw at all (dotted line)
    values(paste0(prefix, "SeesawFloor"), fmt(no_seesaw_error(indexes, window)))
  )
  list(values = values, crossbars = crossbars, sign_agreement = mean(sign_agreement$agree))
}

self_tests <- list(
  Qcs = self_test_values("self-test-qcs-hs.rds", "selfQcs", window = 8L),
  Nwfsc = self_test_values("self-test-nwfsc.rds", "selfNwfsc", window = 10L)
)
self_crossbars <- map(self_tests, "crossbars") |>
  bind_rows(.id = "self_test")

# Ranges across both self-tests (and across models, for a group of models) so
# the text can cite "a--b" without depending on which self-test is which end.
# Year-to-year SD also as a % reduction (below 1) or increase (above 1).
range_values <- function(crossbars, stem) {
  ranges <- crossbars |>
    summarise(lo = min(value), hi = max(value), .by = metric)
  sd_range <- filter(ranges, metric == "variability")
  sd_pct <- if (sd_range$hi < 1) {
    values(paste0(stem, "SDReduction", c("Lo", "Hi")), fmt(100 * (1 - c(sd_range$hi, sd_range$lo))))
  } else if (sd_range$lo > 1) {
    values(paste0(stem, "SDIncrease", c("Lo", "Hi")), fmt(100 * (c(sd_range$lo, sd_range$hi) - 1)))
  }
  bind_rows(
    values(paste0(stem, metric_abbrev[ranges$metric], "Lo"), fmt_metric(ranges$lo, ranges$metric)),
    values(paste0(stem, metric_abbrev[ranges$metric], "Hi"), fmt_metric(ranges$hi, ranges$metric)),
    sd_pct
  )
}

# % of windows where the factor(year) seesaw error under alternating coverage
# has the same sign as its mean across windows, averaged over replicates
sign_agreement <- 100 * map_dbl(self_tests, "sign_agreement")

self_values <- bind_rows(
  bind_rows(map(self_tests, "values")),
  values(paste0("self", names(sign_agreement), "SignAgree"), fmt(sign_agreement)),
  values(paste0("selfSignAgree", c("Lo", "Hi")), fmt(range(sign_agreement))),
  map(unique(self_crossbars$model), \(m) range_values(filter(self_crossbars, model == m), paste0("self", m))),
  # RW year with an IID or AR1 field, which perform alike
  range_values(filter(self_crossbars, model %in% c("RWYear", "ARRFRWYear")), "selfRWYearIIDAR")
)

# Sampling designs ---------------------------------------------------------------
# As in fig-sampling-designs.R: QCS + HS self-test, two year models

design_abbrev <- c(
  full = "Full", sparse = "Sparse", overlap25 = "OverlapTwentyFive",
  overlap10 = "OverlapTen", alternating = "Alternating"
)
design_models <- c("IID RF, factor(year)", "IID RF, RW year")

design_results <- readRDS(here::here("data-generated/self-test-qcs-hs.rds"))
design_status <- filter(design_results$fit_status, model %in% design_models)
design_indexes <- design_results$indexes |>
  semi_join(design_status, by = c("design", "model")) |>
  common_replicates(design_status)

design_crossbars <- self_test_rep_metrics(design_indexes, window = 8L) |>
  mutate(
    # the full-data fit is factor(year) only
    model = if_else(design == "full", "", model_abbrev[model]),
    design = design_abbrev[design]
  ) |>
  species_summary(c("design", "model")) |>
  filter(metric != "coverage_50") |>
  summarise(value = median(value), .by = c(design, model, metric))

design_value <- \(design, model, metric) {
  design_crossbars$value[design_crossbars$design == design &
    design_crossbars$model == model & design_crossbars$metric == metric]
}

# Alternating coverage with RW year vs. a sparse full-coverage survey of the
# same effort with the standard model, which needs no fix
alt_rw_rmse <- design_value("Alternating", "RWYear", "rmse_ratio")
sparse_rmse <- design_value("Sparse", "FactorYear", "rmse_ratio")
alt_rw_sd <- design_value("Alternating", "RWYear", "variability")

design_values <- bind_rows(
  values(
    paste0("design", design_crossbars$design, design_crossbars$model, metric_abbrev[design_crossbars$metric]),
    fmt_metric(design_crossbars$value, design_crossbars$metric)
  ),
  values("designAltRWYearVsSparseRMSEIncrease", fmt(100 * (alt_rw_rmse / sparse_rmse - 1))),
  values("designAltRWYearSDReduction", fmt(100 * (1 - alt_rw_sd))),
  rep_range_values(design_indexes, "design")
)

# Norway full coverage -----------------------------------------------------------
# As in fig-norway-full-coverage.R: max A with the 2024-2026 full-coverage
# years ("Full") vs. as if the alternation had continued ("Alt")

norway_models <- c("IID RF, factor(year)", "IID RF, RW year")
norway_data <- c(alternating = "Alt", all = "Full")
norway_ts_species <- c("pollack", "atlantic cod", "saithe")

norway_A <- readRDS(here::here("data-generated/case-study-norway.rds"))$indexes |>
  filter(model %in% norway_models) |>
  filter(n_distinct(design, model) == length(norway_data) * length(norway_models), .by = species) |>
  arrange(year) |>
  summarise(
    A = max(moving_window(est, year, phase, window = seesaw_window)$A),
    .by = c(species, model, design)
  ) |>
  mutate(model = model_abbrev[model], data = norway_data[design])

norway_med <- summarise(norway_A, med = median(A), .by = c(model, data))
norway_change <- norway_A |>
  select(species, model, data, A) |>
  pivot_wider(names_from = data, values_from = A) |>
  summarise(n_reduced = sum(Full < Alt), .by = model)
norway_ts <- filter(norway_A, tolower(species) %in% norway_ts_species)

# North:south ratio of the subarea indexes, geometric mean over the
# full-coverage years (the only years both were sampled)
norway_ratio <- readRDS(here::here("data-generated/norway-subarea.rds")) |>
  filter(year >= 2024) |>
  select(species, subarea, year, log_est) |>
  pivot_wider(names_from = subarea, values_from = log_est) |>
  summarise(ratio = exp(mean(North - South)), .by = species)

norway_values <- bind_rows(
  values(paste0("norwayMedA", norway_med$model, norway_med$data), fmt(norway_med$med)),
  values(paste0("norwayNReduced", norway_change$model), as.character(norway_change$n_reduced)),
  values("norwayNSpp", as.character(n_distinct(norway_A$species))),
  values(
    paste0("norwayA", species_abbrev(norway_ts$species), norway_ts$model, norway_ts$data),
    fmt(norway_ts$A)
  ),
  values(paste0("norwayNSRatio", species_abbrev(norway_ratio$species)), fmt(norway_ratio$ratio, 1))
)

# Timing -------------------------------------------------------------------------
# As in fig-timing.R (alternating design), but total wall time (fitting + index
# calculation). Each species' median time is divided by that of IID RF, RW year,
# then the median taken across species in each self-test.

timing_files <- c(Qcs = "self-test-qcs-hs.rds", Nwfsc = "self-test-nwfsc.rds")

time_ratios <- imap(timing_files, \(file, self_test) {
  readRDS(here::here("data-generated", file))$indexes |>
    filter(design == "alternating") |>
    distinct(species, rep, model, fit_time, index_time) |>
    summarise(seconds = median(fit_time + index_time, na.rm = TRUE), .by = c(species, model)) |>
    mutate(ratio = seconds / seconds[model == "IID RF, RW year"], .by = species) |>
    summarise(ratio = median(ratio), .by = model) |>
    mutate(self_test = self_test)
}) |>
  bind_rows()

# Ranges across self-tests (and across models, for the models with RW or AR1 fields)
time_range <- \(ratios, stem) {
  values(paste0(stem, c("Lo", "Hi")), fmt(range(ratios$ratio), 1))
}

timing_values <- bind_rows(
  time_range(filter(time_ratios, model == "IID RF, factor(year)"), "timeFactorYear"),
  time_range(filter(time_ratios, model %in% c("RW RF", "RW RF, RW year", "AR1 RF, RW year")), "timeRWARFields")
)

# Write --------------------------------------------------------------------------

all_values <- bind_rows(
  "Case studies (max seesaw amplitude A, %)" = case_values,
  "Gradient mechanism" = gradient_values,
  "Self-tests (median across species)" = self_values,
  "Sampling designs, QCS + HS self-test (median across species)" = design_values,
  "Norway full coverage" = norway_values,
  "Timing (times as long as IID RF, RW year, median across species)" = timing_values,
  .id = "section"
)

bad_names <- all_values$name[!grepl("^[A-Za-z]+$", all_values$name) | duplicated(all_values$name)]
if (length(bad_names) > 0) cli::cli_abort("Bad or duplicated macro names: {bad_names}")

tex <- all_values |>
  mutate(line = paste0("\\newcommand{\\", name, "}{", value, "}")) |>
  summarise(lines = list(c(paste("%", first(section)), line, "")), .by = section) |>
  pull(lines) |>
  unlist()

dir.create(here::here("tables"), showWarnings = FALSE)
writeLines(c("% Written by analysis/tab-values.R; do not edit by hand", "", tex), here::here("tables/values.tex"))
