# Coverage is left out: with this many designs it is cluttered and
# uninformative.

library(dplyr)
source(here::here("analysis/R/seesaw-metrics.R"))
source(here::here("analysis/R/plotting.R"))

year_models <- c("factor year" = "IID RF, factor(year)", "RW year" = "IID RF, RW year")
design_labels <- c(
  full = "Full data", sparse = "Full coverage (sparse)", overlap25 = "Alternating, 25% overlap",
  overlap10 = "Alternating, 10% overlap", alternating = "Alternating"
)

# window: survey occasions, as in the self-test figure
plot_sampling_designs <- function(file, window) {
  results <- readRDS(here::here("data-generated", file))
  fit_status <- filter(results$fit_status, model %in% year_models)
  indexes <- results$indexes |>
    semi_join(fit_status, by = c("design", "model")) |>
    common_replicates(fit_status)

  rep_metrics <- self_test_rep_metrics(indexes, window)
  year_model_rows <- \(model) factor(names(year_models)[match(model, year_models)], levels = names(year_models))
  # the NWFSC self-test has no overlap designs
  present_labels <- design_labels[names(design_labels) %in% rep_metrics$design]
  rep_metrics <- bind_rows(
    filter(rep_metrics, design != "full"),
    # the full-data fit (IID RF, factor(year)) in both rows
    expand_grid(filter(rep_metrics, design == "full") |> select(-model), model = year_models)
  ) |>
    mutate(
      year_model = year_model_rows(model),
      design = factor(design_labels[design], levels = present_labels)
    )

  plot_metric_summary(
    rep_metrics, c("seesaw_abs_error", "rmse_ratio", "variability"),
    y = "design", row = "year_model", connect = TRUE,
    floor = no_seesaw_error(indexes, window)
  )
}

g <- plot_sampling_designs("self-test-qcs-hs.rds", window = 8L)
ggsave(here::here("figs/sampling-designs.pdf"), g, width = 8.1, height = 4.5)

g <- plot_sampling_designs("self-test-nwfsc.rds", window = 10L)
ggsave(here::here("figs/sampling-designs-nwfsc.pdf"), g, width = 8.1, height = 3.6)
