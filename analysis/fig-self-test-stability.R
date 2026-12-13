library(dplyr)
library(patchwork)
source(here::here("analysis/R/seesaw-metrics.R"))
source(here::here("analysis/R/plotting.R"))

metrics <- c("seesaw_abs_error", "rmse_ratio", "coverage_50", "variability")

# Species summaries (the points in the self-test figure) recalculated as
# replicates are added in order
plot_stability <- function(file, window) {
  results <- readRDS(here::here("data-generated", file))
  fit_status <- filter(results$fit_status, design %in% c("full", "alternating"))
  indexes <- results$indexes |>
    semi_join(fit_status, by = c("design", "model")) |>
    common_replicates(fit_status)
  rep_metrics <- self_test_rep_metrics(indexes, window) |>
    mutate(model = model_label(if_else(design == "full", paste0(model, " (full data)"), model)))
  model_order <- rep_metrics |>
    summarise(rmse = mean(rmse), .by = c(species, model)) |>
    summarise(rmse = mean(rmse), .by = model) |>
    arrange(rmse) |>
    pull(model)

  cumulative <- rep_metrics |>
    select(species, model, rep, all_of(metrics)) |>
    pivot_longer(all_of(metrics), names_to = "metric") |>
    drop_na(value) |>
    arrange(species, model, metric, rep) |>
    mutate(
      n_reps = row_number(),
      value = if (first(metric) %in% summary_median_metrics) {
        map_dbl(n_reps, \(k) median(value[seq_len(k)]))
      } else {
        cumsum(value) / n_reps
      },
      .by = c(species, model, metric)
    ) |>
    mutate(
      model = factor(model, levels = model_order),
      metric = factor(metric, levels = metrics, labels = summary_metric_labels[metrics])
    )

  # Median across species, as the crossbars in the self-test figure. Species
  # with fewer successful replicates carry their final value forward so the
  # line doesn't jump when they run out.
  overall <- cumulative |>
    complete(n_reps, nesting(species, model, metric)) |>
    arrange(species, model, metric, n_reps) |>
    fill(value, .by = c(species, model, metric)) |>
    summarise(value = median(value, na.rm = TRUE), .by = c(model, metric, n_reps))

  ggplot(cumulative, aes(n_reps, value, colour = species)) +
    geom_line() +
    geom_line(data = overall, colour = "black") +
    facet_grid(metric ~ model, scales = "free_y", switch = "y", labeller = labeller(model = label_wrap_gen(14), metric = label_wrap_gen(16))) +
    ggh4x::facetted_pos_scales(y = list(metric == summary_metric_labels[["variability"]] ~ scale_y_log10())) +
    scale_colour_brewer(palette = "Paired", labels = tools::toTitleCase) +
    labs(x = "Number of replicates", y = NULL, colour = NULL) +
    theme(
      strip.placement = "outside",
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.3, "cm")
    )
}

p_qcs <- plot_stability("self-test-qcs-hs.rds", window = 8L) +
  ggtitle("BC QCS–HS alternating")
p_nwfsc <- plot_stability("self-test-nwfsc.rds", window = 10L) +
  ggtitle("NWFSC north–south alternating")

g <- (p_qcs / p_nwfsc) +
  plot_annotation(tag_levels = "a")
ggsave(here::here("figs/self-test-stability.pdf"), g, width = 9.9, height = 11)
