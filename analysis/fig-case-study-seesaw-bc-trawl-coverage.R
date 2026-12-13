# Supplement to fig-case-study-seesaw.R: the BC trawl panel for the perfectly
# biennial data vs. the data with all coverage kept.

library(dplyr)
library(patchwork)
source(here::here("analysis/R/seesaw-metrics.R"))
source(here::here("analysis/R/plotting.R"))

seesaw_window <- 10L # calendar years
n_top <- 8L
ref_model <- "IID RF, factor(year)"
spark_models <- c(ref_model, "IID RF, RW year")

read_case_study <- \(name) readRDS(here::here("data-generated", paste0("case-study-", name, ".rds")))$indexes

case_studies <- list(
  "BC trawl: perfectly biennial" = read_case_study("bc-trawl"),
  "BC trawl: all coverage" = read_case_study("bc-trawl-all")
)

max_A <- map(case_studies, \(out) {
  out |>
    arrange(species, model, year) |>
    summarise(A = max(moving_window(est, year, phase, window = seesaw_window)$A), .by = c(species, model))
})

# Joint top species: alternate down each row's ranking (reference model) until
# n_top distinct species, so both rows highlight the same species, then order
# them by the first row's ranking
ranked_species <- map(max_A, \(d) {
  d |>
    filter(model == ref_model) |>
    arrange(desc(A)) |>
    pull(species)
})

# Rankings can differ in length (a failed fit drops a species), so interleave
# by rank rather than with rbind()
rank_in_row <- unlist(map(ranked_species, seq_along))
joint_top <- unique(unlist(ranked_species)[order(rank_in_row)]) |>
  head(n_top)

# Display order follows panel a
top_stocks <- intersect(ranked_species[[1]], joint_top)

stock_colours <- set_names(unname(palette.colors(n_top, palette = "Dark 2")), top_stocks)

model_order <- bind_rows(max_A) |>
  summarise(A = mean(A), .by = model) |>
  arrange(A) |>
  pull(model)

max_A_all <- max(bind_rows(max_A)$A)

plot_A_panel <- function(d, title, tag, show_x_title) {
  plot_A_moving_window(d, seesaw_window, top_stocks, stock_colours) +
    # Shared limits so the two rows are directly comparable
    scale_y_sqrt(
      limits = c(0, max_A_all), breaks = c(0, 2, 10, 25, 50, 100, 200, 400),
      expand = expansion(mult = c(0, 0.05))
    ) +
    scale_x_discrete(limits = model_order, labels = model_label) +
    labs(title = title, tag = tag) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = rel(1)),
      axis.title.x = if (show_x_title) element_text() else element_blank()
    )
}

# Model headers are drawn above the top panel rather than as strips, which
# patchwork would align by pushing down the A panel
plot_sparklines <- function(out, d_A, show_header) {
  dat <- out |>
    filter(species %in% top_stocks, model %in% spark_models) |>
    mutate(log_est = log(est) - mean(log(est)), .by = c(species, model)) |>
    mutate(
      species = factor(species, levels = top_stocks),
      model = factor(model, levels = spark_models)
    )
  labs_A <- d_A |>
    filter(species %in% top_stocks, model %in% spark_models) |>
    left_join(
      dat |> slice_max(year, n = 1, by = c(species, model)) |> select(species, model, year, log_est) |>
        mutate(across(c(species, model), as.character)),
      by = c("species", "model")
    ) |>
    mutate(
      species = factor(species, levels = top_stocks),
      model = factor(model, levels = spark_models),
      label = paste0(round(A), "%")
    )
  headers <- tibble(
    species = factor(top_stocks[1], levels = top_stocks),
    model = factor(spark_models, levels = spark_models),
    year = mean(range(dat$year)),
    label = model_label(spark_models)
  )

  ggplot(dat, aes(year, log_est, colour = species)) +
    geom_line() +
    geom_text(aes(label = label), data = labs_A, hjust = -0.15, size = 2.5, colour = "grey40") +
    geom_text(
      aes(label = label), data = if (show_header) headers else headers[0, ],
      y = Inf, vjust = -0.6, size = 2.8, colour = "grey20"
    ) +
    facet_grid(
      species ~ model,
      scales = "free_y", switch = "y",
      labeller = labeller(species = \(x) tools::toTitleCase(x))
    ) +
    scale_colour_manual(values = stock_colours, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.22))) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(
      strip.text.y.left = element_text(angle = 0, hjust = 1, size = rel(0.85)),
      strip.text.x = element_blank(),
      panel.spacing.y = unit(2, "pt"),
      panel.spacing.x = unit(6, "pt"),
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    )
}

panels <- imap(names(case_studies), \(cs, i) {
  list(
    plot_A_panel(max_A[[cs]], cs, letters[i], show_x_title = i == length(case_studies)),
    plot_sparklines(case_studies[[cs]], max_A[[cs]], show_header = i == 1L)
  )
}) |>
  list_flatten()

g <- wrap_plots(panels, ncol = 2, widths = c(1.5, 1))
ggsave(here::here("figs/case-study-seesaw-bc-trawl-coverage.pdf"), g, width = 7.5, height = 7.5, device = cairo_pdf)
