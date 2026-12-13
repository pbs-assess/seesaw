# Index standardization with a random walk year effect, a boundary-avoiding
# prior on the random walk SD, and IID spatiotemporal fields

library(sdmTMB)
library(ggplot2)

# for the sake of an example, let's assume this is a survey with
# alternating coverage
dat <- pcod
mesh <- make_mesh(dat, c("X", "Y"), cutoff = 10)

# Lognormal prior on the random walk SD (sigma_V) with its mode at target_sd.
# The lognormal mode is exp(meanlog - sdlog^2), so shift meanlog by sdlog^2.
# This is then a normal penalty on log(sigma_V) centred on log(target_sd),
# which keeps sigma_V away from zero.
target_sd <- 0.3
sdlog <- 0.5
sigma_V_prior <- lognormal_prior(log(target_sd) + sdlog^2, sdlog)
all_years <- seq(min(dat$year), max(dat$year))

fit <- sdmTMB(
  density ~ 1,
  data = dat,
  mesh = mesh,
  family = tweedie(),
  time = "year",
  spatial = "on",
  spatiotemporal = "iid",
  time_varying = ~ 1,
  time_varying_type = "rw0",
  priors = sdmTMBpriors(sigma_V = sigma_V_prior),
  silent = FALSE,
  extra_time = all_years
)
fit
sanity(fit)

grid <- replicate_df(qcs_grid, "year", seq(min(dat$year), max(dat$year)))
index <- get_index(fit, newdata = grid, area = 4, bias_correct = TRUE)

index$sampled <- index$year %in% unique(dat$year)
ggplot(index, aes(year, est, ymin = lwr, ymax = upr)) +
  geom_ribbon(alpha = 0.3) +
  geom_line() +
  geom_point(aes(shape = sampled)) +
  scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21)) +
  labs(x = "Year", y = "Biomass index", shape = "Sampled")
