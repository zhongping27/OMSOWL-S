# Run after installing the msowl package.
library(msowl)

# Artificial example data: 60 patients, 120 intervals, three states.
# This is an interface example, not the manuscript simulation design.
dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))

# Data are checked automatically before fitting.
# One penalty and no bootstrap for a fast first run.
fit <- omsowl_s(
  ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", w = c(0, 1, 0), tau = 3, data = dat,
  aux = ~ Z1 + Z2, lambda = 0.1,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  state_space = c(1, 2, 3), absorbing_states = 3,
  SE = FALSE, verbose = FALSE
)

fit
fit$fit$beta_opt
fit$opt.lambda
predict(fit)

# Predictions need only baseline covariates, one row per patient.
newdata <- dat[!duplicated(dat$id), c("Z1", "Z2")]
predict(fit, newdata = newdata)
predict(fit, newdata = newdata, type = "link")

# Original interface remains available:
# fit <- msowl(
#   ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
#   id = "id", data = dat, aux = ~ Z1 + Z2, method = "omsowl-s",
#   lambda = c(0.01, 0.1, 1), SE = FALSE,
#   state_space = c(1, 2, 3), absorbing_states = 3
# )
# fit$CrossVal
# fit$Value_jack

# To compute the fixed-rule bootstrap summaries, set a seed, use SE = TRUE,
# set nboot (e.g., 100 for a pilot run), and optionally fixed.rules = TRUE.
# For final inference, choose nboot based on the required Monte Carlo precision.
