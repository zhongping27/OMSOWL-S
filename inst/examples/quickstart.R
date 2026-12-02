library(msowl)

# Artificial multistate histories: 60 patients, three states.
dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))

# MSOWL: raw value
fit_msowl <- msowl(
  ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", data = dat,
  w = c(0, 1, 0), tau = 3,
  state_space = c(1, 2, 3), absorbing_states = 3,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  lambda = 0.1, method = "msowl",
  SE = FALSE, verbose = FALSE
)
print(fit_msowl)
fit_msowl$Value

# OMSOWL: raw value
fit_omsowl <- omsowl(
  ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", data = dat,
  w = c(0, 1, 0), tau = 3,
  aux = ~ Z1 + Z2,
  state_space = c(1, 2, 3), absorbing_states = 3,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  lambda = 0.1,
  SE = FALSE, verbose = FALSE
)
print(fit_omsowl)
fit_omsowl$Value

# OMSOWL-s: stabilized value
fit_omsowl_s <- omsowl_s(
  ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", data = dat,
  w = c(0, 1, 0), tau = 3,
  aux = ~ Z1 + Z2,
  state_space = c(1, 2, 3), absorbing_states = 3,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  lambda = 0.1,
  SE = FALSE, verbose = FALSE
)
print(fit_omsowl_s)
fit_omsowl_s$Value

# Treatment recommendations and decision scores for new patients.
newdata <- dat[!duplicated(dat$id), c("Z1", "Z2")]
predict(fit_omsowl_s, newdata = newdata)
predict(fit_omsowl_s, newdata = newdata, type = "link")

fit_omsowl_s$fit$beta_opt
fit_omsowl_s$opt.lambda
