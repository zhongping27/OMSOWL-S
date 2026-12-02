# msowl

`msowl` estimates linear individualized treatment rules from right-censored
multistate histories. The outcome is cumulative state utility up to a
specified follow-up horizon `tau`, with state utilities supplied through `w`.

| Method | Function | Treatment probability | Reported value |
| --- | --- | --- | --- |
| MSOWL | `msowl()` | Marginal treatment probability | Raw value |
| OMSOWL | `omsowl()` | Logistic propensity model | Raw value |
| OMSOWL-s | `omsowl_s()` | Logistic propensity model | Stabilized value |

Raw value is an inverse-probability-weighted estimate accounting for treatment
assignment and censoring. OMSOWL-s divides the raw estimate by a multistate
stabilization factor. The same value definition is used for estimation,
penalty selection, and bootstrap summaries within each method.

## Installation

```r
install.packages("remotes")
remotes::install_github("zhongping27/OMSOWL-S")
library(msowl)
```

## Data

Each row describes one interval of a patient's multistate history.

| Variable | Description |
| --- | --- |
| `id` | Patient identifier. |
| `t1`, `t2` | Interval start and end times, with `0 <= t1 < t2`. |
| `s1`, `s2` | Numeric state labels at the start and end of the interval. |
| `A` | Treatment, coded as `-1` or `1`. |
| `Z1`, `Z2` | Baseline predictors. |

Each patient starts at time zero. Consecutive intervals must have matching
times and states. Treatment and baseline predictors are constant within a
patient. An absorbing state appears only as the final `s2`, without a further
interval in that state. A final interval with `s1 == s2` and `t2 < tau`
denotes right censoring.

`state_space` defines the states and their order in `w`. For example,
`state_space = c(1, 2, 3)` and `w = c(0, 1, 0)` measure time spent in state 2.
Required inputs are checked when fitting; missing values in those inputs
are not allowed.

## Examples

The package includes artificial data with 60 patients and three states.

```r
library(msowl)
dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))
```

### MSOWL

```r
fit_msowl <- msowl(
  ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", data = dat,
  w = c(0, 1, 0), tau = 3,
  state_space = c(1, 2, 3), absorbing_states = 3,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  lambda = 0.1, method = "msowl",
  SE = FALSE, verbose = FALSE
)

fit_msowl
fit_msowl$Value  # Raw value
```

### OMSOWL

```r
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

fit_omsowl
fit_omsowl$Value  # Raw value
```

### OMSOWL-s

```r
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

fit_omsowl_s
fit_omsowl_s$Value  # Stabilized value
```

`aux` specifies the propensity model for OMSOWL and OMSOWL-s.
`censoring_formula` specifies the censoring Cox model; its treatment variable
is named `a`, corresponding to the treatment supplied to `ms()`. All three
examples use the same censoring model.

### Predictions and model results

```r
newdata <- dat[!duplicated(dat$id), c("Z1", "Z2")]

predict(fit_omsowl_s, newdata = newdata)                 # Treatment: -1 or 1
predict(fit_omsowl_s, newdata = newdata, type = "link")  # Decision score

fit_omsowl_s$fit$beta_opt  # Decision-rule coefficients
fit_omsowl_s$opt.lambda   # Selected penalty
```

Supply a vector of positive `lambda` values for leave-one-out penalty
selection. The SVM is refitted for each omitted patient, using propensity
and censoring weights estimated from the full sample.

Set `SE = TRUE` and specify `nboot` for subject-level bootstrap standard
errors and confidence intervals. The bootstrap refits propensity and
censoring models while holding the learned rule fixed. Set
`fixed.rules = TRUE` to also evaluate the two constant-treatment rules.
Reported values evaluate the rule on the training sample.

## Documentation

```r
?msowl
?omsowl
?omsowl_s
?ms
help("predict.msowl", package = "msowl")
```

Maintainer: Zhongping He (<zh8@iu.edu>).
