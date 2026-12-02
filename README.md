# msowl: multistate outcome-weighted learning

An initial R package built from `msowl_1122.R`, for linear multistate
outcome-weighted learning. The original `msowl(..., method = ...)` interface
and result fields are retained. `omsowl()` and `omsowl_s()` provide convenient
additional fitting interfaces. Every fit checks its input data automatically.

## Install from GitHub

After the package source is uploaded to
[zhongping27/OMSOWL-S](https://github.com/zhongping27/OMSOWL-S), install it with:

```r
install.packages("remotes")
remotes::install_github("zhongping27/OMSOWL-S", upgrade = "never")
library(msowl)
```

The GitHub repository is named `OMSOWL-S`; the R package is named `msowl`.
The current source copy is awaiting a license decision; see `LICENSE`.

## Install the supplied source package

Run these commands in R. In the file dialog, select `msowl_0.2.0.tar.gz`.

```r
install.packages(c("survival", "WeightSVM"))
install.packages(file.choose(), repos = NULL, type = "source")
library(msowl)
```

The source-project ZIP is for editing the package. It is not a Windows binary
package to install with `type = "win.binary"`. Ordinary users do not need
`devtools` or `roxygen2` to install the supplied `.tar.gz` file.

## Public interface

| Function | Purpose |
| --- | --- |
| `ms()` | Construct the interval-format multistate response. |
| `msowl()` | Original entry point; supports all three `method` values. |
| `omsowl()` | Fit OMSOWL with conditional propensity scores. |
| `omsowl_s()` | Fit stabilized OMSOWL (OMSOWL-s). |
| `predict()` | Return treatment labels or linear decision scores. |
| `print()` | Display a fitted result. |

The SVM solver and censoring-integral helpers are internal. No kernel-selection
option is exposed; this version fits linear rules.

## Run a small example

The included data are artificial: 60 patients, 120 intervals, and three states.
They demonstrate the interface and are not the manuscript simulation design.

```r
dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))

# Input data are checked automatically before fitting.
fit <- omsowl_s(
  ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", w = c(0, 1, 0), tau = 3, data = dat,
  aux = ~ Z1 + Z2, lambda = 0.1, SE = FALSE,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  state_space = c(1, 2, 3), absorbing_states = 3,
  verbose = FALSE
)

fit
fit$fit$beta_opt
fit$opt.lambda
fit$Value
predict(fit)

newdata <- dat[!duplicated(dat$id), c("Z1", "Z2")]
predict(fit, newdata = newdata)
predict(fit, newdata = newdata, type = "link")
```

Use a vector such as `lambda = c(0.01, 0.1, 1)` to tune the penalty. This
performs a leave-one-out SVM fit for every patient and penalty; start with a
short grid. `SE = FALSE` skips bootstrap evaluation. The original default
remains `SE = TRUE, nboot = 100`.

To run the complete short example after installation:

```r
source(system.file("examples", "quickstart.R", package = "msowl"))
```

## Keep the original call

```r
fit <- msowl(
  ms(t1 = t1, t2 = t2, s1 = s1, s2 = s2, a = A) ~ Z1 + Z2,
  id = "id", data = dat, aux = ~ Z1 + Z2,
  method = "omsowl-s", w = c(0, 1, 0), tau = 3,
  lambda = 0.1, SE = FALSE,
  state_space = c(1, 2, 3), absorbing_states = 3
)
```

`method = "msowl"`, `"omsowl"`, or `"omsowl-s"` selects the method. Omitting
`method` keeps the original behavior: `aux = NULL` selects MSOWL; supplying
`aux` selects OMSOWL. MSOWL ignores `aux`.

For `omsowl()` and `omsowl_s()`, do not also pass `method`: the wrapper fixes it.

## Data format

| Column | Meaning |
| --- | --- |
| `id` | Patient identifier, repeated across that patient's intervals. |
| `t1`, `t2` | Start and end times, with `0 <= t1 < t2`. |
| `s1`, `s2` | Numeric start and end state labels. |
| `A` | Treatment, coded `-1` or `1`, constant within a patient. |
| Predictors | Baseline covariates, constant within a patient. |

Each patient starts at time zero. Adjacent intervals are contiguous, and
adjacent state labels agree. A final interval with `s1 == s2` and `t2 < tau`
indicates right censoring. A final interval ending at `tau` represents
administrative follow-up. An absorbing state appears only as terminal `s2`;
do not add a further interval in that absorbing state.

Give `state_space` and `absorbing_states` explicitly whenever possible.
`w` follows the order of `state_space`. List baseline predictors explicitly
in formulas. Missing or nonfinite values are rejected; the package does not
impute them. The internal censoring-formula treatment name is `a`, even when
the original treatment column is `A`.

## Automatic checks and speed

Call `msowl()`, `omsowl()`, or `omsowl_s()` directly. The standalone
`validate_msowl_data()` interface was removed in version 0.2.0. Invalid input
stops the call before fitting the propensity model, censoring model, or SVM.
There is no separate validation step to run and no option that skips checks.
`verbose = FALSE` hides progress output; it does not disable validation.

Checks cover required values, treatment coding and both treatment arms,
patient start times, interval and state continuity, state definitions, and
the constancy of baseline predictors. The complete history is checked before
truncating at `tau`. Missing values in unused columns are allowed; missing
values in required inputs are rejected, with no silent row removal or imputation.

Validation and design-matrix preparation happen once per model call. The
implementation reuses patient-group indices, avoids sorting unused data
columns, evaluates rule transformations only on baseline rows, and expands
the design only to intervals retained at `tau`. Candidate penalties and
bootstrap samples reuse the prepared design. Bootstrap nuisance fits still
perform their own numerical validity checks.

These changes reduce the validation/preparation overhead. The total fit time
also depends on the censoring integrals, number of patients, candidate
penalties, and bootstrap samples.

Measured on R 4.5.0 / Linux, with one warm-up and five alternating paired
runs per implementation (median elapsed times):

| Artificial data | Patients | Original intervals | 0.1.0 | 0.2.0 | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 input columns | 10,000 | 100,000 | 0.342 s | 0.206 s | 1.66x |
| 40 additional unused columns | 10,000 | 100,000 | 0.372 s | 0.198 s | 1.88x |
| `scale()` / `poly()` and 10 unused columns | 10,000 | 100,000 | 0.370 s | 0.200 s | 1.85x |
| 8 input columns | 100,000 | 1,000,000 | 4.801 s | 3.019 s | 1.59x |

These timings include response construction, checks, sorting, baseline
design construction, and truncation; they exclude all nuisance/SVM fitting,
LOO, and bootstrap work. Histories are shuffled and contain ten intervals
per patient; all are checked, then six are retained at `tau`. Results depend
on hardware and data. The source-project ZIP contains the benchmark script,
raw timings, comparison baseline, and verification logs in `validation/`.

## Interpretation of the current implementation

* **OMSOWL-s:** At the same penalty, it reuses the OMSOWL SVM fit and changes
  the value estimate and tuning criterion through the multistate stabilizer.
* **LOO tuning:** The SVM is refitted after deleting each patient; nuisance
  weights are retained from the full sample. This is not a procedure that
  refits the propensity and censoring models at every deletion.
* **Bootstrap:** Patients are resampled with replacement and each sampled copy
  receives a unique ID. Nuisance models are refitted, but the final decision
  rule is held fixed. These SEs do not include the complete rule-learning and
  tuning uncertainty.
* **Apparent values:** `fit$Value` evaluates the fitted rule on its training
  data. It does not establish performance in new patients.
* **Censoring defaults:** MSOWL uses `~ 1`; observational methods use treatment
  plus the `aux` variables. Supply a common explicit `censoring_formula` when
  comparing methods under the same censoring adjustment.

## Help

```r
?msowl
?omsowl_s
help("predict.msowl", package = "msowl")
```

## Development and release metadata

Open `msowl.Rproj` from the unpacked source-project ZIP. See `DEVELOPMENT.md`
for editing, documentation, checking, and building commands.

Maintainer: Zhongping He (`zh8@iu.edu`).
Repository: <https://github.com/zhongping27/OMSOWL-S>.
Bug reports: <https://github.com/zhongping27/OMSOWL-S/issues>.

The supplied source had no license declaration. The `LICENSE` file records
that no new open-source license is granted by this packaging step. Confirm
the intended license before public release. This is a development package;
the package has not been submitted to CRAN.

## Development references

* [Writing R Extensions](https://cran.r-project.org/doc/manuals/R-exts.html)
* [Create a package with usethis](https://usethis.r-lib.org/reference/create_package.html)
* [Generate documentation with devtools](https://devtools.r-lib.org/reference/document.html)
* [Build and check with devtools](https://devtools.r-lib.org/reference/check.html)
* [WeightSVM on CRAN](https://cran.r-project.org/package=WeightSVM)
