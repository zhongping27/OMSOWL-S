# Maintaining this package

## Open the source project

Unpack `msowl_source_v0.2.0.zip` and open `msowl/msowl.Rproj` in RStudio.
Work in that project directory. The project already exists; there is no need
to run `usethis::create_package()` again.

Install development tools once:

```r
install.packages(c("devtools", "roxygen2"))
```

## Edit, check, and build

```r
# Load edits without reinstalling while developing.
devtools::load_all()

# Generate man/*.Rd and NAMESPACE from the #' comments in R/*.R.
devtools::document()

# Build and check in a separate R session, including examples and tests.
devtools::check()

# Build a source archive for installation on another computer.
devtools::build()

# Optional: install the current development version locally.
devtools::install()
```

For a check without devtools, run from the parent directory in a terminal:

```bash
R CMD build msowl
R CMD check --no-manual msowl_0.2.0.tar.gz
```

Edit documentation in `R/*.R`, not generated files in `man/` or `NAMESPACE`.
Keep a short change record in `NEWS.md` and update `Version` in `DESCRIPTION`
when distributing a new version.

## File responsibilities

| File or directory | Responsibility |
| --- | --- |
| `DESCRIPTION` | Package name, version, authors, license, and dependencies. |
| `R/ms.R` | Multistate response constructor. |
| `R/msowl.R` | Original fitting, tuning, and bootstrap implementation. |
| `R/prepare.R` | Private automatic checks and preparation at model entry. |
| `R/wrappers.R` | Observational convenience functions. |
| `R/methods.R` | Registered prediction and printing methods. |
| `R/internal.R` | Private SVM and censoring-integral helpers. |
| `R/msowl-package.R` | Package documentation and namespace imports. |
| `NAMESPACE` | Generated exports, imports, and S3 registrations. |
| `man/` | Generated function help pages. |
| `tests/core.R` | Focused checks using base R, without testthat. |
| `inst/extdata/` | Artificial example histories. |
| `inst/examples/` | Short runnable example. |

## Changes relative to the original script

The top-level `library()` calls were replaced by package dependency and
namespace declarations. Input preparation runs in one private function called
automatically by the fitter. The numerical fitting,
tuning, and bootstrap blocks were kept unchanged. Two thin wrappers were
added. Public methods were registered, and help pages were generated with
roxygen2.

Version 0.2.0 removes the standalone validation API. It keeps checks at the
start of each fit, reuses patient indices, avoids copying unused interval
columns, constructs rule transforms on baseline rows only, and expands
design matrices after restricting to intervals used by the model. All
original histories are checked before that restriction. Edit `R/prepare.R`
for these checks and `R/ms.R` for response-vector checks.

No refitting of nuisance models was added to LOO. No bootstrap refitting of
the learned rule was added. The original defaults and result fields were
retained. If either statistical procedure changes later, treat it as a
separate method change and add comparisons against the intended specification.

## Before public release

The maintainer email and GitHub links are set to `zh8@iu.edu` and
`zhongping27/OMSOWL-S`. Confirm the author list and license, and add the final
paper reference when available. Run `devtools::check()` on the release archive
and review all errors, warnings, and notes. Local installation does not require
publishing to either GitHub or CRAN.

Upload the contents of this package directory to the repository root, so
`DESCRIPTION` is visible on the repository home page. The GitHub repository
name `OMSOWL-S` does not change the R package name: users load `library(msowl)`.

## Verification performed for this development version

The archive was built with `R CMD build` and checked with
`R CMD check --no-manual` under R 4.5.0 on Linux, using survival 3.8.3
and WeightSVM 1.7-16. The result was `Status: OK`, including installed-package
loading, namespace checks, function documentation, examples, and `tests/core.R`.
No PDF manual or Windows/macOS installation check was performed.

The initial package was compared against the original script. Version 0.2.0
is additionally compared against 0.1.0 for all three methods with a two-value
penalty grid, including coefficients, weights, values, tuning tables, and
selected penalties. A fixed-seed short bootstrap is compared as well.
Regression cases cover factor predictors, stored transformations, local
formula environments, shuffled IDs, variable history lengths, and invalid
input. Input checks and preparation were optimized; the numerical fitting,
tuning, bootstrap blocks, and original argument defaults remain unchanged.

These checks verify the packaging and selected numerical behaviors; they do
not replace validation against the final methodological specification.

The source-project ZIP also contains a sibling `validation/` directory with
the R CMD check log, independent comparison log, and reproducible preparation
benchmark. Read its `README.md` for the measured scope and commands. It also
contains the original 0.1.0 archive solely as the comparison baseline.
