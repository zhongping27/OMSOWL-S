# msowl 0.2.0

* Removed the standalone `validate_msowl_data()` API and help page. All
  fitting functions automatically check input data before model estimation.
* Reused patient-group indices and avoided sorting unused data-frame columns.
* Evaluated rule transformations and design matrices on baseline rows once;
  retained their prediction metadata and formula environments.
* Expanded the design only for intervals used at `tau`, after checking the
  complete histories. Reduced temporary concatenations in finite-value and
  state checks. Removed unused validation-summary calculations.
* Retained the statistical fitting, tuning, and bootstrap calculations.
* Updated examples and added regressions for automatic rejection and
  one-time baseline transformation across tuning and bootstrap evaluation.

# msowl 0.1.0

* Packaged the supplied `msowl_1122.R` implementation.
* Kept `msowl(..., method = ...)`, original defaults, and nested result fields.
* Added `omsowl()` and `omsowl_s()` convenience functions.
* Extracted shared preparation for `validate_msowl_data()`.
* Registered prediction and printing methods and declared namespace imports.
* Added documentation, an artificial example dataset, and focused checks.
* Retained LOO SVM tuning with full-sample nuisance weights and fixed-rule
  bootstrap evaluation; these behaviors are now described explicitly.
