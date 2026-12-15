# boodd 0.2.0

## Breaking changes (with backward compatibility)

* All exported functions now use snake case. The 36 names containing dots or
  capital letters were renamed, e.g. `b.star()` -> `b_star()`,
  `blockboot.seasonal()` -> `blockboot_seasonal()`, `jackVar()` ->
  `jack_var()`, `findBestEpsilon()` -> `find_best_epsilon()`,
  `seasonalMean()` -> `seasonal_mean()`. The former names are still exported
  and give a deprecation warning; the complete list is in
  `help("boodd-deprecated")`.
* Arguments with the same meaning now have the same name in all functions:
  `x` for the data (formerly `X`, `y` or `data`), `plot` (formerly `PLT`,
  `plotIt`), `bandwidth` (formerly `h`), `moon` and `replace` in `boots()`
  (formerly `moonsize`, `mreplace`), `atom` (formerly `ato`, `atom_f`),
  `null_dist` (formerly `nul_dist`) and `params` (formerly `param`). The former
  names are still accepted with a deprecation warning.

## Bug fixes affecting numerical results

* `confint()`: the labels of the percentile intervals were reversed. Now
  `method = "perc"` returns the percentile interval and `method = "bperc"` the
  basic percentile interval, as `"perc"` and `"basic"` in `boot::boot.ci()`.
* `confint(method = "tsymboot")` used the (1 - alpha/2)-quantile of the
  absolute bootstrap-t statistic, giving the level 1 - alpha/2; it now uses the
  (1 - alpha)-quantile.
* `jack_var()` divided by n(n - p), p being the number of statistics returned
  by `func`, instead of n(n - 1). This also affected `jack_func()`.
* `regenboot()` with a small set computed the statistic on n - 1 observations,
  and `moon` reduced the number of replicates instead of the length of the
  pseudo-trajectories. Both cases (atom and small set) now compute the
  statistic on the first `moon` observations and return `B` replicates.
* `freqboot()` and `aidedboot()` approximated the integrals of the spectral
  functionals by the mean of the periodogram terms, i.e. the integral divided
  by pi. They now use the Riemann sum (2 pi / n) sum_j xi(lambda_j) I_n(lambda_j).
  Ratios such as autocorrelations are unchanged.
* `seasonal_acf()` (default, `ts` and `embb` methods) padded the series with
  zeros before centering, so that the result depended on the level of the
  series when n is a multiple of the period. It is now shift-invariant.
* `tft_boot()` with a scalar statistic returned a 1 x B matrix, so that
  `confint()` returned B rows of `NA`; the replicates are now a vector.
* `blockboot()` with `method = "stationary"` and `length.block = 1` looped
  forever.
* `bopt_circy()` was replaced by the revised version with the corrected
  constants (new arguments `truncation`, `levels`, `equal_means`, `details`).
  The block length returned is never smaller than the lower bound `bmin`
  used in the estimation (before, the nearest admissible integer could be
  smaller), the default truncation levels of `truncation = "average"` are
  computed exactly (`floor(1000^(1/3))` gave 9 instead of 10 in floating
  point), and a series with missing values or several columns is refused.
* Other fixes: `blockboot_seasonal()` with `length.block = NULL`,
  `acf_coeff()` and `seasonal_acf()` on `embb` objects with several lags,
  `aidedboot()` with an explicit bandwidth, `bootsemi()` with
  `model = "GARCH"`, `boots()` with a non-integer `moon`, `mean()` of `embb`
  objects, the `kernel` choices of `q_var()`, and the documentation of
  `b_star()` (column 1 is the stationary, column 2 the circular/moving block
  bootstrap).

## New features

* `print()` method and a new `summary()` method (class `summary.boodd`) for
  `boodd` objects; `boot_dist()` and `tboot_dist()` draw the normal
  approximation only when requested.
* `confint()` accepts several methods at once, e.g.
  `method = c("perc", "bperc", "aboot")`, and returns a list.
* Subsampling results (`boots(..., replace = FALSE)`,
  `blockboot(..., replace = FALSE)`, `block_sub()`, `field_sub()`) are objects
  of class `boodd` with the attribute `subsampling = TRUE`; `confint()` refuses
  them and points to `rate_sub()` and `rate_block_sub()`.
* `mark_boot()` returns objects of kind `"markov"`.
* Parallel computation: eleven resampling functions accept the arguments
  `parallel`, `ncpus` and `cl`, as in `boot::boot()`.
* Optional faster random generation (`fast.random = TRUE`) and native C code
  for the most expensive computations; the default results are unchanged.
* Input checking at the start of the main functions, with informative error
  messages.
* A vignette, "Bootstrap for dependent data with boodd".
* Unit tests for all exported functions.

## Other changes

* `fGarch` and the base packages were moved from `Depends` to `Imports`;
  `geoR` is only suggested.
* The maintainer's name was updated to Karolina Łukasiewicz (formerly Karolina
  Marek); the e-mail address is unchanged.
* `URL` and `BugReports` fields added to `DESCRIPTION`
  (<https://github.com/Klona9/r-boodd>).
* Typos and inconsistencies corrected in the documentation.
