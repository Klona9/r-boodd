# boodd 0.2.1

## Minor improvements

* `rate_sub()` and `rate_block_sub()` issue a warning when `n_b` is smaller
  than 6, since the estimation of the rate may then fail (e.g. with the error
  "0 (non-NA) cases") or be unreliable.

* The plot of `bopt_circy(plot = TRUE)` shows in grey the block lengths that
  are smaller than the lower bound of the selection (the bandwidth of the
  flat-top lag window, or the period for the EMBB and CEMBB) and marks this
  bound by a dashed vertical line.

## Bug fixes

* `summary()` computed the quantiles of the bootstrap distribution with the
  default definition of `quantile()` (type 7), while `confint()` uses the
  position (B+1)p of the sorted replicates. Both now use the same definition
  (`type = 6`), so that the 2.5% and 97.5% quantiles printed by `summary()` are
  the bounds of the percentile interval given by `confint()`.
* Help page of `gen_mm1()`: the rates of the two exponential variables were
  swapped in the details. The service times have rate `mu` and the interarrival
  times rate `lambda`, as in the code, which is unchanged. The stationary mean
  waiting time is now given.
* `zi_inar_process()` did not simulate an INAR(p) process: the thinned terms
  did not depend on the past values of the process. It now uses the recursion
  \(Y_t = \alpha_1 \circ Y_{t-1} + \dots + \alpha_p \circ Y_{t-p} + V_t\), with
  \(\alpha \circ Y\) a Binomial(Y, \(\alpha\)) variable and \(Y\) the common
  initial value. `alpha` must now have at least `p` elements.
* `freqboot()`, `aidedboot()` and `func_fdb()` now centre the series. The
  periodogram at frequency 0, which enters the smoothed spectral density used to
  resample the periodogram, depends on the level of the series, so that the
  bootstrap distribution was wrong for a series with a nonzero mean.
* `theta_rb()` and `ftrunc()`: the atom is again called `ato` and `atom_f`, as in
  boodd 0.1. These functions are meant to be bootstrapped by `regenboot()`, whose
  own argument is `atom`; with the name `atom` introduced in 0.2.0, the atom
  could not be passed to them through the `...` of `regenboot()`, e.g.
  `regenboot(x, theta_rb, B, atom = 0, ato = 0)`. The name `atom` is still
  accepted in direct calls, with a deprecation warning. The examples of both
  help pages were updated.
* `regenboot()`: an argument `m` given for `func` (e.g. the lower threshold of
  `ftrunc()`) was captured by the internal argument `m` (length of the
  pseudo-trajectories) and gave the error "formal argument "m" matched by
  multiple actual arguments". The internal arguments now follow `...`; the
  user interface is unchanged (this error was already present in boodd 0.1).
* `rate_sub()`, `rate_block_sub()`, `best_sub_size_iid()` and
  `best_block_sub_size()`: the argument `plot`, introduced in 0.2.0 in place of
  `PLT`, was placed before `...`, so that an argument of `func` such as `p = 0.9`
  was partially matched to `plot` instead of being passed to `func`. The
  argument `plot` now follows `...` and must be given with its full name.
* `best_sub_size_iid()` passed the arguments in `...` to `sample()` instead of
  `func`, and `best_block_sub_size()` did not pass them to `func` when computing
  the statistic on the blocks. Both now pass them to `func` (these errors were
  already present in boodd 0.1).
* The help pages of `boots()`, `regenboot()` and `para_boot()` state that the
  arguments passed to `func` through `...` must not have the names of the other
  arguments of the function, or abbreviations of them (for instance `r` is
  matched to `replace` in `boots()`).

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
