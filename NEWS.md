# BayesPLCox 0.2.0

## Changes to PL-Cox defaults

* Changed the default approximation parameter in `plcox()` from
  `delta = 10` to `delta = 100`.

* PL-Cox now excludes the intercept by default.

* Added the `intercept` argument to `plcox()`. The default is
  `intercept = FALSE`; setting `intercept = TRUE` includes an intercept.

* The `intercept` argument takes precedence over the intercept
  specification in the formula.

* GPL-Cox intercept handling is unchanged.

## Other improvements

* Added stricter input validation for PL-Cox arguments, including
  `delta`, `chains`, and `intercept`.

# BayesPLCox 0.1.0

## New features

* Added support for multiple MCMC chains in `plcox()` and `gplcox()`.

* Added user-specified initial values through the `init` argument.

* Added reproducible chain-specific random-number streams through
  the `seed` argument.

* Added serial and parallel execution of multiple chains.

* Added MCMC diagnostics including rank-normalized R-hat,
  bulk ESS, tail ESS, and Monte Carlo standard errors.

* Added chain-aware trace plots.

## Improvements and fixes

* Improved standardization and back-transformation of regression
  coefficients.

* Improved handling of initial values under standardization.

* Improved coefficient and frailty parameter naming.

* Fixed credible-interval handling in summary methods.
