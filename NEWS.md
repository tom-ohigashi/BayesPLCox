# BayesPLCox 0.5.0

## GPL-Cox Pólya–Gamma generator: hybrid B

* Added `BayesLogit::rpg()` as a dependency for GPL-Cox sampling.
* The GPL-Cox default `pg_sampler = "hybrid"` uses `pgdraw::pgdraw()` for
  `0 < h <= pg_rpg_threshold` (default 13), `BayesLogit::rpg()` for
  `pg_rpg_threshold < h <= pg_normal_threshold`, and the existing
  moment-matched normal approximation for `h > pg_normal_threshold`.
* Introduced `pg_sampler = "legacy"` for the exact 0.4.1 generator
  selection and RNG call order, for controlled timing and sensitivity tests.
* The GPL-Cox `pg_normal_threshold` default remains **100**. Analysis
  scripts using 50 must explicitly specify `pg_normal_threshold = 50`.
* Added `pg_sampler` and `pg_rpg_threshold` to GPL-Cox fitted-object
  metadata, for both fixed-effects and shared-frailty fits.
* PL-Cox sampling and defaults are unchanged from 0.4.1.
* Gaussian approximation still applies at large PG shapes; switching
  between PG generators does not eliminate this approximation.

# BayesPLCox 0.4.1

## Default settings

* Changed the default `mh_adjust` argument from `TRUE` to
  `FALSE` in `plcox()`, `plcox_fixed_fit()`, and
  `plcox_frailty_fit()`.

* The default settings remain `delta = 100`,
  `intercept = FALSE`, and `pg_normal_threshold = 50`.

* The Metropolis-Hastings correction remains available
  by explicitly setting `mh_adjust = TRUE`.

* No changes were made to the PL-Cox or GPL-Cox
  sampling algorithms.

# BayesPLCox 0.4.0

## PL-Cox posterior computation

* Added an optional Metropolis-Hastings (MH) correction for the finite-`delta` negative-binomial approximation in PL-Cox. The correction is controlled by `mh_adjust`.

* Added a moment-matched Gaussian approximation for Pólya–Gamma random variables with large shape parameters. The approximation threshold can be specified using `pg_normal_threshold` in both PL-Cox and GPL-Cox.

* Setting `pg_normal_threshold = Inf` disables the Gaussian approximation and uses `pgdraw::pgdraw()` for all Pólya–Gamma draws.

* Clarified that the MH correction addresses the finite-`delta` approximation in PL-Cox but does not correct the Gaussian approximation used for Pólya–Gamma sampling.

## Implementation and diagnostics

* Added MH acceptance-rate information to PL-Cox fitted objects when the correction is enabled.

* Added the Pólya–Gamma approximation threshold to fitted objects to facilitate verification of computational settings.

## Default settings

* In version 0.4.0, the PL-Cox default was `mh_adjust = TRUE` and `pg_normal_threshold = 50`.

* The GPL-Cox default was `pg_normal_threshold = 100`.

* The PL-Cox defaults `delta = 100` and `intercept = FALSE` were retained.

# BayesPLCox 0.3.0

## PL-Cox and GPL-Cox computational performance

* Reworked shared-frailty Gaussian updates in both PL-Cox and GPL-Cox using an
  exact Schur-complement block sampler. This preserves the same joint Gaussian
  conditional distribution for fixed and frailty effects while avoiding a
  Cholesky factorization of the full `(p + G) x (p + G)` precision matrix.

* Replaced explicit risk-set traversal in both fixed-effects and shared-frailty
  PL-Cox fitting with exact cumulative-sum calculations for risk-set
  denominators and latent `zeta` terms.

* Replaced explicit risk-set traversal in both fixed-effects and shared-frailty
  GPL-Cox fitting with exact cumulative log-product calculations for GPL
  risk-set event probabilities and cumulative-sum calculations for `zeta`.
  The GPL event probability is evaluated as `-expm1(sum(log1p(-theta)))` over
  each suffix risk set for numerical stability.

* Fixed-effects PL-Cox and GPL-Cox Gaussian precision calculations now compute
  `X' Omega X` directly as `crossprod(X, omega * X)`, avoiding construction of
  the `n x n` diagonal Polya-Gamma weight matrix.

* Vectorized group-wise sufficient-statistic calculations for shared-frailty
  precision diagonals, fixed/frailty cross-precision blocks, and frailty
  right-hand sides in both PL-Cox and GPL-Cox.

* GPL-Cox fitted objects now store compact cumulative risk-set indices rather
  than full risk-set lists. `pp_check_tie.gplcox()` supports both the compact
  representation and legacy fitted objects containing `R_sets`.

* Fixed handling of a user-supplied `prior_mean` in fixed-effects GPL-Cox.

* Added regression tests for cumulative PL/GPL risk-set calculations,
  vectorized group aggregation, Schur-complement Gaussian decomposition,
  compact GPL posterior-predictive checks, and sampler reproducibility.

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
