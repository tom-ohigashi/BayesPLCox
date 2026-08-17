# BayesPLCox

Bayesian inference for Cox proportional hazards models via rank-ordered likelihoods.

## Overview

**BayesPLCox** implements Bayesian Cox regression based on Plackett–Luce (PL) and generalized Plackett–Luce (GPL) likelihoods.

## Associated paper

This package accompanies:

> Ohigashi, T., Orihara, S., and Sugasawa, S. (2026).  
> *Bayesian Inference in the Cox Model via Rank-Ordered Likelihood.*  
> arXiv:2604.06034.  
> [arXiv preprint](https://arxiv.org/abs/2604.06034)

## Key features

BayesPLCox provides:

- Bayesian PL-Cox and GPL-Cox regression;
- fixed-effects and frailty models;
- multiple MCMC chains;
- user-specified initial values;
- reproducible serial or parallel chain execution;
- rank-normalized R-hat, bulk ESS, tail ESS, and MCSE diagnostics;
- chain-specific trace plots.

## Installation

```r
# install.packages("remotes")
remotes::install_github("tom-ohigashi/BayesPLCox")
```

## PL-Cox

A PL-Cox model can be fitted using `plcox()`.

```r
library(BayesPLCox)
library(survival)

fit <- plcox(
  Surv(time, status) ~ x1 + x2,
  data = dat,
  chains = 4,
  seed = 123
)
```

By default, `plcox()` uses `delta = 100` and excludes the intercept
(`intercept = FALSE`).

An intercept can be included explicitly, for example in sensitivity
analyses of the finite-`delta` approximation:

```r
fit_int <- plcox(
  Surv(time, status) ~ x1 + x2,
  data = dat,
  intercept = TRUE,
  chains = 4,
  seed = 123
)
```

The `intercept` argument takes precedence over the intercept specification
in the formula.

## GPL-Cox

A GPL-Cox model can be fitted using `gplcox()`.

```r
fit_gpl <- gplcox(
  Surv(time, status) ~ x1 + x2,
  data = dat,
  chains = 4,
  seed = 123
)
```

Unlike `plcox()`, intercept handling in `gplcox()` follows the model
formula. The GPL-Cox intercept is retained because it is a model parameter
of the generalized Plackett–Luce likelihood.

## MCMC diagnostics

For convergence assessment, running multiple chains is recommended.

```r
fit <- plcox(
  Surv(time, status) ~ x1 + x2,
  data = dat,
  chains = 4,
  seed = 123
)

summary(fit)
mcmc_diagnostics(fit)
traceplot(fit)
```

`mcmc_diagnostics()` reports rank-normalized R-hat, bulk effective sample
size (ESS), tail ESS, and Monte Carlo standard errors (MCSE).

For frailty models, diagnostics for individual frailty effects can also be
requested:

```r
mcmc_diagnostics(fit_frailty, include_frailty = TRUE)
```

## Frailty models

A shared frailty can be specified using `(1 | group)`.

```r
fit_frailty <- plcox(
  Surv(time, status) ~ x1 + x2 + (1 | group),
  data = dat,
  chains = 4,
  seed = 123
)
```

Frailty models are also available for GPL-Cox through `gplcox()`.

## Initial values and parallel chains

Chain-specific initial values can be supplied through `init`.

```r
init <- list(
  list(beta = c(x1 = 0.0, x2 = 0.0)),
  list(beta = c(x1 = 0.5, x2 = -0.5)),
  list(beta = c(x1 = -0.5, x2 = 0.5)),
  list(beta = c(x1 = 1.0, x2 = -1.0))
)

fit <- plcox(
  Surv(time, status) ~ x1 + x2,
  data = dat,
  chains = 4,
  init = init,
  seed = 123
)
```

Multiple chains can also be run in parallel:

```r
fit_parallel <- plcox(
  Surv(time, status) ~ x1 + x2,
  data = dat,
  chains = 4,
  parallel = TRUE,
  cores = 4,
  seed = 123
)
```

## Previous versions

For reproducibility, previous releases can be installed directly from
GitHub. For example, BayesPLCox 0.1.0 can be installed using:

```r
remotes::install_github("tom-ohigashi/BayesPLCox@v0.1.0")
```
