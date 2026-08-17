test_that("mcmc_diagnostics returns coefficient diagnostics for multiple chains", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    n_iter = 60,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  dg <- mcmc_diagnostics(fit)

  expect_true(
    all(c("coefficients", "frailty_var", "frailty") %in% names(dg))
  )

  expect_true(
    is.data.frame(dg$coefficients)
  )

  expect_true(
    all(c(
      "variable",
      "Rhat",
      "Bulk ESS",
      "Tail ESS",
      "MCSE"
    ) %in% names(dg$coefficients))
  )

  expect_equal(
    sort(dg$coefficients$variable),
    sort(c("x1", "x2"))
  )

  expect_null(
    dg$frailty_var
  )

  expect_null(
    dg$frailty
  )
})

test_that("mcmc_diagnostics returns NA Rhat for a single chain", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 1,
    n_iter = 60,
    burn = 20,
    seed = 123
  )

  dg <- mcmc_diagnostics(fit)

  expect_true(
    all(is.na(dg$coefficients$Rhat))
  )

  expect_equal(
    sort(dg$coefficients$variable),
    sort(c("x1", "x2"))
  )

  expect_null(
    dg$frailty_var
  )

  expect_null(
    dg$frailty
  )
})

test_that("frailty diagnostics are returned as requested", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2 + (1 | group),
    data = test_dat,
    chains = 4,
    n_iter = 60,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  # Default: coefficient and frailty-variance diagnostics,
  # but no individual frailty diagnostics
  dg_default <- mcmc_diagnostics(fit)

  expect_true(
    is.data.frame(dg_default$coefficients)
  )

  expect_true(
    is.data.frame(dg_default$frailty_var)
  )

  expect_equal(
    dg_default$frailty_var$variable,
    "frailty_var"
  )

  expect_null(
    dg_default$frailty
  )

  # Individual frailty diagnostics when explicitly requested
  dg_all <- mcmc_diagnostics(
    fit,
    include_frailty = TRUE
  )

  expect_true(
    is.data.frame(dg_all$frailty)
  )

  expect_equal(
    nrow(dg_all$frailty),
    nlevels(test_dat$group)
  )

  expect_equal(
    sort(as.character(dg_all$frailty$variable)),
    sort(levels(test_dat$group))
  )

  expect_true(
    all(c(
      "Rhat",
      "Bulk ESS",
      "Tail ESS",
      "MCSE"
    ) %in% names(dg_all$frailty))
  )
})
