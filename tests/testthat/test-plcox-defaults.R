test_that("plcox uses delta = 100 and excludes the intercept by default", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    n_iter = 40,
    burn = 20,
    seed = 123
  )

  expect_equal(fit$delta, 100)
  expect_false(fit$intercept)

  expect_equal(
    colnames(fit$beta),
    c("x1", "x2")
  )

  expect_false(
    "(Intercept)" %in% colnames(fit$beta)
  )
})

test_that("PL-Cox 0.4.1 defaults are correct", {

  expect_identical(
    formals(plcox)$mh_adjust, FALSE
  )

  expect_identical(
    formals(plcox)$pg_normal_threshold, 50
  )

  expect_identical(
    formals(plcox)$intercept, FALSE
  )

  expect_equal(
    formals(plcox)$delta, 100
  )

  ns <- asNamespace("BayesPLCox")

  expect_identical(
    formals(get("plcox_fixed_fit", ns))$mh_adjust,
    FALSE
  )

  expect_identical(
    formals(get("plcox_frailty_fit", ns))$mh_adjust,
    FALSE
  )

})
