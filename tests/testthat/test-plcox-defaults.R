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
