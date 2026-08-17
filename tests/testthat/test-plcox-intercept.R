test_that("intercept = TRUE overrides -1 in the formula", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2 - 1,
    data = test_dat,
    intercept = TRUE,
    n_iter = 40,
    burn = 20,
    seed = 123
  )

  expect_true(fit$intercept)

  expect_true(
    "(Intercept)" %in% colnames(fit$beta)
  )
})


test_that("intercept = FALSE removes the formula intercept", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    intercept = FALSE,
    n_iter = 40,
    burn = 20,
    seed = 123
  )

  expect_false(fit$intercept)

  expect_false(
    "(Intercept)" %in% colnames(fit$beta)
  )
})
