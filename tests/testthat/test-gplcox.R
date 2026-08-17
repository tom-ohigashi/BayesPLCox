test_that("gplcox preserves formula-based intercept handling", {

  fit_int <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    n_iter = 40,
    burn = 20,
    seed = 123
  )

  fit_no_int <- gplcox(
    survival::Surv(time, status) ~ x1 + x2 - 1,
    data = test_dat,
    n_iter = 40,
    burn = 20,
    seed = 123
  )

  expect_true(
    "(Intercept)" %in% colnames(fit_int$beta)
  )

  expect_false(
    "(Intercept)" %in% colnames(fit_no_int$beta)
  )

  expect_equal(
    colnames(fit_int$beta),
    c("(Intercept)", "x1", "x2")
  )

  expect_equal(
    colnames(fit_no_int$beta),
    c("x1", "x2")
  )
})

test_that("gplcox combines multiple chains correctly", {

  fit <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  expect_equal(
    fit$n_chains,
    4L
  )

  expect_equal(
    dim(fit$beta),
    c(80L, 3L)
  )

  expect_equal(
    colnames(fit$beta),
    c("(Intercept)", "x1", "x2")
  )

  expect_equal(
    as.integer(table(fit$chain_id)),
    rep(20L, 4)
  )

  expect_equal(
    sort(unique(fit$chain_id)),
    1:4
  )
})

test_that("gplcox is reproducible with the same seed", {

  fit1 <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  fit2 <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  expect_identical(
    fit1$beta,
    fit2$beta
  )

  expect_identical(
    fit1$chain_id,
    fit2$chain_id
  )
})
