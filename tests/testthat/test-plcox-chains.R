test_that("plcox combines multiple chains correctly", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  expect_equal(fit$n_chains, 4L)

  expect_equal(
    dim(fit$beta),
    c(80L, 2L)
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

test_that("plcox is reproducible with the same seed", {

  fit1 <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  fit2 <- plcox(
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
