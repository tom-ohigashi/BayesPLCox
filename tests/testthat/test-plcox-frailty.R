test_that("plcox frailty model returns correctly structured draws", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2 + (1 | group),
    data = test_dat,
    chains = 2,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  expect_true(fit$has_frailty)

  expect_equal(
    dim(fit$beta),
    c(40L, 2L)
  )

  expect_equal(
    colnames(fit$beta),
    c("x1", "x2")
  )

  expect_equal(
    dim(fit$u),
    c(40L, 4L)
  )

  expect_equal(
    colnames(fit$u),
    levels(test_dat$group)
  )

  expect_length(
    fit$sigma2,
    40
  )

  expect_equal(
    as.integer(table(fit$chain_id)),
    rep(20L, 2)
  )
})
