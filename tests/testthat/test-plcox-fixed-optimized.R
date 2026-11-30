test_that("optimized fixed-effects PL-Cox sampler is reproducible", {

  fit1 <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 456,
    parallel = FALSE
  )

  fit2 <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 456,
    parallel = FALSE
  )

  expect_identical(fit1$beta, fit2$beta)
  expect_null(fit1$u)
  expect_null(fit1$sigma2)
})


test_that("fixed-effects cumulative bookkeeping handles ties and censoring", {

  time <- c(1, 2, 2, 3, 4, 4, 5)
  status <- c(1, 1, 0, 1, 0, 1, 0)
  eta <- c(-0.4, 0.2, 0.8, -0.1, 0.3, 0.5, -0.7)

  explicit <- BayesPLCox:::build_pl_from_surv(time, status)
  cumulative <- BayesPLCox:::.build_pl_cumulative_index(time, status)

  exp_eta <- exp(eta)
  denom_explicit <- vapply(
    explicit$risk_sets,
    function(idx) sum(exp_eta[idx]),
    numeric(1)
  )

  tail_sum <- rev(cumsum(rev(exp_eta[cumulative$ord_time])))
  denom_cumulative <- tail_sum[cumulative$risk_start]

  Z_t <- seq_along(cumulative$event_times) / 7
  zeta_explicit <- vapply(
    explicit$member_of,
    function(idx) sum(Z_t[idx]),
    numeric(1)
  )
  zeta_cumulative <- c(0, cumsum(Z_t))[cumulative$event_index_i + 1L]

  expect_equal(denom_cumulative, denom_explicit, tolerance = 1e-12)
  expect_equal(zeta_cumulative, zeta_explicit, tolerance = 1e-12)
})
