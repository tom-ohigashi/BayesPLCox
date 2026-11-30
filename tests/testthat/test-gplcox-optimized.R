test_that("cumulative GPL risk-set calculations match explicit risk sets", {

  time <- c(1, 2, 2, 3, 4, 4, 5)
  status <- c(1, 1, 0, 1, 0, 1, 0)
  X <- cbind(`(Intercept)` = 1, x = seq_along(time) / 10)
  eta <- c(-0.4, 0.2, 0.8, -0.1, 0.3, 0.5, -0.7)
  theta <- plogis(eta)

  old <- BayesPLCox:::build_gpl_from_surv(time, status, X)
  new <- BayesPLCox:::.build_gpl_cumulative_index(time, status, X)

  p_old <- vapply(
    old$R_sets,
    function(idx) {
      p <- 1 - prod(1 - theta[old$ord][idx])
      pmin(pmax(p, 1e-10), 1 - 1e-10)
    },
    numeric(1)
  )
  p_new <- BayesPLCox:::.gpl_risk_prob_cumulative(
    theta[old$ord], new$risk_start
  )

  Z <- seq_along(new$event_times) + 1L
  zeta_old <- BayesPLCox:::accumulate_zeta_i(
    Z, old$R_sets, length(time)
  )
  zeta_new <- BayesPLCox:::.zeta_from_cumulative_Z(
    Z, new$event_index_i
  )

  expect_equal(new$time, old$time)
  expect_equal(new$status, old$status)
  expect_equal(new$ord, old$ord)
  expect_equal(new$event_counts, vapply(old$E_sets, length, integer(1)))
  expect_equal(p_new, p_old, tolerance = 1e-12)
  expect_equal(zeta_new, zeta_old, tolerance = 1e-12)
})


test_that("GPL Schur decomposition matches the full joint Gaussian moments", {

  B <- matrix(c(
    5.0, 0.4,
    0.4, 4.0
  ), 2, 2, byrow = TRUE)

  C <- matrix(c(
    0.5, -0.2, 0.3,
    0.1,  0.4, 0.2
  ), 2, 3, byrow = TRUE)

  D_diag <- c(3.0, 2.5, 4.0)
  b_beta <- c(0.7, -0.3)
  b_u <- c(0.2, -0.4, 0.5)

  A <- rbind(
    cbind(B, C),
    cbind(t(C), diag(D_diag))
  )
  b <- c(b_beta, b_u)

  Sigma_joint <- solve(A)
  mu_joint <- as.numeric(Sigma_joint %*% b)

  D_inv <- 1 / D_diag
  C_Dinv <- sweep(C, 2L, D_inv, "*")
  S <- B - C_Dinv %*% t(C)
  Sigma_beta <- solve(S)
  mu_beta <- as.numeric(
    Sigma_beta %*% (b_beta - C %*% (D_inv * b_u))
  )
  mu_u <- D_inv * (b_u - as.numeric(crossprod(C, mu_beta)))

  cov_beta_u <- -Sigma_beta %*% C_Dinv
  cov_u <- diag(D_inv) +
    sweep(t(C), 1L, D_inv, "*") %*% Sigma_beta %*% C_Dinv

  Sigma_schur <- rbind(
    cbind(Sigma_beta, cov_beta_u),
    cbind(t(cov_beta_u), cov_u)
  )

  expect_equal(c(mu_beta, mu_u), mu_joint, tolerance = 1e-12)
  expect_equal(Sigma_schur, Sigma_joint, tolerance = 1e-12)
})


test_that("optimized GPL-Cox frailty sampler is reproducible", {

  fit1 <- gplcox(
    survival::Surv(time, status) ~ x1 + x2 + (1 | group),
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 654,
    parallel = FALSE
  )

  fit2 <- gplcox(
    survival::Surv(time, status) ~ x1 + x2 + (1 | group),
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 654,
    parallel = FALSE
  )

  expect_identical(fit1$beta, fit2$beta)
  expect_identical(fit1$u, fit2$u)
  expect_identical(fit1$sigma2, fit2$sigma2)
  expect_true(!is.null(fit1$risk_start))
  expect_null(fit1$R_sets)
})


test_that("GPL posterior predictive tie check works with compact risk indices", {

  fit <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 987,
    parallel = FALSE
  )

  pp <- pp_check_tie.gplcox(
    fit,
    ndraw = 5,
    seed = 11
  )

  expect_s3_class(pp, "pp_check_tie_gplcox")
  expect_equal(nrow(pp), length(fit$risk_start))
  expect_equal(pp$observed, fit$d_obs)
})


test_that("fixed-effects GPL-Cox accepts user-supplied prior mean", {

  fit <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    prior_mean = c(0, 0, 0),
    chains = 1,
    n_iter = 40,
    burn = 20,
    seed = 222,
    parallel = FALSE
  )

  expect_equal(ncol(fit$beta), 3L)
  expect_true(all(is.finite(fit$beta)))
})



test_that("GPL posterior predictive tie check supports legacy R_sets objects", {

  fit <- gplcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 135,
    parallel = FALSE
  )

  old <- BayesPLCox:::build_gpl_from_surv(
    time = fit$time,
    status = fit$status,
    X = fit$X
  )

  legacy <- fit
  legacy$R_sets <- old$R_sets
  legacy$risk_start <- NULL

  pp <- pp_check_tie.gplcox(
    legacy,
    ndraw = 5,
    seed = 12
  )

  expect_s3_class(pp, "pp_check_tie_gplcox")
  expect_equal(nrow(pp), length(old$R_sets))
})
