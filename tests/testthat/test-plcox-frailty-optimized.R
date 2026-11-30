test_that("cumulative PL risk-set calculations match explicit risk sets", {

  time <- c(1, 2, 2, 3, 4, 4, 5)
  status <- c(1, 1, 0, 1, 0, 1, 0)
  eta <- c(-0.4, 0.2, 0.8, -0.1, 0.3, 0.5, -0.7)

  old <- BayesPLCox:::build_pl_from_surv(time, status)
  new <- BayesPLCox:::.build_pl_cumulative_index(time, status)

  exp_eta <- exp(eta)

  denom_old <- vapply(
    old$risk_sets,
    function(idx) sum(exp_eta[idx]),
    numeric(1)
  )

  exp_eta_ord <- exp_eta[new$ord_time]
  tail_sum <- rev(cumsum(rev(exp_eta_ord)))
  denom_new <- tail_sum[new$risk_start]

  expect_equal(new$event_times, old$event_times)
  expect_equal(new$e_counts, as.integer(old$e_counts))
  expect_equal(denom_new, denom_old, tolerance = 1e-12)

  Z_t <- seq_along(new$event_times) / 10
  zeta_old <- vapply(
    old$member_of,
    function(idx) sum(Z_t[idx]),
    numeric(1)
  )
  zeta_new <- c(0, cumsum(Z_t))[new$event_index_i + 1L]

  expect_equal(zeta_new, zeta_old, tolerance = 1e-12)
})


test_that("vectorized group sufficient statistics match explicit loops", {

  group_id <- c(1L, 1L, 3L, 3L, 3L)
  n_groups <- 4L
  omega <- c(0.2, 0.7, 0.4, 0.1, 0.6)
  kappa <- c(-1, 2, 0.5, -0.5, 1.5)
  X <- cbind(
    x1 = c(-1, 0, 1, 2, 3),
    x2 = c(2, 1, 0, -1, -2)
  )

  omega_loop <- vapply(
    seq_len(n_groups),
    function(g) sum(omega[group_id == g]),
    numeric(1)
  )
  omega_vec <- BayesPLCox:::.group_rowsum_vector(
    omega, group_id, n_groups
  )
  expect_equal(omega_vec, omega_loop, tolerance = 1e-12)

  off_loop <- vapply(
    seq_len(n_groups),
    function(g) {
      colSums((omega * X)[group_id == g, , drop = FALSE])
    },
    numeric(ncol(X))
  )
  off_vec <- t(BayesPLCox:::.group_rowsum_matrix(
    omega * X, group_id, n_groups
  ))
  expect_identical(dim(off_vec), dim(off_loop))
  expect_equal(unname(off_vec), unname(off_loop), tolerance = 1e-12)

  b_loop <- vapply(
    seq_len(n_groups),
    function(g) sum(kappa[group_id == g]),
    numeric(1)
  )
  b_vec <- BayesPLCox:::.group_rowsum_vector(
    kappa, group_id, n_groups
  )
  expect_equal(b_vec, b_loop, tolerance = 1e-12)
})


test_that("Schur decomposition matches the full joint Gaussian moments", {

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
  C_Dinv <- C * rep(D_inv, each = nrow(C))
  S <- B - tcrossprod(C_Dinv, C)
  Sigma_beta <- solve(S)
  mu_beta <- as.numeric(
    Sigma_beta %*% (b_beta - C_Dinv %*% b_u)
  )
  mu_u <- D_inv * (b_u - as.numeric(crossprod(C, mu_beta)))

  cov_u_beta <- -diag(D_inv) %*% t(C) %*% Sigma_beta
  cov_u <- diag(D_inv) +
    diag(D_inv) %*% t(C) %*% Sigma_beta %*% C %*% diag(D_inv)

  Sigma_schur <- rbind(
    cbind(Sigma_beta, t(cov_u_beta)),
    cbind(cov_u_beta, cov_u)
  )

  expect_equal(c(mu_beta, mu_u), mu_joint, tolerance = 1e-12)
  expect_equal(Sigma_schur, Sigma_joint, tolerance = 1e-12)
})


test_that("optimized PL-Cox frailty sampler is reproducible", {

  fit1 <- plcox(
    survival::Surv(time, status) ~ x1 + x2 + (1 | group),
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 321,
    parallel = FALSE
  )

  fit2 <- plcox(
    survival::Surv(time, status) ~ x1 + x2 + (1 | group),
    data = test_dat,
    chains = 1,
    n_iter = 50,
    burn = 20,
    seed = 321,
    parallel = FALSE
  )

  expect_identical(fit1$beta, fit2$beta)
  expect_identical(fit1$u, fit2$u)
  expect_identical(fit1$sigma2, fit2$sigma2)
})
