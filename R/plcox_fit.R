# Finite-delta correction for the Gamma-augmented Breslow likelihood.
# PG auxiliaries are treated as PG draws; Gaussian PG approximation is NOT
# corrected. Z and omega are refreshed jointly before the Gaussian proposal.
.plcox_mh_log_ratio <- function(eta_old, eta_new, zeta, z_adj, d, delta) {
  if (any(!is.finite(eta_new))) return(-Inf)
  softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
  old_rate <- numeric(length(zeta))
  new_rate <- numeric(length(zeta))
  positive <- zeta > 0
  old_rate[positive] <- exp(log(zeta[positive]) + eta_old[positive])
  new_rate[positive] <- exp(log(zeta[positive]) + eta_new[positive])
  if (any(!is.finite(new_rate))) return(-Inf)
  if (any(!is.finite(old_rate))) stop("Non-finite current augmented likelihood.")
  sum((d + delta) * (softplus(eta_new + z_adj) - softplus(eta_old + z_adj)) -
        (new_rate - old_rate))
}

# Moment-matched Gaussian approximation to PG(h, z).
# Vectorized over observations; no truncation or clipping of normal draws.
.rpg_normal_plcox <- function(h, z) {
  x <- abs(z)
  pg_mean <- numeric(length(x))
  pg_var <- numeric(length(x))
  small <- x < 0.01

  # Taylor expansions avoid cancellation near zero.
  xs <- x[small]
  pg_mean[small] <- 1 / 4 - xs^2 / 48 + xs^4 / 480
  pg_var[small] <- 1 / 24 - xs^2 / 120 + 17 * xs^4 / 13440

  # Negative exponentials avoid overflow for large absolute tilts.
  xl <- x[!small]
  q <- exp(-xl)
  t <- tanh(xl / 2)
  pg_mean[!small] <- t / (2 * xl)
  pg_var[!small] <- (t - 2 * xl * q / (1 + q)^2) / xl / xl / xl / 2

  rnorm(length(x), mean=h * pg_mean, sd=sqrt(h * pg_var))
}

# Select the Polya-Gamma RNG without changing the remaining Gibbs updates.
# pgdraw supports integer shape parameters; the usual integer delta values
# (e.g., 10, 100, 1000) meet this requirement.
.validate_pg_normal_threshold_plcox <- function(threshold) {
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      is.na(threshold) || threshold < 0) {
    stop("`pg_normal_threshold` must be a non-negative number or Inf.")
  }
  invisible(TRUE)
}

.rpg_plcox <- function(h, z, threshold = 50) {
  .validate_pg_normal_threshold_plcox(threshold)
  omega <- numeric(length(h))
  use_normal <- h > threshold
  use_pgdraw <- !use_normal

  if (any(use_normal)) {
    omega[use_normal] <- .rpg_normal_plcox(
      h = h[use_normal], z = z[use_normal]
    )
  }
  if (any(use_pgdraw)) {
    b <- h[use_pgdraw]
    if (any(abs(b - round(b)) > 1e-8)) {
      stop("`pgdraw` requires integer PG shapes; use integer `delta` ",
           "or a threshold that selects the Gaussian approximation.")
    }
    omega[use_pgdraw] <- pgdraw::pgdraw(b = as.integer(b), c = z[use_pgdraw])
  }
  omega
}

#' Fit the PL-Cox model without frailty
#'
#' Internal fitting routine for the PL-Cox model with fixed effects only.
#'
#' @param formula A formula with a `Surv()` response.
#' @param data A data frame.
#' @param delta Precision parameter for the negative-binomial approximation.
#' @param prior_mean Prior mean vector for regression coefficients.
#' @param prior_var Prior variance for regression coefficients.
#' @param n_iter Total number of MCMC iterations.
#' @param burn Number of burn-in iterations.
#' @param thin Thinning interval.
#' @param standardize Logical; standardize covariates except the intercept.
#' @param init Optional initial values for the MCMC sampler.
#' @param mh_adjust Logical; correct the finite-delta approximation by MH?
#'   Gaussian PG approximation error is not corrected.
#'   The default is `FALSE`.
#' @param pg_normal_threshold Use the moment-matched Gaussian approximation
#'   when the PG shape parameter is strictly greater than this threshold.
#'   Set to `Inf` to use `pgdraw::pgdraw()` for all PG draws.
#'   The default is 50.
#' @param verbose Logical; display a progress bar (requires progress)?
#'
#' @return A list containing posterior samples and supporting information.
#'
#' @keywords internal
plcox_fixed_fit <- function(formula, data,
                            delta = 100.0,
                            prior_mean = NULL, prior_var = 100,
                            n_iter = 2000, burn = 1000, thin = 1,
                            standardize = TRUE,
                            init = NULL,
                            verbose = FALSE, mh_adjust = FALSE,
                            pg_normal_threshold = 50) {
  .validate_pg_normal_threshold_plcox(pg_normal_threshold)
  mf <- model.frame(formula, data = data)
  Y <- model.response(mf)
  if (!inherits(Y, "Surv")) stop("The response variable must be a Surv(time, status) object.")
  X <- model.matrix(formula, data = mf)

  std_info <- standardize_design(
    X = X,
    standardize = standardize,
    center = TRUE
  )

  X <- std_info$X
  has_intercept <- std_info$has_intercept

  n <- nrow(X); p <- ncol(X)

  # Build cumulative-risk-set indices once before sampling.
  dat <- .build_pl_cumulative_index(Y[, 1], Y[, 2])
  num_t <- length(dat$event_times)

  # Sort observations once in decreasing time: risk sets become prefixes.
  ord_time <- rev(dat$ord_time)
  X <- X[ord_time, , drop=FALSE]
  dat$d <- dat$d[ord_time]
  dat$event_index_i <- dat$event_index_i[ord_time]
  risk_end <- n - dat$risk_start + 1L

  # Set prior distribution
  b0 <- if(is.null(prior_mean)) rep(0, p) else prior_mean
  V0_inv <- diag(1/prior_var, p)

  # Initial values
  init <- validate_init(
    init = init,
    p = p,
    has_frailty = FALSE
  )

  # Was beta supplied by the user?
  beta_supplied <- !is.null(init) && !is.null(init$beta)

  # Initial beta on the original covariate scale
  if (beta_supplied) {
    beta_init_original <- as.numeric(init$beta)
  } else {
    beta_init_original <- rep(0, p)
  }

  names(beta_init_original) <- colnames(X)

  # Transform to the internal scale used by MCMC
  beta_init_internal <- transform_initial_beta(
    beta = beta_init_original,
    standardization = std_info
  )

  names(beta_init_internal) <- colnames(X)

  # Start the MCMC chain
  beta <- beta_init_internal

  Z_t <- numeric(num_t)  # Latent variables for exponential expansion
  omega <- numeric(n)    # Polya-Gamma latent variables

  initial_values <- list(
    original = list(
      beta = beta_init_original
    ),
    internal = list(
      beta = beta_init_internal
    ),
    supplied = list(
      beta = beta_supplied
    )
  )

  # Storage
  beta_draws <- matrix(0, nrow = floor((n_iter - burn) / thin), ncol = p)
  colnames(beta_draws) <- colnames(X)

  # Progress includes burn-in and retained sampling iterations.
  if (verbose) {
    pb <- progress::progress_bar$new(
      format="PL-Cox [:bar] :current/:total :percent | elapsed: :elapsed | ETA: :eta",
      total=n_iter, clear=FALSE, show_after=0
    )
    pb$tick(0)
    on.exit(if (!pb$finished) pb$terminate(), add=TRUE)
  }

  mh_accepted <- rep(NA, n_iter)
  for (it in seq_len(n_iter)) {
    beta_old <- beta
    # -- 1. Sample Z_t --------------------------------------------------------
    # Z_t | beta ~ Gamma(|E_t|, sum_{j in R_t} exp(x_j beta)).
    eta_all <- as.numeric(X %*% beta)
    exp_eta <- exp(eta_all)

    # Prefix sums include all observations tied at each event time.
    risk_sum <- cumsum(exp_eta)
    denom_t <- risk_sum[risk_end]

    if (any(!is.finite(denom_t)) || any(denom_t <= 0)) {
      stop("Non-finite or non-positive PL risk-set denominator encountered.")
    }

    # Generate all Gamma latent variables in one call.
    Z_t <- rgamma(num_t, shape=dat$e_counts, rate=denom_t)

    # zeta_i = sum_{r: t_r <= time_i} Z_r, computed exactly by cumulative sum.
    cum_Z <- c(0, cumsum(Z_t))
    zeta <- cum_Z[dat$event_index_i + 1L]

    # -- 2. Sample Polya-Gamma latent variables ------------------------------
    z_adj <- log(pmax(zeta, 1e-12)) - log(delta)
    psi <- eta_all + z_adj
    omega <- .rpg_plcox(
      h = dat$d + delta,
      z = psi,
      threshold = pg_normal_threshold
    )

    # -- 3. Sample beta -------------------------------------------------------
    kappa <- (dat$d - delta) / 2

    # Compute X' Omega X directly without materializing the n x n diagonal
    # Omega matrix. This is algebraically identical and reduces allocation.
    A <- crossprod(X, omega * X) + V0_inv
    b_vec <- crossprod(X, kappa - omega * z_adj) + V0_inv %*% b0

    cholA <- chol(A)
    beta <- backsolve(
      cholA,
      rnorm(p) + backsolve(cholA, b_vec, transpose = TRUE)
    )

    # Correct the finite-delta likelihood approximation after proposing beta.
    if (mh_adjust) {
      eta_new <- as.numeric(X %*% beta)
      log_alpha <- .plcox_mh_log_ratio(eta_all, eta_new, zeta, z_adj, dat$d, delta)
      mh_accepted[it] <- isTRUE(log(stats::runif(1)) < min(0, log_alpha))
      if (!mh_accepted[it]) beta <- beta_old
    }

    # Storage
    if (it > burn && (it - burn) %% thin == 0) {
      beta_draws[(it - burn) / thin, ] <- as.numeric(beta)
    }

    if (verbose) pb$tick()
  }

  beta_draws <- backtransform_beta(
    beta_draws = beta_draws,
    standardization = std_info
  )

  return(list(beta         = beta_draws,
              u            = NULL,
              sigma2       = NULL,
              colnames     = colnames(X),
              group_levels = NULL,
              mh_adjust = mh_adjust,
              mh_accepted = mh_accepted,
              mh_acceptance = if (mh_adjust) mean(mh_accepted) else NA_real_,
              mh_acceptance_postburn = if (mh_adjust) mean(mh_accepted[seq.int(burn + 1L, n_iter)]) else NA_real_,
              initial_values = initial_values
  ))
}

#' Fit the PL-Cox model with log-normal frailty
#'
#' Internal fitting routine for the PL-Cox model with group-specific frailty.
#'
#' @inheritParams plcox_fixed_fit
#' @param a_sig,b_sig Hyperparameters for the frailty variance prior.
#'
#' @return A list containing posterior samples and supporting information.
#'
#' @keywords internal
plcox_frailty_fit <- function(formula, data,
                              delta = 100.0,
                              prior_mean = NULL, prior_var = 100,
                              a_sig = 0.01, b_sig = 0.01,
                              n_iter = 2000, burn = 1000, thin = 1,
                              standardize = TRUE,
                              init = NULL,
                              verbose = FALSE, mh_adjust = FALSE,
                              pg_normal_threshold = 50) {
  .validate_pg_normal_threshold_plcox(pg_normal_threshold)

  # --- 1. Parse Formula and Extract Data ---
  fb <- lme4::findbars(formula)
  if (length(fb) == 0) stop("No random effects found in formula.")

  fixed_formula <- lme4::nobars(formula)
  mf <- model.frame(fixed_formula, data)
  Y <- model.response(mf)
  if (!inherits(Y, "Surv")) {
    stop("The response variable must be a Surv(time, status) object.")
  }
  X <- model.matrix(fixed_formula, data)

  std_info <- standardize_design(
    X = X,
    standardize = standardize,
    center = TRUE
  )

  X <- std_info$X

  # Extract grouping factor for the shared frailty.
  group_var <- as.character(fb[[1]][[3]])
  group_factor <- as.factor(data[[group_var]])
  group_levels <- levels(group_factor)
  group_id <- as.integer(group_factor)
  n_groups <- length(group_levels)

  if (anyNA(group_id)) {
    stop("Missing values are not allowed in the frailty grouping variable.")
  }

  # Build lightweight cumulative-risk-set indices.  Unlike build_pl_from_surv(),
  # this does not materialize risk_sets/member_of lists.
  n <- nrow(X)
  p <- ncol(X)
  dat <- .build_pl_cumulative_index(Y[, 1], Y[, 2])
  num_t <- length(dat$event_times)

  # Sort observations once in decreasing time: risk sets become prefixes.
  ord_time <- rev(dat$ord_time)
  X <- X[ord_time, , drop=FALSE]
  dat$d <- dat$d[ord_time]
  dat$event_index_i <- dat$event_index_i[ord_time]
  risk_end <- n - dat$risk_start + 1L
  group_id <- group_id[ord_time]
  # rowsum(reorder=FALSE) returns groups in this fixed first-seen order.
  present_groups <- unique(group_id)
  group_stats <- matrix(0, nrow=n_groups, ncol=p + 2L)

  # --- 2. Setup Priors ---
  b0 <- if (is.null(prior_mean)) rep(0, p) else prior_mean
  V0_inv <- as.matrix(Matrix::Diagonal(x = rep(1 / prior_var, p)))

  # --- Initialization ---
  init <- validate_init(
    init = init,
    p = p,
    has_frailty = TRUE,
    n_groups = n_groups
  )

  beta_supplied <- !is.null(init) && !is.null(init$beta)
  frailty_supplied <- !is.null(init) && !is.null(init$frailty)
  frailty_var_supplied <- !is.null(init) && !is.null(init$frailty_var)

  if (beta_supplied) {
    beta_init_original <- as.numeric(init$beta)
  } else {
    beta_init_original <- rep(0, p)
  }
  names(beta_init_original) <- colnames(X)

  beta_init_internal <- transform_initial_beta(
    beta = beta_init_original,
    standardization = std_info
  )
  names(beta_init_internal) <- colnames(X)

  if (frailty_supplied) {
    u_init <- as.numeric(init$frailty)
  } else {
    u_init <- rep(0, n_groups)
  }
  names(u_init) <- group_levels

  if (frailty_var_supplied) {
    sigma2_init <- as.numeric(init$frailty_var)
  } else {
    sigma2_init <- 1.0
  }

  beta <- beta_init_internal
  u <- u_init
  sigma2 <- sigma2_init
  Z_t <- numeric(num_t)
  omega <- numeric(n)

  initial_values <- list(
    original = list(
      beta = beta_init_original,
      frailty = u_init,
      frailty_var = sigma2_init
    ),
    internal = list(
      beta = beta_init_internal,
      frailty = u_init,
      frailty_var = sigma2_init
    ),
    supplied = list(
      beta = beta_supplied,
      frailty = frailty_supplied,
      frailty_var = frailty_var_supplied
    )
  )

  # Storage for MCMC samples
  n_save <- floor((n_iter - burn) / thin)
  beta_draws <- matrix(0, nrow = n_save, ncol = p)
  u_draws <- matrix(0, nrow = n_save, ncol = n_groups)
  sigma2_draws <- numeric(n_save)
  colnames(beta_draws) <- colnames(X)
  colnames(u_draws) <- group_levels

  # --- 3. Gibbs Sampler ---
  # Progress includes burn-in and retained sampling iterations.
  if (verbose) {
    pb <- progress::progress_bar$new(
      format="PL-Cox [:bar] :current/:total :percent | elapsed: :elapsed | ETA: :eta",
      total=n_iter, clear=FALSE, show_after=0
    )
    pb$tick(0)
    on.exit(if (!pb$finished) pb$terminate(), add=TRUE)
  }

  mh_accepted <- rep(NA, n_iter)
  for (it in seq_len(n_iter)) {
    beta_old <- beta
    u_old <- u

    # -- Step A: PL exponential/Gamma expansion -------------------------------
    eta_all <- as.numeric(X %*% beta) + u[group_id]
    exp_eta <- exp(eta_all)

    # Prefix sums include all observations tied at each event time.
    risk_sum <- cumsum(exp_eta)
    denom_t <- risk_sum[risk_end]

    if (any(!is.finite(denom_t)) || any(denom_t <= 0)) {
      stop("Non-finite or non-positive PL risk-set denominator encountered.")
    }

    # Generate all Gamma latent variables in one call.
    Z_t <- rgamma(num_t, shape=dat$e_counts, rate=denom_t)

    # zeta_i = sum_{r: t_r <= time_i} Z_r, computed exactly by cumulative sum.
    cum_Z <- c(0, cumsum(Z_t))
    zeta <- cum_Z[dat$event_index_i + 1L]

    # -- Step B: Sample Polya-Gamma latent variables --------------------------
    z_adj <- log(pmax(zeta, 1e-12)) - log(delta)
    psi <- eta_all + z_adj
    omega <- .rpg_plcox(
      h = dat$d + delta,
      z = psi,
      threshold = pg_normal_threshold
    )

    # -- Step C: Exact Gaussian block update via Schur complement -------------
    # Reuse the weighted design matrix and combine all group sums.
    WX <- omega * X
    kappa_adj <- (dat$d - delta) / 2 - omega * z_adj
    group_stats[present_groups, ] <- rowsum(
      cbind(omega, WX, kappa_adj), group=group_id, reorder=FALSE
    )

    A_fixed <- crossprod(X, WX) + V0_inv
    A_rand_diag <- group_stats[, 1L] + (1 / sigma2)
    A_off <- t(group_stats[, 1L + seq_len(p), drop=FALSE])
    b_fixed <- as.numeric(crossprod(X, kappa_adj) + V0_inv %*% b0)
    b_rand <- group_stats[, p + 2L]

    # With joint precision A = [B C; C' D] and diagonal D, sample from the
    # exact same joint Gaussian as the full block update without factorizing
    # the (p + G)-dimensional matrix.  First draw beta from its marginal using
    # the Schur complement S = B - C D^{-1} C'.
    D_inv <- 1 / A_rand_diag
    A_off_Dinv <- A_off * rep(D_inv, each = p)
    S <- A_fixed - tcrossprod(A_off_Dinv, A_off)
    S <- 0.5 * (S + t(S))
    rhs_schur <- b_fixed - as.numeric(A_off_Dinv %*% b_rand)

    cholS <- chol(S)
    mu_beta <- backsolve(
      cholS,
      forwardsolve(t(cholS), rhs_schur)
    )
    beta <- as.numeric(
      mu_beta + backsolve(cholS, rnorm(p))
    )

    # Then draw conditionally independent iid frailties u | beta.
    mean_u <- D_inv * (
      b_rand - as.numeric(crossprod(A_off, beta))
    )
    u <- rnorm(
      n_groups,
      mean = mean_u,
      sd = sqrt(D_inv)
    )

    # Accept/reject beta and u together, keeping Z and omega fixed.
    if (mh_adjust) {
      eta_new <- as.numeric(X %*% beta) + u[group_id]
      log_alpha <- .plcox_mh_log_ratio(eta_all, eta_new, zeta, z_adj, dat$d, delta)
      mh_accepted[it] <- isTRUE(log(stats::runif(1)) < min(0, log_alpha))
      if (!mh_accepted[it]) {
        beta <- beta_old
        u <- u_old
      }
    }

    # -- Step D: Sample frailty variance --------------------------------------
    shape_post <- a_sig + (n_groups / 2)
    rate_post <- b_sig + (sum(u^2) / 2)
    sigma2 <- 1 / rgamma(1, shape = shape_post, rate = rate_post)

    # -- Step E: Store draws after burn-in and thinning -----------------------
    if (it > burn && (it - burn) %% thin == 0) {
      idx_save <- (it - burn) / thin
      beta_draws[idx_save, ] <- beta
      u_draws[idx_save, ] <- u
      sigma2_draws[idx_save] <- sigma2
    }

    if (verbose) pb$tick()
  }

  beta_draws <- backtransform_beta(
    beta_draws = beta_draws,
    standardization = std_info
  )

  return(list(
    beta = beta_draws,
    u = u_draws,
    sigma2 = sigma2_draws,
    colnames = colnames(X),
    group_levels = group_levels,
    mh_adjust = mh_adjust,
    mh_accepted = mh_accepted,
    mh_acceptance = if (mh_adjust) mean(mh_accepted) else NA_real_,
    mh_acceptance_postburn = if (mh_adjust) mean(mh_accepted[seq.int(burn + 1L, n_iter)]) else NA_real_,
    initial_values = initial_values
  ))
}

#' Fit a Bayesian Cox model via the PL-Cox likelihood
#'
#' Fits a Bayesian Cox regression model based on the PL-Cox likelihood using
#' Gibbs sampling. The acronym "PL" reflects both the Cox partial likelihood
#' and the Plackett-Luce model for rank-ordered data.
#'
#' @param formula A formula with a `Surv()` response. A frailty term of the form
#'   `(1 | group)` may be included.
#' @param data A data frame.
#' @param delta Positive approximation parameter used in the PL-Cox model.
#'   The default is 100.
#' @param prior_mean Prior mean vector for regression coefficients.
#' @param prior_var Prior variance for regression coefficients.
#' @param a_sig,b_sig Hyperparameters for the frailty variance prior.
#' @param n_iter Total number of MCMC iterations.
#' @param burn Number of burn-in iterations.
#' @param thin Thinning interval.
#' @param standardize Logical; whether to center and scale non-intercept
#'   covariates before fitting. The default is \code{TRUE}.
#' @param init Initial values for the MCMC sampler. For multiple chains,
#'   a list of chain-specific initial-value lists may be supplied.
#' @param chains Number of MCMC chains. Default is 1.
#' @param seed Optional random seed for reproducible MCMC sampling.
#' @param parallel Logical; whether multiple chains should be run in parallel.
#' @param cores Number of CPU cores used when \code{parallel = TRUE}.
#' @param mh_adjust Logical; correct the finite-delta approximation by MH?
#'   Gaussian PG approximation error is not corrected.
#'   The default is `FALSE`.
#' @param pg_normal_threshold Use the moment-matched Gaussian approximation
#'   when the PG shape parameter is strictly greater than this threshold.
#'   Set to `Inf` to use `pgdraw::pgdraw()` for all PG draws.
#'   The default is 50.
#' @param verbose Logical; display a progress bar (requires progress)?
#' @param intercept Logical; whether to include an intercept in the PL-Cox
#'   working model. The default is \code{FALSE}. This argument overrides the
#'   intercept specification in \code{formula}.
#' @details
#' For PL-Cox, the intercept is excluded by default because the Cox partial
#' likelihood does not identify an intercept. Setting \code{intercept = TRUE}
#' is retained for sensitivity analyses of the finite-\code{delta}
#' approximation.
#'
#' PG shapes larger than \code{pg_normal_threshold} are generated using a
#' moment-matched Gaussian approximation. Otherwise,
#' \code{pgdraw::pgdraw()} is used. This threshold is separate from
#' \code{delta}, which controls the negative-binomial approximation.
#' The Gaussian approximation is not corrected by \code{mh_adjust}.
#'
#' The default value \code{delta = 100} is intended to provide stable
#' regression inference while avoiding unnecessary computational cost.
#'
#' When \code{standardize = TRUE}, non-intercept covariates are centered
#' and scaled regardless of whether an intercept is included.
#'
#' @return An object of class `"plcox"`.
#'
#' @examples
#' \dontrun{
#' fit <- plcox(Surv(time, status) ~ x1 + x2, data = dat)
#' summary(fit)
#' plot(fit)
#' traceplot(fit)
#' }
#'
#' @export
plcox <- function(formula, data,
                  delta = 100.0,
                  prior_mean = NULL, prior_var = 100,
                  a_sig = 0.01, b_sig = 0.01,
                  n_iter = 2000, burn = 1000, thin = 1,
                  standardize = TRUE,
                  init = NULL,
                  chains = 1L,
                  seed = NULL,
                  parallel = FALSE,
                  cores = 1L,
                  verbose = FALSE,
                  intercept = FALSE, mh_adjust = FALSE,
                  pg_normal_threshold = 50) {
  .validate_pg_normal_threshold_plcox(pg_normal_threshold)

  if (!is.numeric(chains) ||
      length(chains) != 1L ||
      is.na(chains) ||
      !is.finite(chains) ||
      chains < 1 ||
      chains != floor(chains)) {
    stop("`chains` must be a single positive integer.")
  }

  if (!is.numeric(delta) ||
      length(delta) != 1L ||
      is.na(delta) ||
      !is.finite(delta) ||
      delta <= 0) {
    stop("`delta` must be a single positive finite numeric value.")
  }

  if (!is.logical(intercept) ||
      length(intercept) != 1L ||
      is.na(intercept)) {
    stop("`intercept` must be TRUE or FALSE.")
  }

  formula_used <- if (intercept) {
    stats::update(formula, . ~ . + 1)
  } else {
    stats::update(formula, . ~ . - 1)
  }

  has_frailty <- any(grepl("\\|", format(formula_used)))

  if (has_frailty) {
    fit_fun <- "plcox_frailty_fit"

    fit_args <- list(
      formula = formula_used,
      data = data,
      delta = delta,
      prior_mean = prior_mean,
      prior_var = prior_var,
      a_sig = a_sig,
      b_sig = b_sig,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      standardize = standardize,
      verbose = verbose,
      mh_adjust = mh_adjust,
      pg_normal_threshold = pg_normal_threshold
    )

    chain_run <- run_mcmc_chains(
      fit_fun_name = fit_fun,
      fit_args = fit_args,
      chains = chains,
      parallel = parallel,
      cores = cores,
      init = init,
      seed = seed
    )
  } else {
    fit_fun <- "plcox_fixed_fit"

    fit_args <- list(
      formula = formula_used,
      data = data,
      delta = delta,
      prior_mean = prior_mean,
      prior_var = prior_var,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      standardize = standardize,
      verbose = verbose,
      mh_adjust = mh_adjust,
      pg_normal_threshold = pg_normal_threshold
    )

    chain_run <- run_mcmc_chains(
      fit_fun_name = fit_fun,
      fit_args = fit_args,
      chains = chains,
      parallel = parallel,
      cores = cores,
      init = init,
      seed = seed
    )
  }

  res <- combine_mcmc_chains(
    chain_run = chain_run,
    has_frailty = has_frailty
  )

  res$mh_adjust <- mh_adjust
  res$mh_acceptance <- vapply(chain_run$fits, function(x) x$mh_acceptance, numeric(1))
  res$mh_acceptance_postburn <- vapply(chain_run$fits, function(x) x$mh_acceptance_postburn, numeric(1))
  res$method <- "PL-Cox"
  res$has_frailty <- has_frailty
  res$call <- match.call()

  # Formula actually used for fitting
  res$formula <- formula_used

  # Original user-supplied formula
  res$input_formula <- formula

  res$intercept <- intercept
  res$delta <- delta
  res$pg_normal_threshold <- pg_normal_threshold
  res$n_iter <- n_iter
  res$burn <- burn
  res$thin <- thin
  res$standardize <- standardize

  class(res) <- c("plcox", "bayescoxrank")

  return(res)
}
