# GPL-Cox optimizations for source-based, single-chain fitting.
# PG shape is zeta (there is no delta parameter in GPL).
# Normal PG approximation is used only above pg_normal_threshold.
.rpg_normal_gplcox <- function(h, z) {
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

# GPL-Cox PG random generator (version 0.5.0 candidate).
# ``legacy`` is the 0.4.1 implementation and preserves its RNG call order.
# ``hybrid`` uses pgdraw for small shapes, BayesLogit for intermediate shapes,
# and the original moment-matched normal approximation for large shapes.
.rpg_gplcox <- function(h, z, threshold=50,
                        pg_sampler="hybrid", pg_rpg_threshold=13) {
  if (length(h) != length(z)) stop("h and z must have the same length.")
  if (anyNA(h) || anyNA(z) || any(!is.finite(h)) ||
      any(!is.finite(z)) || any(h < 0)) {
    stop("PG shape h must be finite and non-negative; tilt z must be finite.")
  }
  omega <- numeric(length(h))
  large <- h > threshold
  positive <- h > 0 & !large

  if (pg_sampler == "legacy") {
    # Preserve precisely the order of RNG calls in BayesPLCox 0.4.1.
    if (any(large)) {
      omega[large] <- .rpg_normal_gplcox(h[large], z[large])
    }
    if (any(positive)) {
      omega[positive] <- pgdraw::pgdraw(b=h[positive], c=z[positive])
    }
    return(omega)
  }

  # Matching the order used in the validated 0.4.1 hybrid-B pilot.
  use_pgdraw <- positive & h <= pg_rpg_threshold
  use_rpg <- positive & h > pg_rpg_threshold
  if (any(use_pgdraw)) {
    omega[use_pgdraw] <- pgdraw::pgdraw(b=h[use_pgdraw], c=z[use_pgdraw])
  }
  if (any(use_rpg)) {
    omega[use_rpg] <- BayesLogit::rpg(
      num=sum(use_rpg), h=h[use_rpg], z=z[use_rpg]
    )
  }
  if (any(large)) {
    omega[large] <- .rpg_normal_gplcox(h[large], z[large])
  }
  omega
}

# Validate once per fitted model, not at every MCMC iteration.
.validate_gpl_pg_controls <- function(pg_normal_threshold, pg_sampler,
                                      pg_rpg_threshold) {
  if (!is.numeric(pg_normal_threshold) || length(pg_normal_threshold) != 1L ||
      is.na(pg_normal_threshold) || pg_normal_threshold < 0) {
    stop("pg_normal_threshold must be a non-negative number (Inf allowed).")
  }
  if (!is.numeric(pg_rpg_threshold) || length(pg_rpg_threshold) != 1L ||
      !is.finite(pg_rpg_threshold) || pg_rpg_threshold < 0) {
    stop("pg_rpg_threshold must be a finite non-negative number.")
  }
  match.arg(pg_sampler, c("hybrid", "legacy"))
}

# Rows are pre-sorted in decreasing observed time. Event times remain ascending.
.sample_Z_gplcox_fast <- function(eta, risk_end) {
  # log(1 - plogis(eta)) computed without rounding plogis(eta) to one.
  log1m_theta <- -pmax(eta, 0) - log1p(exp(-abs(eta)))
  log_risk <- cumsum(log1m_theta)
  prob <- -expm1(log_risk[risk_end])
  prob <- pmin(pmax(prob, 1e-10), 1 - 1e-10)
  1 + stats::rgeom(length(prob), prob=prob)
}

#' Fit the GPL-Cox model without frailty
#'
#' Internal fitting routine for the GPL-Cox model with fixed effects only.
#'
#' @param formula A formula with a `Surv()` response.
#' @param data A data frame.
#' @param prior_mean Prior mean vector for regression coefficients.
#' @param prior_var Prior variance for regression coefficients.
#' @param n_iter Total number of MCMC iterations.
#' @param burn Number of burn-in iterations.
#' @param thin Thinning interval.
#' @param standardize Logical; standardize covariates except the intercept.
#' @param init Optional initial values for the MCMC sampler.
#' @param pg_normal_threshold Shapes greater than this value use the
#'   moment-matched Gaussian approximation. Default 100 for GPL-Cox; use
#'   `Inf` to disable this Gaussian approximation.
#' @param pg_sampler GPL-Cox PG generation method. `"hybrid"` (default)
#'   uses pgdraw for small shapes, BayesLogit for intermediate shapes, and a
#'   Gaussian approximation for shapes above `pg_normal_threshold`.
#'   `"legacy"` reproduces the 0.4.1 generator selection and RNG call order
#'   (pgdraw up to `pg_normal_threshold`, Gaussian approximation above).
#' @param pg_rpg_threshold For `pg_sampler="hybrid"`, shapes up to and including
#'   this value use pgdraw; larger positive shapes up to
#'   `pg_normal_threshold` use BayesLogit. Default 13; finite non-negative.
#' @param verbose Logical; display a progress bar (requires progress)?
#'
#' @return A list containing posterior samples and supporting information.
#'
#' @keywords internal
gplcox_fixed_fit <- function(formula, data,
                             prior_mean = NULL, prior_var = 100,
                             n_iter = 4000, burn = 2000, thin = 1,
                             standardize = TRUE,
                             init = NULL,
                             verbose = FALSE, pg_normal_threshold = 100,
                             pg_sampler = "hybrid", pg_rpg_threshold = 13) {
  pg_sampler <- .validate_gpl_pg_controls(
    pg_normal_threshold, pg_sampler, pg_rpg_threshold
  )

  mf <- model.frame(formula, data = data)
  Y <- model.response(mf)
  if (!inherits(Y, "Surv")) {
    stop("The response variable must be a Surv(time, status) object.")
  }
  X <- model.matrix(formula, data = mf)

  std_info <- standardize_design(
    X = X,
    standardize = standardize
  )
  X <- std_info$X

  # Compact cumulative GPL risk-set representation.  This avoids materializing
  # the full R_sets/E_sets lists during fitting.
  dat <- .build_gpl_cumulative_index(Y[, 1], Y[, 2], X)
  X <- dat$X
  n <- nrow(X)
  p <- ncol(X)
  d <- rev(dat$d)
  reverse_rows <- rev(seq_len(n))
  risk_end <- n - dat$risk_start + 1L
  event_index_i <- rev(dat$event_index_i)
  X <- X[reverse_rows, , drop=FALSE]

  b0 <- if (is.null(prior_mean)) rep(0, p) else as.numeric(prior_mean)
  V0_inv <- diag(1 / prior_var, p)

  # --- Initialization -------------------------------------------------------
  init <- validate_init(
    init = init,
    p = p,
    has_frailty = FALSE
  )

  beta_supplied <- !is.null(init) && !is.null(init$beta)
  beta_init_original <- if (beta_supplied) {
    as.numeric(init$beta)
  } else {
    rep(0, p)
  }
  names(beta_init_original) <- colnames(X)

  beta_init_internal <- transform_initial_beta(
    beta = beta_init_original,
    standardization = std_info
  )
  names(beta_init_internal) <- colnames(X)
  beta <- beta_init_internal

  initial_values <- list(
    original = list(beta = beta_init_original),
    internal = list(beta = beta_init_internal),
    supplied = list(beta = beta_supplied)
  )

  # --- Storage --------------------------------------------------------------
  n_save <- floor((n_iter - burn) / thin)
  beta_draws <- matrix(NA_real_, nrow = n_save, ncol = p)
  colnames(beta_draws) <- colnames(X)

  # --- Gibbs sampler --------------------------------------------------------
  if (verbose) {
    pb <- progress::progress_bar$new(
      format="GPL-Cox [:bar] :current/:total :percent | elapsed: :elapsed | ETA: :eta",
      total=n_iter, clear=FALSE, show_after=0
    )
    pb$tick(0)
    on.exit(if (!pb$finished) pb$terminate(), add=TRUE)
  }

  for (it in seq_len(n_iter)) {

    # Z | theta: prefix sums on pre-sorted rows, then vectorized geometric draws.
    eta <- as.numeric(X %*% beta)
    Z <- .sample_Z_gplcox_fast(eta, risk_end)
    cum_Z <- c(0, cumsum(Z))
    zeta <- cum_Z[event_index_i + 1L]

    kappa <- d - 0.5 * zeta
    if (any(!is.finite(kappa))) stop("Non-finite GPL latent counts.")

    # omega | beta, Z (Polya-Gamma; skip observations with zeta_i = 0).
    omega <- .rpg_gplcox(
      zeta, eta, threshold=pg_normal_threshold,
      pg_sampler=pg_sampler, pg_rpg_threshold=pg_rpg_threshold
    )

    # beta | omega, Z.  Compute X' Omega X directly without constructing the
    # n x n diagonal Omega matrix.
    A <- crossprod(X, omega * X) + V0_inv
    A <- 0.5 * (A + t(A))
    b <- as.numeric(crossprod(X, kappa) + V0_inv %*% b0)

    # Sample from the precision Cholesky factor without forming an inverse.
    cholA <- chol(A)
    beta <- as.numeric(backsolve(
      cholA, rnorm(p) + backsolve(cholA, b, transpose=TRUE)
    ))

    if (verbose) pb$tick()

    if (it > burn && ((it - burn) %% thin == 0L)) {
      beta_draws[(it - burn) / thin, ] <- beta
    }
  }

  beta_draws <- backtransform_beta(
    beta_draws = beta_draws,
    standardization = std_info
  )

  list(
    beta = beta_draws,
    u = NULL,
    sigma2 = NULL,
    colnames = colnames(X),
    group_levels = NULL,
    time = dat$time,
    status = dat$status,
    X = dat$X,
    ord = dat$ord,
    event_times = dat$event_times,
    risk_start = dat$risk_start,
    event_index_i = dat$event_index_i,
    d_obs = dat$event_counts,
    group_id_ord = NULL,
    pg_normal_threshold = pg_normal_threshold,
    pg_sampler = pg_sampler,
    pg_rpg_threshold = pg_rpg_threshold,
    initial_values = initial_values
  )
}

#' Fit the GPL-Cox model with frailty
#'
#' Internal fitting routine for the GPL-Cox model with group-specific frailty.
#'
#' @inheritParams gplcox_fixed_fit
#' @param a_sig,b_sig Hyperparameters for the frailty variance prior.
#'
#' @return A list containing posterior samples and supporting information.
#'
#' @keywords internal
gplcox_frailty_fit <- function(formula, data,
                               prior_mean = NULL, prior_var = 100,
                               a_sig = 0.01, b_sig = 0.01,
                               n_iter = 4000, burn = 2000, thin = 1,
                               standardize = TRUE,
                               init = NULL,
                               verbose = FALSE, pg_normal_threshold = 100,
                             pg_sampler = "hybrid", pg_rpg_threshold = 13) {
  pg_sampler <- .validate_gpl_pg_controls(
    pg_normal_threshold, pg_sampler, pg_rpg_threshold
  )

  # --- 1. Parse formula and extract data ------------------------------------
  fb <- lme4::findbars(formula)
  if (length(fb) == 0) {
    stop("No random effects found in formula.")
  }

  fixed_formula <- lme4::nobars(formula)
  mf <- model.frame(fixed_formula, data)
  Y <- model.response(mf)
  if (!inherits(Y, "Surv")) {
    stop("The response variable must be a Surv(time, status) object.")
  }
  X <- model.matrix(fixed_formula, data)

  std_info <- standardize_design(
    X = X,
    standardize = standardize
  )
  X <- std_info$X

  # Shared-frailty grouping factor.
  group_var <- as.character(fb[[1]][[3]])
  group_factor <- as.factor(data[[group_var]])
  group_levels <- levels(group_factor)
  group_id <- as.integer(group_factor)
  n_groups <- length(group_levels)

  if (anyNA(group_id)) {
    stop("Missing values are not allowed in the frailty grouping variable.")
  }

  # Compact cumulative GPL risk-set representation.
  dat <- .build_gpl_cumulative_index(Y[, 1], Y[, 2], X)
  X_ord <- dat$X
  n <- nrow(X_ord)
  p <- ncol(X_ord)
  d <- rev(dat$d)
  reverse_rows <- rev(seq_len(n))
  risk_end <- n - dat$risk_start + 1L
  event_index_i <- rev(dat$event_index_i)
  group_id_ord <- group_id[dat$ord]
  X_ord <- X_ord[reverse_rows, , drop=FALSE]
  group_id_work <- group_id_ord[reverse_rows]
  present_groups <- unique(group_id_work)
  group_stats <- matrix(0, nrow=n_groups, ncol=p + 2L)

  # --- 2. Priors and initialization ----------------------------------------
  b0 <- if (is.null(prior_mean)) rep(0, p) else as.numeric(prior_mean)
  V0_inv <- diag(1 / prior_var, p)

  init <- validate_init(
    init = init,
    p = p,
    has_frailty = TRUE,
    n_groups = n_groups
  )

  beta_supplied <- !is.null(init) && !is.null(init$beta)
  frailty_supplied <- !is.null(init) && !is.null(init$frailty)
  frailty_var_supplied <- !is.null(init) && !is.null(init$frailty_var)

  beta_init_original <- if (beta_supplied) {
    as.numeric(init$beta)
  } else {
    rep(0, p)
  }
  names(beta_init_original) <- colnames(X)

  beta_init_internal <- transform_initial_beta(
    beta = beta_init_original,
    standardization = std_info
  )
  names(beta_init_internal) <- colnames(X)

  u_init <- if (frailty_supplied) {
    as.numeric(init$frailty)
  } else {
    rep(0, n_groups)
  }
  names(u_init) <- group_levels

  sigma2_init <- if (frailty_var_supplied) {
    as.numeric(init$frailty_var)
  } else {
    1.0
  }

  beta <- beta_init_internal
  u <- u_init
  sigma2 <- sigma2_init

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

  # Storage.
  n_save <- floor((n_iter - burn) / thin)
  beta_draws <- matrix(0, nrow = n_save, ncol = p)
  u_draws <- matrix(0, nrow = n_save, ncol = n_groups)
  sigma2_draws <- numeric(n_save)
  colnames(beta_draws) <- colnames(X_ord)
  colnames(u_draws) <- group_levels

  # --- 3. Gibbs sampler -----------------------------------------------------
  if (verbose) {
    pb <- progress::progress_bar$new(
      format="GPL-Cox [:bar] :current/:total :percent | elapsed: :elapsed | ETA: :eta",
      total=n_iter, clear=FALSE, show_after=0
    )
    pb$tick(0)
    on.exit(if (!pb$finished) pb$terminate(), add=TRUE)
  }

  for (it in seq_len(n_iter)) {

    # -- Step A: GPL geometric augmentation ---------------------------------
    eta <- as.numeric(X_ord %*% beta) + u[group_id_work]
    Z <- .sample_Z_gplcox_fast(eta, risk_end)
    cum_Z <- c(0, cumsum(Z))
    zeta <- cum_Z[event_index_i + 1L]
    kappa <- d - 0.5 * zeta
    if (any(!is.finite(kappa))) stop("Non-finite GPL latent counts.")

    # -- Step B: Polya-Gamma augmentation -----------------------------------
    omega <- .rpg_gplcox(
      zeta, eta, threshold=pg_normal_threshold,
      pg_sampler=pg_sampler, pg_rpg_threshold=pg_rpg_threshold
    )

    # -- Step C: Exact Gaussian block update via Schur complement ------------
    # Joint precision A = [B C; C' D].  For iid shared frailties, D is
    # diagonal, so the same joint Gaussian can be sampled using the Schur
    # complement without factorizing the full (p + G) matrix.
    WX <- omega * X_ord
    group_stats[present_groups, ] <- rowsum(
      cbind(omega, WX, kappa), group=group_id_work, reorder=FALSE
    )
    B <- crossprod(X_ord, WX) + V0_inv
    B <- 0.5 * (B + t(B))
    D_diag <- group_stats[, 1L] + 1 / sigma2
    C <- t(group_stats[, 1L + seq_len(p), drop=FALSE])
    b_beta <- as.numeric(crossprod(X_ord, kappa) + V0_inv %*% b0)
    b_u <- group_stats[, p + 2L]

    D_inv <- 1 / D_diag
    C_Dinv <- C * rep(D_inv, each=p)
    S <- B - tcrossprod(C_Dinv, C)
    S <- 0.5 * (S + t(S))
    rhs_beta <- b_beta - as.numeric(C_Dinv %*% b_u)

    cholS <- chol(S)
    mean_beta <- backsolve(
      cholS,
      forwardsolve(t(cholS), rhs_beta)
    )
    beta <- as.numeric(
      mean_beta + backsolve(cholS, stats::rnorm(p))
    )

    # Conditional on beta, iid frailties are independent univariate normals.
    mean_u <- D_inv * (
      b_u - as.numeric(crossprod(C, beta))
    )
    u <- stats::rnorm(
      n_groups,
      mean = mean_u,
      sd = sqrt(D_inv)
    )

    # -- Step D: Frailty variance -------------------------------------------
    shape_post <- a_sig + n_groups / 2
    rate_post <- b_sig + sum(u^2) / 2
    sigma2 <- 1 / stats::rgamma(
      1,
      shape = shape_post,
      rate = rate_post
    )

    # -- Step E: Storage -----------------------------------------------------
    if (verbose) pb$tick()

    if (it > burn && ((it - burn) %% thin == 0L)) {
      idx_save <- (it - burn) / thin
      beta_draws[idx_save, ] <- beta
      u_draws[idx_save, ] <- u
      sigma2_draws[idx_save] <- sigma2
    }
  }

  beta_draws <- backtransform_beta(
    beta_draws = beta_draws,
    standardization = std_info
  )

  list(
    beta = beta_draws,
    u = u_draws,
    sigma2 = sigma2_draws,
    colnames = colnames(X_ord),
    group_levels = group_levels,
    time = dat$time,
    status = dat$status,
    X = dat$X,
    ord = dat$ord,
    event_times = dat$event_times,
    risk_start = dat$risk_start,
    event_index_i = dat$event_index_i,
    d_obs = dat$event_counts,
    group_id_ord = group_id_ord,
    pg_normal_threshold = pg_normal_threshold,
    pg_sampler = pg_sampler,
    pg_rpg_threshold = pg_rpg_threshold,
    initial_values = initial_values
  )
}

#' Fit a Bayesian Cox model via the GPL-Cox likelihood
#'
#' Fits a Bayesian Cox regression model based on the generalized Plackett-Luce
#' (GPL) likelihood using Gibbs sampling. The GPL-Cox model provides a generative
#' representation for tied event sets and can therefore be used for posterior
#' predictive checks of tie structures.
#'
#' @param formula A formula with a `Surv()` response. A frailty term of the form
#'   `(1 | group)` may be included.
#' @param data A data frame.
#' @param prior_mean Prior mean vector for regression coefficients.
#' @param prior_var Prior variance for regression coefficients.
#' @param a_sig,b_sig Hyperparameters for the frailty variance prior.
#' @param n_iter Total number of MCMC iterations.
#' @param burn Number of burn-in iterations.
#' @param thin Thinning interval.
#' @param standardize Logical; standardize covariates except the intercept.
#' @param init Initial values for the MCMC sampler. For multiple chains,
#'   a list of chain-specific initial-value lists may be supplied.
#' @param chains Number of MCMC chains. Default is 1.
#' @param seed Optional random seed for reproducible MCMC sampling.
#' @param parallel Logical; whether multiple chains should be run in parallel.
#' @param cores Number of CPU cores used when \code{parallel = TRUE}.
#' @param pg_normal_threshold Shapes greater than this value use the
#'   moment-matched Gaussian approximation. Default 100 for GPL-Cox; use
#'   `Inf` to disable this Gaussian approximation.
#' @param pg_sampler GPL-Cox PG generation method. `"hybrid"` (default)
#'   uses pgdraw for small shapes, BayesLogit for intermediate shapes, and a
#'   Gaussian approximation for shapes above `pg_normal_threshold`.
#'   `"legacy"` reproduces the 0.4.1 generator selection and RNG call order
#'   (pgdraw up to `pg_normal_threshold`, Gaussian approximation above).
#' @param pg_rpg_threshold For `pg_sampler="hybrid"`, shapes up to and including
#'   this value use pgdraw; larger positive shapes up to
#'   `pg_normal_threshold` use BayesLogit. Default 13; finite non-negative.
#' @param verbose Logical; display a progress bar (requires progress)?
#'
#' @return An object of class `"gplcox"`.
#'
#' @examples
#' \dontrun{
#' fit <- gplcox(Surv(time, status) ~ x1 + x2, data = dat)
#' summary(fit)
#' plot(fit)
#' traceplot(fit)
#' pp <- pp_check_tie.gplcox(fit)
#' plot(pp)
#' }
#'
#' @export
gplcox <- function(formula, data,
                   n_iter = 4000, burn = 2000, thin = 1,
                   prior_mean = NULL, prior_var = 100,
                   a_sig = 0.01, b_sig = 0.01,
                   standardize = TRUE,
                   init = NULL,
                   chains = 1L,
                   seed = NULL,
                   parallel = FALSE,
                   cores = 1L,
                   verbose = FALSE, pg_normal_threshold = 100,
                   pg_sampler = "hybrid", pg_rpg_threshold = 13) {
  pg_sampler <- .validate_gpl_pg_controls(
    pg_normal_threshold, pg_sampler, pg_rpg_threshold
  )
  has_frailty <- any(grepl("\\|", format(formula)))

  if (has_frailty) {
    fit_fun <- "gplcox_frailty_fit"

    fit_args <- list(
      formula = formula,
      data = data,
      prior_mean = prior_mean,
      prior_var = prior_var,
      a_sig = a_sig,
      b_sig = b_sig,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      standardize = standardize,
      verbose = verbose,
      pg_normal_threshold = pg_normal_threshold,
      pg_sampler = pg_sampler,
      pg_rpg_threshold = pg_rpg_threshold
    )
  } else {
    fit_fun <- "gplcox_fixed_fit"

    fit_args <- list(
      formula = formula,
      data = data,
      prior_mean = prior_mean,
      prior_var = prior_var,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      standardize = standardize,
      verbose = verbose,
      pg_normal_threshold = pg_normal_threshold,
      pg_sampler = pg_sampler,
      pg_rpg_threshold = pg_rpg_threshold
    )
  }

  # Run MCMC chains
  chain_run <- run_mcmc_chains(
    fit_fun_name = fit_fun,
    fit_args = fit_args,
    chains = chains,
    parallel = parallel,
    cores = cores,
    init = init,
    seed = seed
  )

  # Combine chains
  res <- combine_mcmc_chains(
    chain_run = chain_run,
    has_frailty = has_frailty
  )

  # Model information
  res$method <- "GPL-Cox"
  res$has_frailty <- has_frailty
  res$call <- match.call()
  res$formula <- formula
  res$n_iter <- n_iter
  res$burn <- burn
  res$thin <- thin
  res$standardize <- standardize
  res$pg_normal_threshold <- pg_normal_threshold
  res$pg_sampler <- pg_sampler
  res$pg_rpg_threshold <- pg_rpg_threshold

  class(res) <- c("gplcox", "bayescoxrank")

  return(res)}
