test_that("plcox preserves chain-specific initial values", {

  init <- list(
    list(beta = c(x1 = 0.0, x2 = 0.0)),
    list(beta = c(x1 = 0.5, x2 = -0.5)),
    list(beta = c(x1 = -0.5, x2 = 0.5)),
    list(beta = c(x1 = 1.0, x2 = -1.0))
  )

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 4,
    init = init,
    standardize = FALSE,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  expect_equal(
    fit$initial_values[[1]]$original$beta,
    init[[1]]$beta
  )

  expect_equal(
    fit$initial_values[[2]]$original$beta,
    init[[2]]$beta
  )

  expect_equal(
    fit$initial_values[[3]]$original$beta,
    init[[3]]$beta
  )

  expect_equal(
    fit$initial_values[[4]]$original$beta,
    init[[4]]$beta
  )

  expect_true(
    all(vapply(
      fit$initial_values,
      function(x) isTRUE(x$supplied$beta),
      logical(1)
    ))
  )

  expect_equal(
    fit$initial_values[[1]]$internal$beta,
    init[[1]]$beta
  )
})


test_that("plcox transforms initial values under standardization", {

  init <- list(
    beta = c(x1 = 0.5, x2 = -0.5)
  )

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    init = init,
    standardize = TRUE,
    n_iter = 40,
    burn = 20,
    seed = 123
  )

  expect_equal(
    fit$initial_values[[1]]$original$beta,
    init$beta
  )

  expect_true(
    fit$initial_values[[1]]$supplied$beta
  )

  expect_false(
    isTRUE(all.equal(
      fit$initial_values[[1]]$internal$beta,
      init$beta
    ))
  )
})
