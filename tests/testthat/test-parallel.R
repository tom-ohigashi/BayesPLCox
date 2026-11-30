test_that("parallel and serial PL-Cox runs are reproducible", {

  n_cores <- parallel::detectCores(logical = TRUE)

  skip_if(
    is.na(n_cores) || n_cores < 2,
    "At least two CPU cores are required for this test."
  )

  fit_serial <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 2,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  fit_parallel <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 2,
    n_iter = 40,
    burn = 20,
    seed = 123,
    parallel = TRUE,
    cores = 2
  )

  expect_equal(
    fit_serial$beta,
    fit_parallel$beta,
    tolerance = 1e-12
  )

  expect_identical(
    fit_serial$chain_id,
    fit_parallel$chain_id
  )

  expect_equal(
    fit_parallel$n_chains,
    2L
  )
})
