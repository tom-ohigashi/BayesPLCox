test_that("plcox rejects invalid intercept values", {

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      intercept = NA,
      n_iter = 40,
      burn = 20
    )
  )

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      intercept = 1,
      n_iter = 40,
      burn = 20
    )
  )

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      intercept = c(TRUE, FALSE),
      n_iter = 40,
      burn = 20
    )
  )
})


test_that("plcox rejects invalid chain and delta values", {

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      chains = 0,
      n_iter = 40,
      burn = 20
    )
  )

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      delta = 0,
      n_iter = 40,
      burn = 20
    )
  )

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      delta = -1,
      n_iter = 40,
      burn = 20
    )
  )
})

test_that("plcox rejects non-integer chain counts", {

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      chains = 1.5,
      n_iter = 40,
      burn = 20
    )
  )

  expect_error(
    plcox(
      survival::Surv(time, status) ~ x1 + x2,
      data = test_dat,
      chains = NA,
      n_iter = 40,
      burn = 20
    )
  )
})
