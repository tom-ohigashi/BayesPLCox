test_that("PL-Cox standardization can center covariates without an intercept", {

  X <- model.matrix(
    ~ x1 + x2 - 1,
    data = test_dat
  )

  std <- standardize_design(
    X = X,
    standardize = TRUE,
    center = TRUE
  )

  expect_false(std$has_intercept)

  expect_equal(
    as.numeric(colMeans(std$X)),
    c(0, 0),
    tolerance = 1e-12
  )

  expect_equal(
    as.numeric(apply(std$X, 2, sd)),
    c(1, 1),
    tolerance = 1e-12
  )
})

test_that("default standardization retains scale-only behavior without intercept", {

  X <- model.matrix(
    ~ x1 + x2 - 1,
    data = test_dat
  )

  std <- standardize_design(
    X = X,
    standardize = TRUE
  )

  expect_false(std$has_intercept)

  expect_equal(
    unname(std$x_center),
    c(0, 0)
  )
})
