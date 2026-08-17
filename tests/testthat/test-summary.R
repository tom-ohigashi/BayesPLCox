test_that("summary respects the requested credible interval level", {

  fit <- plcox(
    survival::Surv(time, status) ~ x1 + x2,
    data = test_dat,
    chains = 2,
    n_iter = 60,
    burn = 20,
    seed = 123,
    parallel = FALSE
  )

  s90 <- summary(fit, level = 0.90)
  s95 <- summary(fit, level = 0.95)

  # Requested levels are stored correctly
  expect_equal(s90$level, 0.90)
  expect_equal(s95$level, 0.95)

  # Identify interval columns without hard-coding the full column names
  lower90_name <- grep(
    "^Lower",
    names(s90$coefficients),
    value = TRUE
  )

  upper90_name <- grep(
    "^Upper",
    names(s90$coefficients),
    value = TRUE
  )

  lower95_name <- grep(
    "^Lower",
    names(s95$coefficients),
    value = TRUE
  )

  upper95_name <- grep(
    "^Upper",
    names(s95$coefficients),
    value = TRUE
  )

  # There should be exactly one lower and one upper interval column
  expect_length(lower90_name, 1)
  expect_length(upper90_name, 1)
  expect_length(lower95_name, 1)
  expect_length(upper95_name, 1)

  # A 95% credible interval should contain the corresponding 90% interval
  expect_true(
    all(
      s95$coefficients[[lower95_name]] <=
        s90$coefficients[[lower90_name]]
    )
  )

  expect_true(
    all(
      s95$coefficients[[upper95_name]] >=
        s90$coefficients[[upper90_name]]
    )
  )
})
