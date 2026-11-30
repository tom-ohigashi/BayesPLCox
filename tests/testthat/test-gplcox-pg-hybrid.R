test_that("GPL-Cox PG generator dispatches at both thresholds", {
  pg <- BayesPLCox:::.rpg_gplcox
  normal <- BayesPLCox:::.rpg_normal_gplcox

  # Small and intermediate branches: exactly the same draws under the same seed.
  set.seed(7701)
  a <- pg(rep(13, 12), rep(2, 12), threshold=50, pg_sampler="hybrid")
  set.seed(7701)
  b <- pgdraw::pgdraw(b=rep(13, 12), c=rep(2, 12))
  expect_identical(a, b)

  set.seed(7702)
  a <- pg(rep(14, 12), rep(2, 12), threshold=50, pg_sampler="hybrid")
  set.seed(7702)
  b <- BayesLogit::rpg(num=12, h=rep(14, 12), z=rep(2, 12))
  expect_identical(a, b)

  set.seed(7703)
  a <- pg(rep(51, 12), rep(2, 12), threshold=50, pg_sampler="hybrid")
  set.seed(7703)
  b <- normal(rep(51, 12), rep(2, 12))
  expect_identical(a, b)

  set.seed(7704)
  a <- pg(rep(14, 12), rep(2, 12), threshold=50, pg_sampler="legacy")
  set.seed(7704)
  b <- pgdraw::pgdraw(b=rep(14, 12), c=rep(2, 12))
  expect_identical(a, b)

  # Shapes below 0 do not correspond to a PG distribution; shape 0 returns 0.
  expect_identical(pg(0, 0), 0)
  expect_error(pg(-1, 2), "shape")
  expect_error(pg(c(1, 2), 0), "same length")
})


test_that("GPL-Cox PG control options validate and propagate to fixed and frailty fits", {
  for (method in c("hybrid", "legacy")) {
    f1 <- gplcox(
      survival::Surv(time, status) ~ x1 + x2,
      data=test_dat, chains=1, n_iter=35, burn=15,
      seed=1234, pg_sampler=method, pg_rpg_threshold=13,
      pg_normal_threshold=50
    )
    f2 <- gplcox(
      survival::Surv(time, status) ~ x1 + x2,
      data=test_dat, chains=1, n_iter=35, burn=15,
      seed=1234, pg_sampler=method, pg_rpg_threshold=13,
      pg_normal_threshold=50
    )
    expect_identical(f1$beta, f2$beta)
    expect_identical(f1$pg_sampler, method)
    expect_equal(f1$pg_rpg_threshold, 13)
    expect_equal(f1$pg_normal_threshold, 50)

    frailty <- gplcox(
      survival::Surv(time, status) ~ x1 + x2 + (1 | group),
      data=test_dat, chains=1, n_iter=35, burn=15,
      seed=1234, pg_sampler=method, pg_rpg_threshold=13,
      pg_normal_threshold=50
    )
    expect_identical(frailty$pg_sampler, method)
    expect_equal(frailty$pg_rpg_threshold, 13)
    expect_true(all(is.finite(frailty$beta)))
  }
  expect_error(gplcox(survival::Surv(time,status) ~ x1,
                      data=test_dat, pg_sampler="unknown"), "arg")
  expect_error(gplcox(survival::Surv(time,status) ~ x1,
                      data=test_dat, pg_rpg_threshold=Inf), "pg_rpg_threshold")
  expect_error(gplcox(survival::Surv(time,status) ~ x1,
                      data=test_dat, pg_normal_threshold=-1), "pg_normal_threshold")
})
