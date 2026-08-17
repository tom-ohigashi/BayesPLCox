test_dat <- data.frame(
  time = 1:20,
  status = rep(c(1, 1, 0, 1), 5),
  x1 = seq(-1, 1, length.out = 20),
  x2 = rep(c(-1, 1), 10),
  group = factor(rep(1:4, each = 5))
)
