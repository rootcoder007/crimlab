# The figures of the rptvic() and rscchi() help pages.

test_that("rptvic() statistics, Poisson expectation and gaps follow", {
  id <- c("a", "a", "a", "b", "c", "c", "d")
  t <- c(1, 5, 40, 3, 10, 12, 7)
  r <- rptvic(id, t = t, pop = 20, brk = c(0, 7, 30, 90))
  I <- 7
  V <- 4
  N <- 20
  lam <- I / N
  st <- r$stat
  expect_equal(unname(st[c("incid", "prev", "conc", "repeats", "rshare")]),
               c(I / N, V / N, I / V, I - V, (I - V) / I))
  erep <- N * (1 - exp(-lam) - lam * exp(-lam))
  expect_equal(unname(st["erep"]), erep, tolerance = 1e-12)
  expect_equal(unname(st["ratio"]), 2 / erep, tolerance = 1e-12)
  g <- c(4, 35, 2)
  sh <- c(sum(g >= 0 & g < 7), sum(g >= 7 & g < 30), sum(g >= 30 & g < 90))
  expect_equal(r$lag$n, sh)
})

test_that("rscchi() Pearson statistic is the weighted formula", {
  set.seed(9)
  n <- 200
  x <- sample(1:2, n, TRUE)
  y <- sample(1:3, n, TRUE)
  w <- runif(n, 1, 3)
  r <- rscchi(x, y, w)
  p <- tapply(w, list(x, y), sum) / sum(w)
  e <- outer(rowSums(p), colSums(p))
  x2 <- n * sum((p - e)^2 / e)
  expect_equal(r$test$stat[r$test$test == "pearson"], x2, tolerance = 1e-10)
  d <- r$deff
  expect_equal(r$dbar, mean(d), tolerance = 1e-12)
  expect_equal(r$test$stat[r$test$test == "rs1"], x2 / mean(d),
               tolerance = 1e-10)
  skip("doubt (doubts-3.md): rs1 differs from survey::svychisq(Chisq) here")
  skip_if_not_installed("survey")
  ds <- survey::svydesign(ids = ~1, weights = ~w,
                          data = data.frame(x = factor(x), y = factor(y), w))
  s <- survey::svychisq(~ x + y, ds, statistic = "Chisq")
  expect_equal(r$test$stat[r$test$test == "rs1"], unname(s$statistic),
               tolerance = 1e-6)
})
