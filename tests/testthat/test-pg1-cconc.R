# The formulas of the cconc and hilltl pages, from their definitions.

test_that("cconc: Gini by the Lorenz sum, its split, top shares, growth", {
  x <- c(0, 0, 0, 1, 1, 2, 3, 5, 8, 0)
  r <- cconc(x, nsim = 0)
  s <- sort(x)
  n <- length(x)
  L <- cumsum(s) / sum(s)
  g <- 1 - sum((1 / n) * (c(0, L[-n]) + L))
  expect_equal(unname(r$stat["gini"]), g, tolerance = 1e-14)
  expect_equal(g, 2 * sum(seq_len(n) * s) / (n * sum(s)) - (n + 1) / n,
               tolerance = 1e-14)
  z <- mean(x == 0)
  p <- s[s > 0]
  m <- length(p)
  Lp <- cumsum(p) / sum(p)
  gp <- 1 - sum((1 / m) * (c(0, Lp[-m]) + Lp))
  expect_equal(unname(r$stat["gpos"]), gp, tolerance = 1e-14)
  expect_equal(g, z + (1 - z) * gp, tolerance = 1e-14)
  expect_equal(unname(r$stat["disp"]), var(x) / mean(x), tolerance = 1e-14)
  t1 <- r$top[r$top$frac == 0.1, ]
  expect_equal(t1$share, 8 / 20, tolerance = testthat_tolerance())
  ev <- c("a", "b", "a", "c", "a", "b", "d", "a")
  q <- cconc(ev, nsim = 0)
  K <- 4
  mh <- uniroot(function(M) sum(M / (M + 0:7)) - K, c(1e-6, 1e6),
                tol = 1e-13)$root
  expect_equal(q$grow$mhat, mh, tolerance = 1e-8)
})

test_that("hilltl: Hill forms and the discrete likelihood", {
  set.seed(4)
  k <- floor(runif(300)^(-1 / 1.5))
  a <- hilltl(k, xmin = 2, approx = TRUE)
  t <- k[k >= 2]
  ah <- 1 + length(t) / sum(log(t / 1.5))
  expect_equal(a$alpha, ah, tolerance = 1e-12)
  expect_equal(a$se, (ah - 1) / sqrt(length(t)), tolerance = 1e-12)
  b <- hilltl(k, xmin = 2)
  hz <- function(s, q) sum((0:200000 + q)^-s)
  ll <- function(al) -length(t) * log(hz(al, 2)) - al * sum(log(t))
  o <- optimize(ll, c(1.0001, 25), maximum = TRUE, tol = 1e-10)$maximum
  expect_equal(b$alpha, o, tolerance = 1e-4)
  y <- c(1.2, 3.5, 2.2, 8, 1.7, 4.1, 2.9)
  h <- hilltl(y, xmin = 1, discrete = FALSE)
  expect_equal(h$alpha, 1 + 7 / sum(log(y)), tolerance = 1e-12)
})
