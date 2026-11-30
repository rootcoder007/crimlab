# The formulas of the primitives' help pages, computed literally.

test_that("moments, robust statistics and ranks follow their formulas", {
  x <- c(2, 4, 4, 4, 5, 5, 7, 9, 30)
  n <- length(x)
  m <- mean(x)
  mk <- function(k) mean((x - m)^k)
  r <- cmom(x)
  expect_equal(unname(r), c(m, var(x), mk(3) / mk(2)^1.5,
                            mk(4) / mk(2)^2 - 3), tolerance = 1e-13)
  q7 <- function(p) {
    v <- sort(x)
    h <- (n - 1) * p + 1
    j <- floor(h)
    if (h == j) v[j] else v[j] + (h - j) * (v[j + 1] - v[j])
  }
  expect_equal(unname(cqnt(x, c(0.1, 0.25, 0.9))),
               vapply(c(0.1, 0.25, 0.9), q7, FUN.VALUE = 0),
                   tolerance = testthat_tolerance())
  expect_equal(cmad(x), 1.4826 * median(abs(x - median(x))),
      tolerance = testthat_tolerance())
  f <- ctkyfnc(x, k = 2)
  expect_equal(unname(f), c(q7(0.25) - 2 * (q7(0.75) - q7(0.25)),
                            q7(0.75) + 2 * (q7(0.75) - q7(0.25))),
                                tolerance = testthat_tolerance())
  g <- floor(n * 0.2)
  v <- sort(x)
  expect_equal(ctrmmean(x, 0.2), mean(v[(g + 1):(n - g)]),
      tolerance = testthat_tolerance())
  vw <- pmin(pmax(v, v[g + 1]), v[n - g])
  expect_equal(cwinsmean(x, 0.2), mean(vw), tolerance = testthat_tolerance())
  w <- c(1, 2, 1, 3, 1, 1, 2, 1, 0.5)
  W <- sum(w)
  mw <- sum(w * x) / W
  expect_equal(unname(cwtd(x, w)),
               c(mw, sum(w * (x - mw)^2) / (W - sum(w^2) / W)),
               tolerance = 1e-13)
  y <- c(3, 1, 1, 4, 4, 9, 2, 6, 5)
  expect_equal(cmidrk(y), rank(y), tolerance = testthat_tolerance())
  expect_equal(cspr(x, y), cor(rank(x), rank(y)), tolerance = 1e-13)
  X <- cbind(a = x, b = y)
  expect_equal(ccovm(X), cov(X), tolerance = 1e-13)
  expect_equal(csdev(x, 0), sqrt(sum((x - m)^2) / n), tolerance = 1e-14)
  expect_equal(cnormlpdf(3, 1, 2), -log(2) - 0.5 * log(2 * pi) - 0.5,
               tolerance = 1e-14)
})

test_that("cipw(), cgamcdf() and cunif() follow their definitions", {
  e <- c(0.001, 0.3, 0.995, 0.5)
  t <- c(1, 0, 0, 1)
  et <- pmin(pmax(e, 0.01), 0.99)
  expect_equal(cipw(t, e), ifelse(t == 1, 1 / et, 1 / (1 - et)),
      tolerance = testthat_tolerance())
  a <- 0.6
  x <- 0.4
  nn <- 1:60
  ser <- x^a / gamma(a + 1) * (1 + a * sum((-x)^nn / (factorial(nn) *
                                                        (a + nn))))
  expect_equal(cgamcdf(a, x), ser, tolerance = 1e-13)
  expect_equal(cgamcdf(3.5, c(1, 4, 12)), pgamma(c(1, 4, 12), 3.5),
               tolerance = 1e-13)
  # splitmix64 by hand with exact 64-bit arithmetic in base R is not
  # practical; the stream property and the range are checked instead
  u <- cunif(20, 7)
  expect_true(all(u >= 0 & u < 1))
  expect_equal(cunif(5, 7), u[1:5], tolerance = testthat_tolerance())
  expect_equal(u * 2^53, round(u * 2^53), tolerance = testthat_tolerance())
})
