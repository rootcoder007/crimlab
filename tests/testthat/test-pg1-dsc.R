# The formulas of the dsc pages, from their definitions.

test_that("freqtbl and misssmry: shares of all and of valid values", {
  x <- c("a", "b", "b", "c", NA, "b")
  r <- freqtbl(x)
  expect_equal(r$n, c(3, 1, 1, 1), tolerance = testthat_tolerance())
  expect_equal(r$pct, 100 * c(3, 1, 1, 1) / 6, tolerance = testthat_tolerance())
  expect_equal(r$pctvalid[1:3], 100 * c(3, 1, 1) / 5,
      tolerance = testthat_tolerance())
  d <- data.frame(a = c(1, NA, 3), b = c(NA, NA, 1))
  m <- misssmry(d)
  expect_equal(m[["pct_missing"]], 100 * 3 / 6,
      tolerance = testthat_tolerance())
})

test_that("cortbl and topcors: pairwise complete correlations", {
  set.seed(28)
  d <- data.frame(a = rnorm(30), b = rnorm(30))
  d$c <- d$a + rnorm(30, sd = 0.3)
  d$b[1:4] <- NA
  r <- cortbl(d)
  ok <- complete.cases(d[c("a", "b")])
  ab <- cor(rank(d$a[ok]), rank(d$b[ok]))
  expect_equal(r$correlation[r$x == "a" & r$y == "b"], ab, tolerance = 1e-14)
  expect_equal(r$nprs[r$x == "a" & r$y == "b"], sum(ok),
      tolerance = testthat_tolerance())
  t <- topcors(d, n = 1)
  expect_equal(t$abscor, max(abs(r$correlation)), tolerance = 1e-14)
})

test_that("drpempty, drpconst and misspat: the definitions", {
  d <- data.frame(a = c(1, NA, 2), b = NA, k = 5, z = c(NA, NA, 3))
  e <- drpempty(d, which = "cols", quiet = TRUE)
  expect_named(e, c("a", "k", "z"))
  k <- drpconst(d, quiet = TRUE)
  expect_named(k, "a")
  p <- misspat(d)
  code <- apply(is.na(d), 1, function(v) {
    paste(ifelse(v, "X", "."), collapse = "")
  })
  expect_equal(sum(p$n_rows), 3, tolerance = testthat_tolerance())
  expect_setequal(p$pattern, unique(code))
})

test_that("mahaoutl: classical d^2 and its chi-square tail", {
  set.seed(29)
  x <- matrix(rnorm(60), 30)
  r <- mahaoutl(x, robust = FALSE)
  d2 <- mahalanobis(x, colMeans(x), cov(x))
  r <- r[order(r$row), ]
  expect_equal(r$distance, sqrt(unname(d2)), tolerance = 1e-10)
  expect_equal(r$p_value, pchisq(d2, 2, lower.tail = FALSE),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("profcols: moments, MAD, Tukey fences", {
  x <- c(1, 2, 2, 3, 4, 20, NA)
  r <- profcols(data.frame(x = x))
  v <- x[!is.na(x)]
  m2 <- mean((v - mean(v))^2)
  expect_equal(r$skewness, mean((v - mean(v))^3) / m2^1.5, tolerance = 1e-12)
  expect_equal(r$mad, mad(v), tolerance = 1e-14)
  q <- quantile(v, c(0.25, 0.75))
  f <- c(q[1] - 1.5 * diff(q), q[2] + 1.5 * diff(q))
  expect_equal(r$n_outliers, sum(v < f[1] | v > f[2]),
      tolerance = testthat_tolerance())
})

test_that("dstntst: Cochran's Q and I^2 from published intervals", {
  d <- data.frame(group = c("A", "B", "C"), est = c(10, 14, 12),
                  lo = c(8, 11, 10.5), hi = c(12, 17, 13.5))
  r <- dstntst(d, "group", "est", "lo", "hi")
  s <- (d$hi - d$lo) / (2 * qnorm(0.975))
  w <- 1 / s^2
  yb <- sum(w * d$est) / sum(w)
  q <- sum(w * (d$est - yb)^2)
  expect_equal(r$q, q, tolerance = 1e-12)
  expect_equal(r$i2, max(0, (q - 2) / q), tolerance = 1e-12)
})
