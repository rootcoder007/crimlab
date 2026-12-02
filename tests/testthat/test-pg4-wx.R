# ulcate(), wystep(), wdqx() and the pipeline pages recomputed from their
# help.

test_that("ulcate() pseudo-outcome, final fit and ate are those of its help", {
  set.seed(1)
  n <- 80
  x <- matrix(rnorm(n * 2), n)
  d <- rbinom(n, 1, plogis(x[, 1]))
  y <- x[, 2] + d * (1 + x[, 1]) + rnorm(n)
  fd <- rep(1:4, length.out = n)
  r <- ulcate(y, d, x, fold = fd, lrn = "glm", lrnt = "glm", clip = 0.05)
  expect_output(print(r))
  rr <- d - r$pred[, "e"]
  r5 <- ifelse(rr < 0, -0.05, 0.05)
  rt <- ifelse(abs(rr) >= 0.05, rr, r5)
  u <- (y - r$pred[, "m"]) / rt
  expect_equal(r$u, u, tolerance = 1e-10)
  f <- lm.fit(cbind(1, x), u)
  expect_equal(r$tau, drop(cbind(1, x) %*% f$coefficients),
               tolerance = 1e-8)
  expect_equal(r$ate, mean(r$tau), tolerance = 1e-12)
})

test_that("wystep() is the stepdown of its help", {
  set.seed(2)
  obs <- c(2.5, 0.4, 1.8)
  nl <- matrix(rnorm(300), 100)
  r <- wystep(obs, nl)
  o <- order(-abs(obs))
  pt <- numeric(3)
  for (j in 1:3) {
    q <- apply(abs(nl[, o[j:3], drop = FALSE]), 1, max)
    pt[j] <- mean(q >= abs(obs[o[j]]) - 1e-12)
  }
  pt <- cummax(pt)
  p <- numeric(3)
  p[o] <- pt
  expect_equal(r$padj, p, tolerance = 1e-12)
  expect_equal(r$p, colMeans(abs(nl) >= rep(abs(obs), each = 100) - 1e-12),
               tolerance = 1e-12)
})

test_that("wdqx() gives Guerette's worked example", {
  r <- wdqx(c(207, 110), c(178, 157), c(308, 318))
  expect_equal(r[["ge"]], 97, tolerance = testthat_tolerance())
  expect_equal(r[["ne"]], 207 / 308 - 110 / 318, tolerance = 1e-12)
  sm <- 110 / 318 - 207 / 308
  bdm <- 157 / 318 - 178 / 308
  expect_equal(r[["wdq"]], bdm / sm, tolerance = 1e-12)
  expect_equal(round(r[["wdq"]], 3), 0.258)
  tne <- (207 * 318 / 308 - 110) + (178 * 318 / 308 - 157)
  expect_equal(r[["tne"]], tne, tolerance = 1e-12)
})

test_that("vrfpol() demo report runs and vodprp() classes every stop", {
  r <- vrfpol("pm25", demo = TRUE)
  expect_true(r$status %in% c("ok", "assumption_failure"))
  d <- as.Date("2024-03-01") + 0:59
  tm <- rep(c(17.5, 18.5, 19.5, 20.5), 15)
  g <- rep(c("a", "b", "a"), 20)
  # four clock times are too few for the knots: warned, no adjusted ratio
  v <- suppressWarnings(vodprp(d, tm, g, lat = 43.65, lon = -79.38, tz = -5))
  expect_output(print(v))
  w <- v$win
  expect_equal(unname(w[["n"]]), 60, tolerance = testthat_tolerance())
  expect_equal(sum(v$tab), unname(w[["light"]] + w[["dark"]]),
      tolerance = testthat_tolerance())
})
