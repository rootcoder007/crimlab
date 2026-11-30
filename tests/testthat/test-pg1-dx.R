# The formulas of the cxyoy, dagcol, dbscn, dstfit and didfe pages, from
# their definitions.

test_that("cxyoy: rates per 1000 with Garwood's gamma limits", {
  p <- data.frame(year = c(2020, 2020, 2021, 2021, 2021),
                  vm = c(2, 0, 1, 3, 0), np = c(4, 2, 3, 5, 1))
  r <- cxyoy(p, level = 0.9)
  n <- c(2, 4)
  e <- c(6, 9)
  expect_equal(r$rnp, 1000 * n / e, tolerance = testthat_tolerance())
  expect_equal(r$rnplo, 1000 * qgamma(0.05, n) / e, tolerance = 1e-14)
  expect_equal(r$rnphi, 1000 * qgamma(0.95, n + 1) / e, tolerance = 1e-14)
  expect_equal(r$rpy, 1000 * n / c(2, 3), tolerance = testthat_tolerance())
  expect_equal(r$dvm, c(NA, 100), tolerance = testthat_tolerance())
})

test_that("dagcol: the colliders and their shielding", {
  g <- dagcol(c("a", "b", "a", "d"), c("c", "c", "b", "c"))
  co <- g$col
  pr <- paste(co$a, co$c, co$b)
  expect_setequal(pr, c("a c b", "a c d", "b c d"))
  expect_true(co$shielded[pr == "a c b"])
  expect_false(co$shielded[pr == "a c d"])
})

test_that("dbscn: core points and clusters by the definition", {
  x <- c(0, 1, 2, 10, 11, 30)
  y <- rep(0, 6)
  r <- dbscn(x, y, eps = 1.5, minpts = 2)
  d <- as.matrix(dist(cbind(x, y)))
  core <- rowSums(d <= 1.5) >= 2
  expect_equal(r$core, unname(core), tolerance = testthat_tolerance())
  expect_equal(r$cl, c(1, 1, 1, 2, 2, NA), tolerance = testthat_tolerance())
})

test_that("dstfit: AIC, BIC and the KS distance of a normal fit", {
  set.seed(20)
  x <- rnorm(80, 3, 2)
  f <- dstfit(x, fams = "normal", nboot = 2)
  m <- mean(x)
  s <- sqrt(mean((x - m)^2))
  ll <- sum(dnorm(x, m, s, log = TRUE))
  t <- f$table
  expect_equal(t$loglik, ll, tolerance = 1e-6)
  expect_equal(t$aic, 4 - 2 * t$loglik, tolerance = 1e-12)
  expect_equal(t$bic, 2 * log(80) - 2 * t$loglik, tolerance = 1e-12)
  u <- pnorm(sort(x), m, s)
  ks <- max(pmax((1:80) / 80 - u, u - (0:79) / 80))
  expect_equal(t$ks, ks, tolerance = 1e-5)
})

test_that("didfe: the within estimate and CR1", {
  set.seed(21)
  d <- expand.grid(t = 1:6, i = 1:12)
  d$trt <- as.numeric(d$i <= 6 & d$t >= 4)
  d$y <- 0.5 * d$i + 0.2 * d$t + 1.5 * d$trt + rnorm(nrow(d))
  r <- didfe(d$y, d$i, d$t, d$trt)
  f <- lm(y ~ trt + factor(i) + factor(t), data = d)
  expect_equal(r$coef$est[1], unname(coef(f)["trt"]), tolerance = 1e-10)
  X <- model.matrix(f)
  e <- resid(f)
  bi <- solve(crossprod(X))
  mt <- rowsum(X * e, d$i)
  G <- 12
  n <- nrow(d)
  K <- 1 + 1 + (6 - 1)
  V <- G / (G - 1) * (n - 1) / (n - K) * bi %*% crossprod(mt) %*% bi
  expect_equal(r$coef$se[1], sqrt(V["trt", "trt"]), tolerance = 1e-8)
})
