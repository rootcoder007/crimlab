# Single branches of the risk-tool, spline, cost-benefit, line-snapping
# and spatial functions: cstcut(), lrncmp(), optbs(), rskslm(), eqthr(),
# rspfit(), safbc(), snapln(), synfix(), spcorr() and specrv().

test_that("cstcut prints a cut changed by the cap", {
  set.seed(1)
  y <- rbinom(200, 1, 0.2)
  s <- stats::plogis(rnorm(200, 1.5 * y - 1.8))
  r <- cstcut(s, y, ratio = 5, cap = 0.1)
  expect_true(r$capped)
  expect_match(capture.output(print(r))[1], ", changed by the cap\\)")
})

test_that("lrncmp: a learner without size, unnamed learners refused", {
  set.seed(1)
  x <- matrix(rnorm(120 * 2), 120)
  y <- rbinom(120, 1, stats::plogis(-1 + x[, 1]))
  stump <- list(fit = function(x, y, w, par) par,
                pred = function(m, newx) as.numeric(newx[, 1] > m),
                grid = list(-1, 0, 1))
  r <- lrncmp(x, y, list(stump = stump), nfold = 3)
  expect_true("stump" %in% unlist(r$tab))
  expect_error(lrncmp(x, y, list(stump)), "`lrns` must name learners")
})

test_that("optbs names one unnamed performance perf", {
  set.seed(1)
  d <- data.frame(x = rnorm(40))
  d$y <- rbinom(40, 1, stats::plogis(d$x))
  fit <- function(d) stats::glm(y ~ x, stats::binomial, d)
  br <- function(m, d) {
    unname(mean((d$y - stats::predict(m, d, type = "response"))^2))
  }
  r <- optbs(fit, br, d, nboot = 5, seed = 2)
  expect_identical(colnames(r$rep), "perf")
})

test_that("rskslm refuses x that is not a numeric matrix", {
  expect_error(rskslm(matrix("a", 4, 2), c(0, 1, 0, 1)),
               "`x` must be a numeric matrix or data frame")
})

test_that("eqthr's default target for use is the share flagged", {
  g <- rep(c("a", "b"), each = 4)
  s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
  r <- eqthr(s, NULL, g, crit = "use", cut = 0.5)
  # half the cases score above 0.5: each group flags half
  expect_equal(c(tapply(r$p, g, mean)), c(a = 0.5, b = 0.5))
})

test_that("rspfit: a data frame x, a vector newx, refusals", {
  set.seed(1)
  age <- runif(60, 15, 60)
  y <- pmax(30 - age, 0) / 5 + rnorm(60)
  a <- rspfit(data.frame(age = age), y, deg = 1, k = 2, newx = c(20, 40))
  b <- rspfit(cbind(age = age), y, deg = 1, k = 2,
              newx = matrix(c(20, 40), ncol = 1))
  expect_identical(a$coef, b$coef)
  expect_error(rspfit(matrix("a", 3, 1), 1:3), "`x` must be numeric")
  f2 <- rspfit(cbind(age, age2 = age^2), y, deg = 1, k = 2)
  expect_error(drw(plot(f2)), "one predictor only")
})

test_that("safbc names projects and plots cost against benefit", {
  expect_error(safbc(ben = c(1, 2), cost = c(1, 2), proj = "a"),
               "`proj` must name each project, 2")
  r <- safbc(ben = c(1.8e6, 1.2e6, 2.9e6), cost = c(1e5, 2e5, 2.25e5),
             proj = c("a", "b", "c"))
  expect_identical(drw(plot(r)), r)
})

test_that("snapln reports points beyond maxd and missing", {
  ln <- list(s1 = cbind(c(0, 10), c(0, 0)), s2 = cbind(c(10, 10), c(0, 8)))
  r <- snapln(cbind(c(3, 30, NA), c(2, 2, 1)), seg = ln, maxd = 5)
  out <- capture.output(print(r))
  expect_match(out[1], "; 1 beyond `maxd`; 1 missing")
  expect_error(snapln(c(1, Inf), c(0, 0), seg = ln),
               "`x` and `y` must be finite or missing")
  expect_error(snapln(cbind(a = 1, b = 2, c = 3), seg = ln),
               "must have columns named x and y")
  expect_error(snapln(1, 1, seg = data.frame(x = 1, y = 1)),
               "`seg` must be a data frame of x, y and id")
  p <- snapln(5, 1, seg = list(cbind(c(0, 0), c(0, 0))))
  expect_identical(nrow(p$pts), 1L)
})

test_that("synfix takes factor columns; spcorr titles without envelope", {
  a <- synfix(list(sex = factor(c("F", "M"))), n = 4, seed = 9)
  b <- synfix(list(sex = c("F", "M")), n = 4, seed = 9)
  expect_identical(a, b)
  set.seed(1)
  p <- cbind(runif(30), runif(30))
  v <- p[, 1] + rnorm(30, sd = 0.3)
  r <- spcorr(p, v = v, nb = 4, nsim = 0)
  expect_false(is.null(drw(plot(r))))
})

test_that("specrv needs more rows than covariates plus two", {
  d <- data.frame(t = c(0, 1, 0, 1), a = 1:4, b = c(2, 1, 4, 3),
                  y = c(1, 2, 3, 5))
  expect_error(specrv(d, "y", "t", opt = c("a", "b")),
               "`data` needs more rows than covariates plus two")
})
