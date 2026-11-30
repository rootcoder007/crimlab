# rcalib(): logistic, beta and isotonic recalibration against glm(),
# isoreg() and the definitions (Platt 1999; Kull et al. 2017; Zadrozny and
# Elkan 2002).

test_that("Platt scaling is the logistic regression on the logit", {
  set.seed(1)
  s <- runif(200, 0.02, 0.98)
  y <- rbinom(200, 1, plogis(0.3 + 0.6 * qlogis(s)))
  r <- rcalib(s, y, c(0.1, 0.9))
  expect_output(print(r))
  g <- glm(y ~ qlogis(s), family = binomial())
  expect_equal(unname(r$coef), unname(coef(g)), tolerance = 1e-8)
  expect_equal(r$prob, unname(fitted(g)), tolerance = 1e-8)
  expect_equal(r$pnew, unname(predict(g, data.frame(s = c(0.1, 0.9)),
                                      type = "response")), tolerance = 1e-8)
  ri <- rcalib(10 * s, y, method = "platt", link = "identity")
  gi <- glm(y ~ I(10 * s), family = binomial())
  expect_equal(unname(ri$coef), unname(coef(gi)), tolerance = 1e-8)
})

test_that("beta calibration fits log s and log(1 - s)", {
  set.seed(2)
  s <- runif(300, 0.01, 0.99)
  y <- rbinom(300, 1, plogis(-0.2 + 1.5 * log(s) - 0.7 * log(1 - s)))
  r <- rcalib(s, y, method = "beta")
  g <- glm(y ~ log(s) + I(-log(1 - s)), family = binomial())
  expect_equal(unname(r$coef), unname(coef(g)), tolerance = 1e-8)
  expect_equal(predict(r, 0.3), unname(predict(g, data.frame(s = 0.3),
                                               type = "response")),
               tolerance = 1e-8)
})

test_that("beta calibration drops a term of negative coefficient", {
  set.seed(3)
  s <- runif(400, 0.01, 0.99)
  # a = -1 in truth: the probability falls with s near 0
  y <- rbinom(400, 1, plogis(-1 * log(s) - 1 * log(1 - s) - 2))
  r <- rcalib(s, y, method = "beta")
  expect_equal(r$coef[["a"]], 0, tolerance = testthat_tolerance())
  g <- glm(y ~ I(-log(1 - s)), family = binomial())
  expect_equal(unname(r$coef[c("c", "b")]), unname(coef(g)),
               tolerance = 1e-8)
})

test_that("isotonic recalibration is pool adjacent violators", {
  s <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
  y <- c(0, 1, 0, 0, 1, 1)
  r <- rcalib(s, y, method = "isotonic")
  # blocks: {0.1} 0, {0.2, 0.3, 0.4} 1/3, {0.5, 0.6} 1
  expect_equal(r$knots$lo, c(0.1, 0.2, 0.5))
  expect_equal(r$knots$prob, c(0, 1 / 3, 1), tolerance = testthat_tolerance())
  expect_equal(r$knots$n, c(1, 3, 2), tolerance = testthat_tolerance())
  expect_equal(r$prob, isoreg(s, y)$yf, tolerance = testthat_tolerance())
  # a step function: below the first score, the first block
  expect_equal(predict(r, c(0.05, 0.25, 0.49, 0.7)), c(0, 1 / 3, 1 / 3, 1),
      tolerance = testthat_tolerance())
  set.seed(4)
  s <- runif(100)
  y <- rbinom(100, 1, s)
  expect_equal(rcalib(s, y, method = "isotonic")$prob[order(s)],
               isoreg(s, y)$yf, tolerance = 1e-12)
})

test_that("weights and tied scores pool as one block", {
  s <- c(0.2, 0.2, 0.5, 0.8)
  y <- c(1, 0, 0, 1)
  r <- rcalib(s, y, method = "isotonic", w = c(3, 1, 1, 1))
  # {0.2}: 3/4 > {0.5}: 0, pooled (3 + 0) / 5 = 0.6, then {0.8} 1
  expect_equal(r$knots$prob, c(0.6, 1))
  expect_equal(r$knots$n, c(3, 1), tolerance = testthat_tolerance())
})

test_that("the measures follow their definitions", {
  set.seed(5)
  s <- runif(150, 0.05, 0.95)
  y <- rbinom(150, 1, s^2)
  r <- rcalib(s[1:100], y[1:100], s[101:150], ynew = y[101:150])
  f <- r$fit
  expect_identical(f$rows, c("calibration", "calibration", "new", "new"))
  expect_equal(f$brier[1], mean((y[1:100] - s[1:100])^2),
      tolerance = testthat_tolerance())
  p <- r$pnew
  yn <- y[101:150]
  expect_equal(f$logloss[4], -mean(yn * log(p) + (1 - yn) * log(1 - p)),
      tolerance = testthat_tolerance())
  g <- glm(yn ~ qlogis(s[101:150]), family = binomial(),
           control = glm.control(epsilon = 1e-14, maxit = 100))
  expect_equal(c(f$cint[3], f$cslope[3]), unname(coef(g)), tolerance = 1e-8)
  # after Platt scaling on its own rows: intercept 0 and slope 1
  expect_equal(c(f$cint[2], f$cslope[2]), c(0, 1), tolerance = 1e-6)
})

test_that("rcalib refuses impossible input", {
  expect_error(rcalib(c(0.2, 0.4), c(1, 1)), "both 0 and 1")
  expect_error(rcalib(c(0.2, 1), c(0, 1)), "strictly between 0 and 1")
  expect_error(rcalib(c(0.2, 0.4), c(0, 2)), "0 or 1")
  expect_error(rcalib(c(0.2, 0.4, 0.6, 0.8), c(0, 1, 0, 1), ynew = 1), "needs")
  expect_error(rcalib(c(0.2, 0.4), c(0, 1)), "did not converge")
})

test_that("print and plot return the object", {
  set.seed(6)
  s <- runif(80)
  y <- rbinom(80, 1, s)
  r <- rcalib(s, y, method = "isotonic")
  expect_output(print(r), "isotonic regression")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  expect_identical(plot(r), r)
})
