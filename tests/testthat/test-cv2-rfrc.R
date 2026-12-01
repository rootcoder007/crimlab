# Refusals of malformed kept forests (rfprd.R), rcalib()'s failed fits,
# print and plot, rtpct()'s checks and print, and polval()'s policy and
# cost checks.

rfx <- function() {
  set.seed(1)
  matrix(rnorm(40), 20)
}

test_that("frmdl writes from a result or its model; null for NA", {
  x <- rfx()
  k <- rfor(x, x[, 1], ntree = 2, keep = TRUE)
  expect_identical(frmdl(k), frmdl(k$mdl))
  y <- factor(ifelse(x[, 1] > 0, "a", "b"))
  c3 <- rfcls(x, y, ntree = 3, keep = TRUE)
  m <- c3$mdl
  m$nm <- c(NA, "x2")
  j <- frmdl(m)
  expect_match(j, "null")
  expect_match(j, "\"x2\"")
  expect_error(rfprd(rfcls(x, y, ntree = 2), x),
               "the forest was not kept: fit it with `keep = TRUE`")
})

test_that("rfprd refuses each malformed field of a regression forest", {
  x <- rfx()
  m <- rfor(x, x[, 1], ntree = 2, keep = TRUE)$mdl
  ref <- function(f, v, msg) {
    m[[f]] <- v
    expect_error(rfprd(m, x), msg)
  }
  ref("p", c(2L, 2L), "`mdl\\$p` must be one whole number")
  ref("cut", replace(m$cut, 1, Inf), "`mdl\\$cut` must be finite numbers")
  ref("rgt", m$rgt[-1], "`mdl\\$rgt` must have one value per node")
  ref("lft", m$lft[-1], "`mdl\\$lft` must have one value per node")
  ref("val", replace(m$val, 4, NaN), "`mdl\\$val` must be finite numbers")
  ref("off", "a", "`mdl\\$off` must be whole numbers")
})

test_that("rfprd refuses each malformed field of a classification forest", {
  x <- rfx()
  y <- factor(ifelse(x[, 1] > 0, "a", "b"))
  m <- rfcls(x, y, ntree = 3, keep = TRUE)$mdl
  ref <- function(f, v, msg) {
    m[[f]] <- v
    expect_error(rfprd(m, x), msg)
  }
  ref("lev", 1:2, "`mdl\\$lev` must name at least one class")
  ref("nm", "x1", "`mdl\\$nm` must name the 2 columns")
  ref("ncat", 0L, "`mdl\\$ncat` must have one value per column")
  leaf <- which(m$var < 0)[1]
  ref("lc", replace(m$lc, leaf, -1L),
      sprintf("`mdl`: leaf %d has no class", leaf - 1L))
})

test_that("rcalib: failed fits, beta map shrinking to a constant", {
  # not separated, but the identity-link fit runs off to a predictor > 30
  expect_error(rcalib(c(1, 2, 3, 4, 1e4), c(0, 1, 0, 1, 1),
                      link = "identity"),
               "the logistic fit did not converge")
  set.seed(3)
  s <- runif(200)
  expect_error(rcalib(s, s > 0.5, method = "beta"),
               "the logistic fit did not converge")
  # outcomes falling with the score: a and b are set to 0 in turn, and
  # the map is the constant of an intercept-only fit
  y <- rbinom(200, 1, 1 - s)
  r <- rcalib(s, y, method = "beta")
  expect_identical(unname(r$coef[c("a", "b")]), c(0, 0))
  expect_equal(unname(stats::plogis(r$coef[["c"]])), mean(y),
               tolerance = 1e-8)
  expect_error(rcalib(s, y, newscore = 1.5, method = "beta"),
               "`newscore` must be strictly between 0 and 1")
  expect_error(predict(r, 0), "`newscore` must be strictly between 0 and 1")
})

test_that("rcalib takes logical outcomes, prints and plots any scale", {
  set.seed(2)
  s <- runif(100)
  y <- rbinom(100, 1, s)
  r <- rcalib(s, y == 1)
  expect_identical(r$coef, rcalib(s, y)$coef)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(out[1],
                   "Recalibration by logistic (Platt) scaling of 100 rows")
  rb <- rcalib(s, y, method = "beta")
  expect_match(capture.output(print(rb))[1], "beta calibration")
  ri <- rcalib(10 * s, y, link = "identity")
  k <- keeps(plot(ri))
  expect_false(k$visible)
  expect_true(k$par)
})

test_that("rtpct checks its times and prints the share within tgt", {
  expect_error(rtpct(c("1", "2")), "`x` must be numeric")
  expect_error(rtpct(numeric(0)), "`x` must have at least one value")
  expect_error(rtpct(c(NA, NA), narm = TRUE), "there are no times")
  r <- rtpct(c(5, 6, 7, 8), p = 0.5, tgt = 1)
  # no time within 1: share 0, lower limit 0
  expect_identical(r$tgt$k, 0L)
  expect_identical(r$tgt$lo, 0)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_match(out[1], "^rtpct: percentiles with distribution-free 95%")
  expect_true("within 1:" %in% out)
})

test_that("polval checks d, policy matrices and costs", {
  y <- c(1, 2, 3, 4)
  expect_error(polval(y, c(0, 1, 0), pol = 1, m1 = 0, m0 = 0, ps = 0.5),
               "`d` must have one value per value of `y`")
  expect_error(polval(y, c(0, 1, 0, 2), pol = 1, m1 = 0, m0 = 0, ps = 0.5),
               "`d` must be 0 or 1")
  d <- c(0, 1, 0, 1)
  expect_error(polval(y, d, pol = matrix(0.5, 3, 2), m1 = 0, m0 = 0,
                      ps = 0.5),
               "`pol` as a matrix must have 4 rows and 2 columns")
  expect_error(polval(y, d, pol = matrix(0.6, 4, 2), m1 = 0, m0 = 0,
                      ps = 0.5),
               "the rows of `pol` must be probabilities summing to 1")
  pm <- cbind(c(1, 0, 1, 0), c(0, 1, 0, 1))
  a <- polval(y, d, pol = pm, m1 = 0, m0 = 0, ps = 0.5)
  b <- polval(y, d, pol = pm, m1 = 0, m0 = 0, ps = 0.5,
              cost = matrix(c(0, 1), 4, 2, byrow = TRUE))
  # a cost of 1 on action 2, taken in half of the rows
  expect_identical(b$est$est[1], a$est$est[1] - 0.5)
  expect_error(polval(y, d, pol = pm, m1 = 0, m0 = 0, ps = 0.5,
                      cost = matrix(0, 3, 2)),
               "`cost` as a matrix must have 4 rows and 2 columns")
  g3 <- matrix(1:12, 4)
  expect_error(polval(pol = 1, score = g3, cost = c(1, 2)),
               "`cost` must be one number, one per action \\(3\\)")
  out <- capture.output(print(a))
  expect_match(out[1], "by doubly robust scores, 4 rows$")
})
