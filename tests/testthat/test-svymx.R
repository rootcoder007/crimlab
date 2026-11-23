# svymx(): every statistic, the domains, a contrast and the finite
# population correction against stored values of survey 4.5
# (dev/ref-svy.R); simple random samples by hand; the error against the
# Monte Carlo spread of a stratified cluster sample; and the refusals.

d <- svdata()
sv <- function(...) svymx(d$y, d$w, d$region, d$block, ...)

test_that("the estimates and errors are survey's", {
  want <- list(mean = c(2.88288615553608, 0.136620796168663),
               total = c(53271.0480033886, 2479.77406151403),
               var = c(3.09475888701346, 0.274279470672564))
  for (s in names(want)) {
    r <- sv(stat = s)$est
    expect_equal(c(r$est, r$se), want[[s]], tolerance = 1e-12, info = s)
  }
  r <- sv(stat = "ratio", den = d$x)$est
  expect_equal(c(r$est, r$se), c(0.483989952420717, 0.0292923583424013),
               tolerance = 1e-12)
  p <- svymx(d$v, d$w, d$region, d$block, stat = "prop")$est
  expect_equal(c(p$est, p$se), c(0.285362043550148, 0.0344583306160338),
               tolerance = 1e-12)
  f <- sv(fpc = d$N)$est
  expect_equal(f$se, 0.125328778175561, tolerance = 1e-12)
  m <- sv()
  expect_identical(m$est$df, 15)
  expect_equal(m$est$hi, m$est$est + qt(0.975, 15) * m$est$se,
               tolerance = testthat_tolerance())
  expect_equal(m$est$cv, 100 * m$est$se / m$est$est,
               tolerance = testthat_tolerance())
  expect_output(print(m), "18 first-stage units")
})

test_that("domains and their differences are survey's", {
  r <- sv(by = d$region)
  expect_equal(r$est$est, c(3.215615336862, 3.0416635533909,
                            2.39660807681759), tolerance = 1e-12)
  expect_equal(r$est$se, c(0.209414859731169, 0.265763241998262,
                           0.228242262459905), tolerance = 1e-12)
  expect_equal(r$cmp$diff[1], -0.173951783471097, tolerance = 1e-12)
  expect_equal(r$cmp$se[1], 0.338355854498857, tolerance = 1e-12)
  expect_equal(r$cmp$p, 2 * pt(-abs(r$cmp$stat), 15),
               tolerance = testthat_tolerance())
  s <- sv(by = d$region, ref = "s")
  expect_identical(s$cmp$dom, c("e", "n"))
  expect_output(print(s), "diff")
})

test_that("simple random samples: Bessel, the correction and a census", {
  y <- c(3, 7, 1, 9, 4, 6)
  r <- svymx(y)
  expect_equal(r$est$se, sd(y) / sqrt(6), tolerance = 1e-14)
  expect_equal(svymx(y, stat = "var")$est$est, var(y), tolerance = 1e-14)
  expect_equal(svymx(y, fpc = rep(20, 6))$est$se,
               sqrt((1 - 6 / 20) * var(y) / 6), tolerance = 1e-14)
  expect_identical(svymx(y, fpc = rep(6, 6))$est$se, 0)
  g <- svymx(y, w = c(1, 2, 1, 2, 1, 2))$des
  expect_equal(g$effn, 81 / 15, tolerance = testthat_tolerance())
  expect_equal(g$deffw, 6 * 15 / 81, tolerance = testthat_tolerance())
})

test_that("the error fits the spread of a stratified cluster sample", {
  set.seed(8)
  pop <- data.frame(h = rep(1:4, each = 500), c = rep(1:200, each = 10))
  pop$y <- rnorm(200)[pop$c] + pop$h + rnorm(2000)
  est <- se <- numeric(300)
  for (k in seq_along(est)) {
    cs <- unlist(lapply(1:4, function(h) {
      sample(unique(pop$c[pop$h == h]), 10)
    }))
    s <- pop[pop$c %in% cs, ]
    r <- svymx(s$y, rep(5, nrow(s)), s$h, s$c, fpc = rep(50, nrow(s)))
    est[k] <- r$est$est
    se[k] <- r$est$se
  }
  expect_lt(abs(mean(est) - mean(pop$y)), 4 * sd(est) / sqrt(300))
  expect_lt(abs(mean(se) / sd(est) - 1), 0.1)
})

lone_dat <- function() {
  # stratum c holds one first-stage unit
  data.frame(
    st = rep(c("a", "b", "c"), c(18, 18, 4)),
    ps = c(rep(1:3, each = 6), rep(4:6, each = 6), rep(7, 4)),
    w = c(1.34, 2.62, 1.77, 1.66, 2.2, 2.21, 1.25, 1.59, 2.16, 2.26,
          2.02, 2.01, 2.07, 2.11, 2.74, 2.66, 1.22, 2.41, 2.79, 1.56, 1.46,
          1.03, 1.26, 1.19, 1.47, 2.58, 2.2, 2.82, 2.12, 2.51, 1.76, 1.75,
          1.34, 1.91, 1.52, 1.67, 2.78, 1.4, 2.16, 1.42),
    y = c(8.84, 8.12, 9.59, 6.67, 9.03, 8.52, 12.32, 12.02, 9.86, 7.73,
          11.8, 11.7, 11.46, 11.47, 9.3, 11.41, 12.6, 10.08, 8.04, 11.59,
          11.57, 9.38, 13.4, 8.41, 10.7, 5.47, 9.68, 12.26, 9.09, 8.2,
          11.45, 8.38, 10.53, 6.53, 7.18, 9.09, 7.93, 12.72, 11.83, 8.43),
    g = rep(c("x", "y"), 20),
    v = rep(c("p", "q", "q", "p", "q"), 8)
  )
}

test_that("svymx(lonely = ) gives survey's certainty and adjust", {
  d <- lone_dat()
  # survey 4.5: svymean() and svytotal() under options(survey.lonely.psu)
  ref <- list(certainty = c(0.396630013627389, 51.6636515128383),
              adjust = c(0.397448515355404, 59.5046809548816))
  for (o in names(ref)) {
    m <- svymx(d$y, d$w, d$st, d$ps, lonely = o)
    t <- svymx(d$y, d$w, d$st, d$ps, stat = "total", lonely = o)
    expect_equal(m$est$est, 9.71826623376623, tolerance = 1e-13)
    expect_equal(c(m$est$se, t$est$se), ref[[o]], tolerance = 1e-12)
    expect_identical(m$est$df, 4)
  }
  # certainty by hand: the two strata of three units only
  u <- d$w * (d$y - m$est$est) / sum(d$w)
  U <- tapply(u, d$ps, sum)[1:6]
  h <- rep(1:2, each = 3)
  v <- sum(tapply(U, h, function(x) 3 / 2 * sum((x - mean(x))^2)))
  expect_equal(svymx(d$y, d$w, d$st, d$ps, lonely = "certainty")$est$se,
               sqrt(v), tolerance = 1e-13)
  expect_error(svymx(d$y, d$w, d$st, d$ps),
               "svymx: a stratum has one first-stage unit", fixed = TRUE)
  expect_error(svymx(d$y, d$w, d$st, d$ps, lonely = "average"), "`lonely`")
})

test_that("svymx() refuses what it cannot estimate", {
  expect_error(svymx(1), "two values")
  expect_error(svymx(c(0, 2), stat = "prop"), "0 and 1")
  expect_error(sv(stat = "ratio"), "needs `den`")
  expect_error(sv(den = d$x), "denominator")
  expect_error(sv(stat = "ratio", den = d$x * 0), "sums to 0")
  expect_error(svymx(d$y, d$w, d$block, d$block), "one first-stage unit")
  expect_error(sv(fpc = seq_len(180)), "constant within")
  expect_error(sv(fpc = rep(2, 180)), "at least the first-stage")
  expect_error(svymx(c(1, 2, 3), by = c("a", "a", "b"), stat = "var"),
               "one unit")
  expect_error(svymx(d$y, -d$w), "`w`")
})
