# The formulas of the help pages of R/igm.R, computed from their
# definitions in plain R and compared with the functions.

test_that("stdprev() is the weighted sum with independent errors", {
  z <- stats::qnorm(0.975)
  p <- c(10, 20, 30)
  lo <- p - c(2, 3, 4)
  hi <- p + c(2, 3, 4)
  std <- c(50, 30, 20)
  r <- stdprev(p, lo, hi, std)
  w <- std / sum(std)
  s <- (hi - lo) / (2 * z)
  expect_equal(r$estimate, sum(w * p), tolerance = 1e-12)
  expect_equal(r$se, sqrt(sum(w^2 * s^2)), tolerance = 1e-12)
})

test_that("ordcmp() probability of a higher rating", {
  d <- data.frame(g = rep(c("A", "R"), each = 3),
                  k = rep(c("low", "mid", "high"), 2),
                  e = c(20, 30, 50, 30, 40, 30))
  d$lo <- d$e - 3
  d$hi <- d$e + 3
  r <- ordcmp(d, "g", "k", "e", "lo", "hi", lvls = c("low", "mid", "high"),
              ref = "R")
  p <- c(0.2, 0.3, 0.5)
  q <- c(0.3, 0.4, 0.3)
  a <- sum(p * (c(0, cumsum(q)[-3]) + q / 2))
  expect_equal(r$probbet, a, tolerance = 1e-12)
  expect_equal(r$delta, 2 * a - 1, tolerance = 1e-12)
})

test_that("holbal() balance and dualcont() ratio", {
  d <- data.frame(g = "A", dm = c("p", "e", "m", "s"),
                  e = c(80, 80, 20, 20))
  d$lo <- d$e - 4
  d$hi <- d$e + 4
  h <- holbal(d, "g", "dm", "e", "lo", "hi", reps = 200)
  pk <- d$e / 100
  expect_equal(h$balance, exp(mean(log(pk))) / mean(pk), tolerance = 1e-10)
  w <- data.frame(g = "A", i = c("Hopeful", "Rarely hopeful"), e = c(60, 20),
                  lo = c(55, 16), hi = c(65, 25))
  wp <- welprof(w, "g", "i", "e", "lo", "hi", well = "Hopeful",
                distress = "Rarely hopeful")
  dc <- dualcont(wp, "Hopeful", "Rarely hopeful")
  z <- stats::qnorm(0.975)
  sw <- (log(65) - log(55)) / (2 * z)
  sd <- (log(25) - log(16)) / (2 * z)
  expect_equal(dc$strratio, 3, tolerance = testthat_tolerance())
  expect_equal(dc$ratiolo, exp(log(3) - z * sqrt(sw^2 + sd^2)),
               tolerance = 1e-12)
})
