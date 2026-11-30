# The formulas of the help pages of R/igf.R, computed from their
# definitions in plain R and compared with the functions.

test_that("cwbscr() components are the stated closed forms", {
  r <- cwbscr(30000, 80, 20, 90, 85, 60, 92)
  inc <- 100 * (log(30000) - log(2650)) / (log(75000) - log(2650))
  expect_equal(r$income, inc, tolerance = 1e-12)
  expect_equal(r$education, 2 / 3 * 80 + 1 / 3 * 20, tolerance = 1e-12)
  expect_equal(r$housing, 0.5 * 90 + 0.5 * 85, tolerance = 1e-12)
  expect_equal(r$labour, 0.5 * 60 + 0.5 * 92, tolerance = 1e-12)
  expect_equal(r$cwb, mean(c(inc, 160 / 3 + 20 / 3, 87.5, 76)),
               tolerance = 1e-12)
})

test_that("commidx(), healchg() and connassoc() follow their pages", {
  z <- stats::qnorm(0.975)
  d <- data.frame(g = rep(c("a", "b"), each = 2), i = rep(c("p", "r"), 2),
                  e = c(60, 20, 50, 30), lo = c(56, 17, 45, 26),
                  hi = c(64, 23, 55, 34))
  w <- c(p = 2, r = -1)
  r <- commidx(d, "g", "i", "e", "lo", "hi", w = w)
  s <- (d$hi - d$lo) / (2 * z)
  ia <- (2 * 60 - 20) / 3
  sa <- sqrt(4 * s[1]^2 + s[2]^2) / 3
  expect_equal(r$index[r$group == "a"], ia, tolerance = 1e-12)
  expect_equal(r$lower[r$group == "a"], ia - z * sa, tolerance = 1e-12)
  h <- data.frame(g = "a", i = "p", t = c(2017, 2021), e = c(60, 66),
                  lo = c(56, 61), hi = c(64, 71))
  c1 <- healchg(h, "g", "i", "t", "e", "lo", "hi", from = "2017",
                  to = "2021")
  s1 <- 4 / z
  s2 <- 5 / z
  expect_equal(c1$change, 6, tolerance = testthat_tolerance())
  expect_equal(c1$lower, 6 - z * sqrt(s1^2 + s2^2), tolerance = 1e-12)
  p <- data.frame(pl = letters[1:6], x = c(1, 3, 2, 5, 4, 6),
                  y = c(2, 1, 4, 3, 6, 5))
  a <- connassoc(p, "pl", "x", "y", reps = 200)
  expect_equal(a$rho, stats::cor(p$x, p$y, method = "spearman"),
               tolerance = 1e-12)
  perms <- function(v) {
    if (length(v) == 1) return(list(v))
    do.call(c, lapply(seq_along(v), function(i) {
      lapply(perms(v[-i]), function(q) c(v[i], q))
    }))
  }
  rr <- vapply(perms(p$y), function(q) {
    stats::cor(p$x, q, method = "spearman")
  }, 0)
  expect_equal(a$p_value, mean(abs(rr) >= abs(a$rho) - 1e-12),
               tolerance = 1e-12)
})
