# evfac(): the truncated product against its definition and Rosenbaum's
# numbers; partial-rank factors against a direct computation.

test_that("Rosenbaum 20.2.4 and 20.2.6: Fisher and truncated products", {
  f <- evfac(c(1.134e-8, 0.00174))
  expect_output(print(f))
  expect_no_error(drw(plot(f)))
  expect_equal(f$grid$comb, 5.072e-10, tolerance = 0.005)
  f <- evfac(c(0.0505, 0.0601))
  expect_equal(round(f$grid$comb, 4), 0.0206)
  expect_equal(round(evfac(c(0.0505, 0.0601), trunc = 0.1)$grid$comb, 3),
               0.012)
  # Fisher's method is the chi-square tail of -2 log W on 2K df
  p <- c(0.03, 0.2, 0.5)
  expect_equal(evfac(p)$grid$comb,
               pchisq(-2 * sum(log(p)), 6, lower.tail = FALSE),
               tolerance = 1e-12)
})

test_that("Rosenbaum Table 20.4: truncated at 0.1", {
  u <- c(`3` = 0.0030, `3.3` = 0.0136, `3.5` = 0.0304, `3.7` = 0.0591,
         `Inf` = 1)
  x <- c(`1` = 0.0022, `1.4` = 0.0214, `1.6` = 0.0443, `1.8` = 0.0781,
         `Inf` = 1)
  f <- evfac(list(x, u), trunc = 0.1)
  want <- rbind(c(0.0001, 0.0003, 0.0005, 0.0009, 0.0095),
                c(0.0005, 0.0018, 0.0036, 0.0061, 0.0484),
                c(0.0009, 0.0034, 0.0065, 0.0108, 0.0898),
                c(0.0015, 0.0054, 0.0101, 0.0165, 0.1507),
                c(0.0119, 0.0345, 0.0647, 0.1163, 1.0000))
  # the inputs are printed to four decimals: agreement to one unit there
  expect_lte(max(abs(f$tab - want)), 1.5e-4)
  expect_identical(dimnames(f$tab), list(names(x), names(u)))
  # closed testing at (3.5, 1.6) and (3.7, 1.8), as in the text
  g <- f$grid
  a <- g[g$g1 == "1.6" & g$g2 == "3.5", ]
  expect_true(a$rej)
  expect_identical(a$corr, "1,2")
  b <- g[g$g1 == "1.8" & g$g2 == "3.7", ]
  expect_true(b$rej)
  expect_identical(b$corr, "")
})

test_that("the truncated product equals its distribution by simulation", {
  tpm <- function(p, tau) {
    k <- length(p)
    w <- prod(p[p <= tau])
    if (!any(p <= tau)) return(1)
    tot <- 0
    for (j in 1:k) {
      a <- choose(k, j) * (1 - tau)^(k - j)
      tot <- tot + a * if (w <= tau^j) {
        w * sum((j * log(tau) - log(w))^(0:(j - 1)) / factorial(0:(j - 1)))
      } else {
        tau^j
      }
    }
    tot
  }
  for (p in list(c(0.01, 0.3, 0.04), c(0.5, 0.6), c(0.001, 0.15, 0.9, 0.02)))
    for (tau in c(0.05, 0.2, 1)) {
      expect_equal(evfac(p, trunc = tau)$grid$comb, tpm(p, tau),
                   tolerance = 1e-12)
    }
  set.seed(9)
  u <- matrix(runif(3e5), ncol = 3)
  w <- apply(u, 1, function(r) if (any(r <= 0.2)) prod(r[r <= 0.2]) else 1)
  p <- c(0.01, 0.3, 0.04)
  expect_equal(evfac(p, trunc = 0.2)$grid$comb,
               mean(w <= prod(p[p <= 0.2])), tolerance = 0.03)
  expect_equal(evfac(c(0.5, 0.7), trunc = 0.2)$grid$comb, 1,
      tolerance = testthat_tolerance())
  expect_equal(evfac(c(0, 0.7))$grid$comb, 0, tolerance = testthat_tolerance())
})

test_that("partial ranks: the tannery moments and a direct computation", {
  set.seed(3)
  y <- cbind(e1 = rnorm(30, 2), e2 = rnorm(30, 1), c = rnorm(30))
  f <- evfac(y = y)
  expect_equal(f$fac$mean, c(60, 45), tolerance = testthat_tolerance())
  expect_equal(f$fac$var, c(20, 7.5))
  r3 <- sum(apply(y, 1, function(r) rank(r)[3]))
  r2 <- sum(apply(y[, 1:2], 1, function(r) rank(r)[2]))
  expect_equal(f$fac$stat, c(r3, r2), tolerance = testthat_tolerance())
  expect_equal(f$fac$p, pnorm(c((r3 - 60) / sqrt(20), (r2 - 45) / sqrt(7.5))),
      tolerance = testthat_tolerance())
  expect_equal(f$grid$comb,
               pchisq(-2 * sum(log(f$fac$p)), 4, lower.tail = FALSE),
               tolerance = 1e-12)
  expect_identical(f$fac$fac, c("c vs e1..c", "e2 vs e1..e2"))
  g <- evfac(y = y, alt = "greater")
  expect_equal(g$fac$p, 1 - f$fac$p, tolerance = 1e-12)
  # ties: mid-ranks, the variance of the ranks in each block
  yt <- rbind(c(1, 1, 0), c(2, 3, 3), c(5, 4, 6))
  ft <- evfac(y = yt)
  a <- t(apply(yt, 1, rank))
  expect_equal(ft$fac$var[1], sum(apply(a, 1, function(r) mean((r - 2)^2))),
      tolerance = testthat_tolerance())
  # block order does not matter
  expect_equal(evfac(y = y[30:1, ])$fac, f$fac,
      tolerance = testthat_tolerance())
})

test_that("refusals and missing values", {
  expect_error(evfac(), "one of")
  expect_error(evfac(c(0.1, 0.2), y = matrix(1, 2, 3)), "one of")
  expect_error(evfac(c(0.2, 1.5)), "P-values")
  expect_error(evfac(0.2), "two or more")
  expect_error(evfac(list(c(0.1, 0.2))), "list of two")
  expect_error(evfac(c(0.1, 0.2), trunc = 0), "above 0")
  expect_error(evfac(y = matrix(1:6, 3)), "three")
  y <- matrix(c(1, 2, NA, 3, 4, 5, 6, 7, 8), 3)
  expect_error(evfac(y = y), "narm")
  expect_equal(nrow(evfac(y = y, narm = TRUE)$fac), 2,
      tolerance = testthat_tolerance())
  expect_error(evfac(y = matrix(1, 3, 3)), "no variance")
  expect_output(print(evfac(c(0.01, 0.02))), "Fisher")
})
