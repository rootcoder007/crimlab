# The formulas of the ahlth pages (crfpm25, attrfrac, mortdisp, polbrdn,
# polbrdarea, expconcidx), from their definitions.

test_that("crfpm25 and crfno2: log-linear and IER curves, means", {
  z <- c(3, 12, 20)
  e <- pmax(0, z - 5.8)
  rr <- exp(log(1.08) * e / 10)
  r <- crfpm25(z)
  expect_equal(r$extra$rrperunit, rr, tolerance = 1e-15)
  expect_equal(r$rr, mean(rr), tolerance = 1e-15)
  expect_equal(r$logrr, mean(log(rr)), tolerance = 1e-15)
  expect_equal(r$rrlo, mean(exp(log(1.06) * e / 10)), tolerance = 1e-15)
  ih <- crfpm25(12, y = "ihd")
  expect_equal(ih$rr, 1 + 1.91 * (1 - exp(-0.14 * 6.2^0.49)),
               tolerance = 1e-14)
  st <- crfpm25(20, y = "stroke", refconc = 5)
  expect_equal(st$rr, 1 + 1.46 * (1 - exp(-0.13 * 15^0.61)),
               tolerance = 1e-14)
  expect_equal(crfno2(30, y = "chiast")$rr, exp(log(1.05) * 2.5 * 20 / 10),
               tolerance = 1e-14)
  expect_equal(crfno2(25, y = "respiratory")$rrup,
               exp(log(1.05) * 15 / 10), tolerance = 1e-14)
})

test_that("attrfrac: Levin's formula and its limits", {
  lv <- function(r, p) p * (r - 1) / (1 + p * (r - 1))
  a <- attrfrac(1.5, 0.4, rrlo = 1.2, rrup = 1.9)
  expect_equal(as.numeric(a), lv(1.5, 0.4), tolerance = 1e-15)
  expect_equal(unname(attr(a, "ci")), lv(c(1.2, 1.9), 0.4),
               tolerance = 1e-15)
  expect_equal(as.numeric(attrfrac(2, 1)), 0.5)
})

test_that("mortdisp: y0 N (1 - exp(-beta dx))", {
  expect_equal(mortdisp(10, 1e6, 0.008, 0.0039),
               0.008 * 1e6 * (1 - exp(-0.039)), tolerance = 1e-14)
  expect_equal(mortdisp(-5, 2e5, 0.01, 0.002),
               0.01 * 2e5 * (1 - exp(0.01)), tolerance = 1e-14)
})

test_that("polbrdn and polbrdarea: PAF(RR) y0 N, sorted", {
  rr <- exp(log(1.02) * 15 / 10)
  p <- 0.6
  paf <- p * (rr - 1) / (1 + p * (rr - 1))
  b <- polbrdn(25, p, 0.008, 1e6)
  expect_equal(b$paf, paf, tolerance = 1e-15)
  expect_equal(b$attrcases, paf * 8000, tolerance = 1e-12)
  t <- data.frame(fsa = c("A", "B", "C"), exposure = c(18, 28, 9),
                  population = c(6e4, 4e4, 1e4), brate = 0.008)
  r <- polbrdarea(t)
  ra <- exp(log(1.02) * pmax(0, t$exposure - 10) / 10)
  at <- (1 - 1 / ra) * t$brate * t$population
  o <- order(-at)
  expect_equal(r$fsa, t$fsa[o], tolerance = testthat_tolerance())
  expect_equal(r$attrcases, at[o], tolerance = 1e-12)
  expect_equal(r$basecases, (t$brate * t$population)[o], tolerance = 1e-15)
})

test_that("expconcidx: 2 cov(h, R) / mu with mid-ranks, and the curve", {
  h <- c(30, 25, 20, 15, 10, 12)
  u <- c(1, 2, 2, 4, 5, 1)
  rk <- rank(u)
  rf <- (rk - 0.5) / 6
  cv <- mean((h - mean(h)) * (rf - mean(rf)))
  r <- expconcidx(data.frame(h = h, u = u), "h", "u")
  expect_equal(r$concidx, 2 * cv / mean(h), tolerance = 1e-14)
  expect_equal(r$extra$cov_h_R, cv, tolerance = 1e-14)
  o <- order(u, h)
  expect_equal(r$extra$curve$exposure, cumsum(h[o]) / sum(h),
               tolerance = 1e-14)
  expect_equal(r$extra$curve$population, (1:6) / 6,
      tolerance = testthat_tolerance())
})
