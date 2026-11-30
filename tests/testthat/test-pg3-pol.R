# The closed forms of the pol.R pages, computed literally.

test_that("clrsmp() rate and mix effects are Kitagawa's", {
  ca <- c(90, 20)
  na <- c(100, 50)
  cb <- c(19, 60)
  nb <- c(20, 140)
  r <- clrsmp(c(a = 90, b = 20), c(a = 100, b = 50), c(a = 19, b = 60),
              c(a = 20, b = 140))
  ra <- ca / na
  rb <- cb / nb
  wa <- na / sum(na)
  wb <- nb / sum(nb)
  Ra <- sum(ca) / sum(na)
  Rb <- sum(cb) / sum(nb)
  re <- (wa + wb) / 2 * (rb - ra)
  me <- ((ra + rb) / 2 - (Ra + Rb) / 2) * (wb - wa)
  expect_equal(r$parts$rateeff, re, tolerance = 1e-14)
  expect_equal(r$parts$mixeff, me, tolerance = 1e-14)
  expect_equal(unname(r$total["change"]), Rb - Ra, tolerance = 1e-14)
  expect_equal(unname(r$total["simpson"]), 2, tolerance = testthat_tolerance())
})

test_that("expbnd() and misrd() are their closed forms", {
  e <- expbnd(y = c(a = 100, b = 300), m = c(1000, 1500), gamma = 1.5)
  rho <- (300 / 1500) / (100 / 1000)
  expect_equal(e$rlo[2], rho / 1.5^2, tolerance = testthat_tolerance())
  expect_equal(e$rhi[2], rho * 1.5^2, tolerance = testthat_tolerance())
  expect_equal(e$lo, c(100, 300) / (1.5 * c(1000, 1500)),
      tolerance = testthat_tolerance())
  expect_equal(e$sign[2], 0, tolerance = testthat_tolerance())
  r1 <- 0.3
  r0 <- 0.1
  p <- 0.4
  se <- 0.8
  sp <- 0.9
  m <- misrd(r1, r0, p, se, sp)
  d1 <- p * se + (1 - p) * (1 - sp)
  d0 <- 1 - d1
  m1 <- (p * se * r1 + (1 - p) * (1 - sp) * r0) / d1
  m0 <- (p * (1 - se) * r1 + (1 - p) * sp * r0) / d0
  expect_equal(unname(m["measured"]), m1 - m0, tolerance = 1e-14)
  expect_equal(unname(m["factor"]), (se + sp - 1) * p * (1 - p) / (d1 * d0),
               tolerance = 1e-12)
})

test_that("rtmhs() statistics are the weighted means of its help", {
  x1 <- c(5, 9, 2, 7, 3, 8)
  x2 <- c(4, 6, 3, 8, 2, 9)
  w <- c(1, 2, 1, 1, 3, 1)
  cc <- 5
  r <- rtmhs(x1, x2, cc, w)
  dl <- x2 - x1
  s1 <- x1 > cc
  s2 <- x2 > cc
  expect_equal(unname(r["change"]), sum(w[s1] * dl[s1]) / sum(w[s1]),
      tolerance = testthat_tolerance())
  expect_equal(unname(r["sym"]), (sum(w[s1] * dl[s1]) - sum(w[s2] * dl[s2])) /
                 (sum(w[s1]) + sum(w[s2])), tolerance = testthat_tolerance())
  expect_equal(unname(r["mirror"]), sum(w[s2] * -dl[s2]) / sum(w[s2]),
      tolerance = testthat_tolerance())
  expect_equal(unname(r["nsel"]), sum(w[s1]), tolerance = testthat_tolerance())
  lo <- x1 < cc
  expect_equal(unname(r["low"]), sum(w[lo] * dl[lo]) / sum(w[lo]),
      tolerance = testthat_tolerance())
})
