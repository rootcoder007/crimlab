# The formulas of the cemtch page, from their definitions.

test_that("cemtch: strata of bins, weights m_T^s / m_C^s m_C / m_T, L1", {
  set.seed(12)
  n <- 80
  d <- data.frame(t = rbinom(n, 1, 0.4), a = runif(n, 0, 10),
                  g = sample(c("u", "v"), n, TRUE))
  r <- cemtch(d, "t", c("a", "g"), cut = list(a = c(0, 2.5, 5, 7.5, 10)))
  bin <- findInterval(d$a, c(0, 2.5, 5, 7.5, 10), rightmost.closed = TRUE)
  st <- paste(bin, d$g)
  mt <- tapply(d$t, st, sum)
  mc <- tapply(1 - d$t, st, sum)
  ok <- names(mt)[mt > 0 & mc > 0]
  kp <- st %in% ok
  expect_equal(r$keep, kp, tolerance = testthat_tolerance())
  MT <- sum(mt[ok])
  MC <- sum(mc[ok])
  w1 <- ifelse(d$t == 1, 1, (mt[st] / mc[st]) * (MC / MT))
  w <- ifelse(kp, w1, 0)
  expect_equal(r$w, unname(w), tolerance = 1e-14)
})
