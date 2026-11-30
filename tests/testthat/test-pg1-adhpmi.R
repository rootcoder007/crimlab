# The formulas of the adhpmi() page, computed from their definitions.

test_that("adhpmi: A_j and the interpolated start are the page's", {
  tp <- c(5, 12, 30, 18, 9, 22)
  dt <- 2
  g <- pmax(0, pmin(tp, 25) - 8)
  n <- length(tp)
  a <- vapply(seq_len(n), function(j) dt * sum(g[(n - j + 1):n]), 0)
  req <- c(10, 50, 1e4)
  h <- vapply(req, function(r) {
    j <- which(a >= r)[1]
    if (is.na(j)) return(NA_real_)
    a0 <- if (j > 1) a[j - 1] else 0
    (j - 1) * dt + (r - a0) / g[n - j + 1]
  }, 0)
  r <- adhpmi(tp, dt = dt, ldt = 8, udt = 25, req = req)
  expect_equal(r$adh$adh, a, tolerance = 1e-14)
  expect_equal(r$adh$before, seq_len(n) * dt, tolerance = testthat_tolerance())
  expect_equal(r$start, h, tolerance = 1e-14)
  # by hand: g = 0 4 17 10 1 14, A_1 = 28 >= 10: h = 10 / 14
  expect_equal(r$start[1], 10 / 14, tolerance = 1e-15)
  expect_true(is.na(r$start[3]))
})

test_that("adhpmi: Euler steps on a rising curve give l_s + k dt slope", {
  tg <- c(0, 100)
  cv <- cbind(c(1, 21), c(1, 41)) # slopes 0.2 and 0.4 per hour
  tp <- rep(c(10, 20), c(3, 3))
  # interpolation in temperature at 15: slope 0.3 (none here, a check)
  r <- adhpmi(tp, dt = 1, method = "curve", curv = cv, tc = c(10, 20),
              tg = tg, y = c(2, 2.4))
  # start s = n - j + 1; steps s..n add the slope of each step's curve
  sl <- ifelse(tp == 10, 0.2, 0.4)
  len <- vapply(1:6, function(j) 1 + sum(sl[(6 - j + 1):6]), 0)
  expect_equal(r$prof$len, len, tolerance = 1e-12)
  q <- vapply(len, function(l) sum((l - c(2, 2.4))^2), 0)
  expect_equal(r$prof$crit, q, tolerance = 1e-12)
  expect_equal(r$start, which.min(q) * 1, tolerance = testthat_tolerance())
  # a temperature between columns: weights (T*_(k+1) - T) and (T - T*_k)
  r2 <- adhpmi(rep(15, 4), method = "curve", curv = cv, tc = c(10, 20),
               tg = tg, y = 2)
  expect_equal(r2$prof$len, 1 + 0.3 * (1:4), tolerance = 1e-12)
})
