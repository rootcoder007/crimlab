# sndcmp() against decompose(), stl() and the strength formula.

test_that("sndcmp() parts and strength follow the help", {
  y <- ts(c(5, 7, 9, 6, 6, 8, 11, 7, 7, 10, 12, 8, 9, 11, 14, 10), freq = 4)
  r <- sndcmp(y)
  expect_output(print(r))
  d <- decompose(y)
  expect_equal(r$comp$trend, as.numeric(d$trend), tolerance = 1e-12)
  expect_equal(r$comp$seasonal, as.numeric(d$seasonal), tolerance = 1e-12)
  ok <- !is.na(r$comp$remainder)
  R <- r$comp$remainder[ok]
  ft <- max(0, 1 - var(R) / var(r$comp$trend[ok] + R))
  fs <- max(0, 1 - var(R) / var(r$comp$seasonal[ok] + R))
  expect_equal(unname(r$strength), c(ft, fs), tolerance = 1e-12)
  s <- sndcmp(y, mthd = "stl", ns = 7)
  st <- stl(y, s.window = 7)
  expect_equal(s$comp$trend, as.numeric(st$time.series[, "trend"]),
               tolerance = 1e-10)
})
