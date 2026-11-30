test_that("vadrm is the frame RMS level in plain R", {
  set.seed(4)
  x <- c(rnorm(800, sd = 0.001), rnorm(1600, sd = 0.5), rnorm(800, sd = 0.01))
  v <- vadrm(x, 8000, thr = -30)
  expect_no_error(drw(plot(v)))
  L <- 160
  H <- 80
  nf <- 1 + (length(x) - L) %/% H
  r <- vapply(seq_len(nf), function(f) {
    sqrt(mean(x[(f - 1) * H + seq_len(L)]^2))
  }, 0)
  d <- 20 * log10(r / max(r))
  expect_equal(v$db, d, tolerance = 1e-12)
  expect_identical(v$keep, d >= -30)
  # the loud middle second is kept, the quiet ends dropped
  expect_true(all(v$keep[v$time > 0.13 & v$time < 0.28]))
  expect_false(any(v$keep[v$time < 0.08]))
  expect_output(print(v), "frames kept")
})

test_that("vadrm frames match spgrm frames and refuse silence", {
  x <- sin(1:1000)
  expect_length(vadrm(x, 8000)$keep, nrow(spgrm(x, 8000)$P))
  v <- vadrm(c(rep(0, 200), x), 8000)
  expect_identical(v$db[1], -Inf)
  expect_false(v$keep[1])
  expect_error(vadrm(rep(0, 500), 8000), "silent")
  expect_error(vadrm(x, 8000, thr = 3), "thr")
  expect_error(vadrm(1:10, 8000), "shorter than one frame")
})
