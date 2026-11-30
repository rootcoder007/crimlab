# lnnidx(): network distances worked by hand, CrimeStat's eq. 6.11-6.15,
# Manhattan distances, refusals.

test_that("lnnidx: points on one line, every statistic by hand", {
  rd <- list(cbind(c(0, 10), c(0, 0)))
  p <- cbind(c(1, 2, 4, 7), c(0, 0.5, 0, -0.2))
  r <- lnnidx(p, seg = rd)
  expect_s3_class(r, "lnnidx")
  d <- c(1, 1, 2, 3)
  expect_equal(r$nnd, d, tolerance = 1e-12)
  expect_equal(r$nn, c(2L, 1L, 2L, 3L), tolerance = testthat_tolerance())
  expect_equal(r$snap, c(0, 0.5, 0, 0.2), tolerance = 1e-12)
  e <- 0.5 * 10 / 3
  s <- sd(d)
  tt <- (mean(d) - e) / (s / 2)
  st <- r$stat
  expect_equal(st[["len"]], 10, tolerance = testthat_tolerance())
  expect_equal(st[["mean"]], 1.75, tolerance = 1e-12)
  expect_equal(st[["exp"]], e, tolerance = 1e-12)
  expect_equal(st[["index"]], 1.75 / e, tolerance = 1e-12)
  expect_equal(st[["sd"]], s, tolerance = 1e-12)
  expect_equal(st[["se"]], s / 2, tolerance = 1e-12)
  expect_equal(st[["t"]], tt, tolerance = 1e-12)
  expect_equal(st[["pclu"]], pt(tt, 3), tolerance = 1e-10)
  expect_equal(st[["ptwo"]], 2 * min(pt(tt, 3), 1 - pt(tt, 3)),
               tolerance = 1e-10)
  expect_equal(c(st[["min"]], st[["max"]]), c(1, 3),
      tolerance = testthat_tolerance())
})

test_that("lnnidx: the path goes round a corner, not across it", {
  rd <- data.frame(x = c(0, 10, 10, 10), y = c(0, 0, 0, 10),
                   id = c(1, 1, 2, 2))
  p <- cbind(c(9, 10, 2), c(0, 1, 0))
  r <- lnnidx(p, seg = rd)
  expect_equal(r$nnd, c(2, 2, 7), tolerance = 1e-12)
  expect_equal(r$stat[["len"]], 20, tolerance = testthat_tolerance())
  m <- lnnidx(p, seg = rd, dist = "manhattan")
  expect_equal(m$nnd, c(2, 2, 7), tolerance = 1e-12)
  q <- cbind(c(0, 3, 3), c(0, 0, 4))
  mm <- lnnidx(q, len = 50, dist = "manhattan")
  expect_equal(mm$nnd, c(3, 3, 4), tolerance = testthat_tolerance())
  expect_equal(mm$stat[["exp"]], 0.5 * 50 / 2, tolerance = testthat_tolerance())
})

test_that("lnnidx: lines without a shared vertex do not join", {
  rd <- list(cbind(c(0, 10), c(0, 0)), cbind(c(5, 5), c(-5, 5)))
  p <- cbind(c(1, 2, 5), c(0, 0, 4))
  expect_error(lnnidx(p, seg = rd), "point 3 reaches no other point")
  rd2 <- list(cbind(c(0, 5, 10), c(0, 0, 0)), cbind(c(5, 5), c(0, 5)))
  r <- lnnidx(p, seg = rd2)
  expect_equal(r$nnd, c(1, 1, 7), tolerance = 1e-12)
})

test_that("lnnidx: refusals in words, plot", {
  p <- cbind(c(1, 2, 4), c(0, 0, 0))
  expect_error(lnnidx(p), "need `seg`")
  expect_error(lnnidx(p, dist = "manhattan"), "give `seg` or `len`")
  expect_error(lnnidx(p[1:2, ], len = 3, dist = "manhattan"), "at least 3")
  expect_error(lnnidx(p, len = -1, dist = "manhattan"), "positive")
  expect_error(lnnidx(p, seg = list(cbind(1:3, 1:3, 1:3))), "two-column")
  expect_error(lnnidx(p, seg = data.frame(a = 1)), "columns x, y and id")
  expect_error(lnnidx(p, seg = list(cbind(c(0, 10), c(0, 0))),
                      dist = "road"), "one of")
  r <- lnnidx(p, seg = list(cbind(c(0, 10), c(0, 0))))
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(r))
})
