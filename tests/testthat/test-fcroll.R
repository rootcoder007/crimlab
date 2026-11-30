# Rolling-origin scores against forecasts made by hand.

test_that("benchmark forecasts from each origin, by hand", {
  y <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8)
  b <- fcroll(y, per = 3, h = 2, mthd = c("naive", "snaive", "smean",
                                          "drift"), n0 = 6, step = 2)
  expect_output(print(b))
  expect_identical(b$orig, c(6, 8, 10))
  # origin 6, horizon 1: naive 9, snaive y[4] = 1, smean mean(y[c(1, 4)])
  # = 2, drift 9 + (9 - 3) / 5; actual y[7] = 2
  t1 <- b$tab[b$tab$h == 1, ]
  # origins 8 and 10: actual y[9] = 5 and y[11] = 5
  en <- c(2 - 9, 5 - 6, 5 - 3)
  es <- c(2 - y[4], 5 - y[6], 5 - y[8])
  em <- c(2 - mean(y[c(1, 4)]), 5 - mean(y[c(3, 6)]),
          5 - mean(y[c(2, 5, 8)]))
  ed <- c(2 - (9 + 6 / 5), 5 - (6 + 3 / 7), 5 - (3 + 0 / 9))
  expect_equal(t1$me, c(mean(en), mean(es), mean(em), mean(ed)),
      tolerance = testthat_tolerance())
  expect_equal(t1$mae[1], mean(abs(en)), tolerance = testthat_tolerance())
  sc <- c(mean(abs(diff(y[1:6], 3))), mean(abs(diff(y[1:8], 3))),
          mean(abs(diff(y[1:10], 3))))
  expect_equal(t1$mase[2], mean(abs(es) / sc), tolerance = testthat_tolerance())
  # horizon 2: y[8], y[10], y[12]
  t2 <- b$tab[b$tab$h == 2 & b$tab$mthd == "snaive", ]
  expect_equal(t2$me, mean(c(6 - y[5], 3 - y[7], 8 - y[9])),
      tolerance = testthat_tolerance())
  expect_identical(b$all$n, rep(6L, 4))
})

test_that("the Holt-Winters method is hwfc() at each origin", {
  set.seed(9)
  y <- 30 + 5 * sin(2 * pi * (1:40) / 4) + rnorm(40)
  b <- fcroll(y, per = 4, h = 3, mthd = "hw", n0 = 30, step = 5)
  f <- hwfc(y[1:30], 4, h = 3)$fc$fit
  e <- y[31:33] - f
  r <- b$tab
  expect_equal(r$me[r$h == 1], mean(c(e[1], y[36] - hwfc(y[1:35], 4,
                                                        h = 1)$fc$fit)),
    tolerance = testthat_tolerance())
})

test_that("the seasonal naive forecast as the forecast package makes it", {
  y <- c(10, 20, 30, 40, 12, 22, 31, 43, 11, 25)
  # snaive(h = 2) of forecast on the first eight quarters, stored in
  # ref/fcroll.txt by dev/ref/fcroll.R: the same quarters a year before
  f <- refget("fcroll")$snaive
  expect_identical(f, y[5:6])
  b <- fcroll(y, per = 4, h = 2, mthd = "snaive", n0 = 8, step = 10)
  expect_equal(b$tab$me, y[9:10] - f, tolerance = testthat_tolerance())
})

test_that("refusals in words", {
  expect_error(fcroll(1:10, 2, mthd = "x"), "`mthd` must be among")
  expect_error(fcroll(1:10, 1, mthd = "hw"), "at least 2 for")
  expect_error(fcroll(1:10, 2, n0 = 10), "below the length of `y`, 10")
  expect_error(fcroll(1:10, 2, mthd = "hw", n0 = 5), "`n0` must be")
})
