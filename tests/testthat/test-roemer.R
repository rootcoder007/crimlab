# roemer(): the map's worked example, weighted quantiles and an effort
# measure by hand, the bootstrap and the refusals.

ry <- c(10, 12, 15, 20, 5, 8, 9, 14)
rt <- rep(c("t1", "t2"), each = 4)

test_that("roemer: the worked example", {
  r <- roemer(ry, rt, probs = c(0.25, 0.5, 0.75, 1))
  expect_s3_class(r, "roemer")
  expect_equal(r$q$t1, c(10, 12, 15, 20), tolerance = testthat_tolerance())
  expect_equal(r$q$t2, c(5, 8, 9, 14), tolerance = testthat_tolerance())
  expect_equal(r$q$range, c(5, 4, 6, 6), tolerance = testthat_tolerance())
  expect_equal(r$q$low, c(5, 8, 9, 14), tolerance = testthat_tolerance())
  expect_equal(r$sum, c(iop = 5.25, value = 9))
  expect_equal(r$q$t1, unname(quantile(ry[1:4], c(0.25, 0.5, 0.75, 1),
                                       type = 1)),
                                           tolerance = testthat_tolerance())
  expect_output(print(r), "roemer: 2 types; iop 5.25, value 9")
  r1 <- roemer(ry, rt, probs = 0.5)
  expect_equal(r1$sum, c(iop = 4, value = 8), tolerance = testthat_tolerance())
})

test_that("roemer: effort measure, weights, quantile() agreement", {
  ef <- c(2, 1, 3, 3, 1, 1, 2, 4)
  r <- roemer(ry, rt, effort = ef, probs = c(0.25, 0.5, 1))
  # t1 efforts 2,1,3,3: quantiles 1, 2, 3 -> y 12, 10, mean(15, 20)
  # t2 efforts 1,1,2,4: quantiles 1, 1, 4 -> mean(5, 8), mean(5, 8), 14
  expect_equal(r$q$t1, c(12, 10, 17.5))
  expect_equal(r$q$t2, c(6.5, 6.5, 14))
  w <- c(1, 1, 1, 3, 2, 1, 1, 1)
  rw <- roemer(ry, rt, w = w, probs = c(0.3, 0.5, 0.7))
  # t1 cumulative weights 1/6, 2/6, 3/6, 1; t2 0.4, 0.6, 0.8, 1
  expect_equal(rw$q$t1, c(12, 15, 20), tolerance = testthat_tolerance())
  expect_equal(rw$q$t2, c(5, 8, 9), tolerance = testthat_tolerance())
  set.seed(4)
  y <- rexp(300)
  g <- sample(c("a", "b", "c"), 300, TRUE)
  p <- (1:19) / 20
  r <- roemer(y, g, probs = p)
  for (l in c("a", "b", "c")) {
    expect_equal(r$q[[l]], unname(quantile(y[g == l], p, type = 1)),
        tolerance = testthat_tolerance())
  }
  o <- sample(300)
  expect_equal(roemer(y[o], g[o], probs = p)$q, r$q,
      tolerance = testthat_tolerance())
})

test_that("roemer: bootstrap, missing values, refusals", {
  b <- roemer(ry, rt, nboot = 40, seed = 1)
  expect_identical(b$boot, roemer(ry, rt, nboot = 40, seed = 1)$boot)
  expect_identical(b$boot$stat, c("iop", "value"))
  expect_error(roemer(c(ry, NA), c(rt, "t1")), "narm")
  expect_identical(roemer(c(ry, NA), c(rt, "t1"), narm = TRUE)$ndrop, 1L)
  expect_error(roemer(ry, rep("t", 8)), "two types")
  expect_error(roemer(ry, rt, probs = 0), "above 0")
  expect_error(roemer(ry, rt, probs = 1.2), "between 0 and 1")
  expect_error(roemer(ry, rt, w = -ry), "0 or more")
})
