# cnfprd(): split, CV+ and Mondrian conformal prediction, against
# literal computations from the definitions (Lei et al. 2018; Barber et
# al. 2021; Sadinle et al. 2019).

test_that("split conformal takes the k-th smallest score", {
  r <- cnfprd(rep(0, 9), 1:9, c(0, 5), level = 0.8)
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  # k is the ceiling of 10 times 0.8, that is 8
  expect_equal(unname(r$q), 8, tolerance = testthat_tolerance())
  expect_equal(r$lo, c(-8, -3), tolerance = testthat_tolerance())
  expect_equal(r$hi, c(8, 13), tolerance = testthat_tolerance())
  expect_identical(r$type, "split")
  # k = ceiling(10 * 0.95) = 10 > 9: an infinite interval
  r <- cnfprd(rep(0, 9), 1:9, 0, level = 0.95)
  expect_identical(r$hi, Inf)
  # 10 * 0.7 is 7.000000000000001 in floating point: k stays 7
  r <- cnfprd(rep(0, 9), 1:9, 0, level = 0.7)
  expect_equal(unname(r$q), 7, tolerance = testthat_tolerance())
})

test_that("split intervals match a plain computation", {
  set.seed(3)
  p <- rnorm(30)
  y <- p + rnorm(30)
  pn <- rnorm(5)
  s <- sort(abs(y - p))
  q <- s[ceiling(31 * 0.9)]
  r <- cnfprd(p, y, pn, level = 0.9)
  expect_equal(r$lo, pn - q, tolerance = 1e-15)
  expect_equal(r$hi, pn + q, tolerance = 1e-15)
  expect_equal(r$fit, pn, tolerance = testthat_tolerance())
})

test_that("Mondrian conformal is split conformal within each group", {
  set.seed(4)
  p <- runif(40)
  y <- p + rnorm(40, sd = rep(c(0.1, 1), 20))
  g <- rep(c("a", "b"), 20)
  pn <- c(0.2, 0.5, 0.9)
  gn <- c("b", "a", "b")
  r <- cnfprd(p, y, pn, grp = g, newgrp = gn)
  ra <- cnfprd(p[g == "a"], y[g == "a"], pn[2], level = 0.9)
  rb <- cnfprd(p[g == "b"], y[g == "b"], pn[c(1, 3)], level = 0.9)
  expect_equal(r$lo, c(rb$lo[1], ra$lo, rb$lo[2]),
      tolerance = testthat_tolerance())
  expect_equal(r$hi, c(rb$hi[1], ra$hi, rb$hi[2]),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$ncal), c(20, 20), tolerance = testthat_tolerance())
  expect_named(r$q, c("a", "b"))
})

test_that("CV+ intervals follow Barber et al. (2021)", {
  set.seed(5)
  n <- 20
  f <- rep(1:4, 5)
  oof <- rnorm(n)
  y <- oof + rnorm(n)
  pn <- matrix(rnorm(3 * 4), 3)
  r <- cnfprd(oof, y, pn, level = 0.8, fold = f)
  R <- abs(y - oof)
  for (j in 1:3) {
    mu <- pn[j, f]
    expect_equal(r$lo[j], sort(mu - R)[floor(0.2 * 21)],
        tolerance = testthat_tolerance())
    expect_equal(r$hi[j], sort(mu + R)[ceiling(0.8 * 21)],
        tolerance = testthat_tolerance())
  }
  expect_equal(r$fit, rowMeans(pn), tolerance = testthat_tolerance())
  expect_identical(r$type, "cvplus")
  # floor(alpha (n + 1)) = 0: no finite lower end
  r <- cnfprd(oof, y, pn, level = 0.99, fold = f)
  expect_true(all(r$lo == -Inf))
  expect_true(all(r$hi == Inf))
})

test_that("sets of classes use one minus the probability of the class", {
  pc <- rbind(c(0.7, 0.2, 0.1), c(0.5, 0.4, 0.1), c(0.2, 0.3, 0.5),
              c(0.1, 0.8, 0.1), c(0.3, 0.3, 0.4))
  colnames(pc) <- c("a", "b", "c")
  yc <- c("a", "b", "c", "a", "c")
  # scores 0.3, 0.6, 0.5, 0.9, 0.6; level 0.5: k = ceiling(3) = 3 -> 0.6
  pn <- rbind(c(0.43, 0.42, 0.15), c(0.1, 0.1, 0.8))
  r <- cnfprd(pc, yc, pn, level = 0.5)
  expect_equal(unname(r$q), 0.6)
  expect_equal(unname(r$set), rbind(c(TRUE, TRUE, FALSE),
                                    c(FALSE, FALSE, TRUE)),
                                        tolerance = testthat_tolerance())
  expect_equal(r$size, c(2, 1), tolerance = testthat_tolerance())
  r <- cnfprd(pc, yc, pn, level = 0.5, ynew = c("b", "a"))
  expect_equal(r$hit, c(TRUE, FALSE), tolerance = testthat_tolerance())
  expect_equal(r$cover$cover, 0.5)
})

test_that("class-conditional thresholds are computed per class", {
  pc <- rbind(c(0.9, 0.1), c(0.8, 0.2), c(0.6, 0.4), c(0.3, 0.7),
              c(0.4, 0.6), c(0.45, 0.55))
  colnames(pc) <- c("no", "yes")
  yc <- c("no", "no", "no", "yes", "yes", "yes")
  r <- cnfprd(pc, yc, pc[1:2, ], level = 0.5, bycls = TRUE)
  # class no: scores 0.1, 0.2, 0.4, k = 2 -> 0.2; yes: 0.3, 0.4, 0.45 -> 0.4
  expect_equal(unname(r$q[1, ]), c(0.2, 0.4))
  expect_equal(unname(r$set[1, ]), c(TRUE, FALSE),
      tolerance = testthat_tolerance())
})

test_that("split conformal covers at the level in repeated samples", {
  set.seed(11)
  hit <- replicate(3000, {
    y <- rexp(20)
    r <- cnfprd(rep(1, 19), y[1:19], 1, level = 0.9)
    y[20] >= r$lo && y[20] <= r$hi
  })
  # exact coverage for continuous scores: 18 / 20 = 0.9
  expect_equal(mean(hit), 0.9, tolerance = 0.02)
})

test_that("cnfprd refuses impossible input", {
  expect_error(cnfprd(1:3, 1:2, 1), "one value per calibration row")
  expect_error(cnfprd(1:3, 1:3, 1, level = 1), "level")
  expect_error(cnfprd(1:3, 1:3, 1, grp = c("a", "a", "b")), "needs `newgrp`")
  expect_error(cnfprd(1:3, 1:3, 1, grp = c("a", "a", "b"), newgrp = "c"),
               "no calibration row: c")
  expect_error(cnfprd(1:4, 1:4, 1:2, fold = c(1, 1, 1, 1)), "two folds")
  m <- matrix(0.5, 2, 2, dimnames = list(NULL, c("a", "b")))
  expect_error(cnfprd(m, c("a", "z"), m), "not a column of `pcal`: z")
  expect_error(cnfprd(m, c("a", "b"), m, fold = 1:2), "numeric outcome only")
  expect_error(cnfprd(c(1, NA), 1:2, 1), "finite")
})

test_that("print and plot return the object", {
  r <- cnfprd(rep(0, 9), 1:9, c(0, 5), level = 0.8, ynew = c(1, 20))
  expect_equal(r$cover$cover, 0.5)
  expect_output(print(r), "Split conformal intervals")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  expect_identical(plot(r), r)
})
