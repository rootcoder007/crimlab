# cartr(sur =): surrogate splits for missing values (Breiman et al. 1984,
# sec. 5.3).

set.seed(28)
sx <- cbind(a = runif(60), b = 0, c = 0, d = runif(60))
sx[, "b"] <- sx[, "a"] + 0.01
sx[, "c"] <- 1 - sx[, "a"]
sy <- factor(ifelse(sx[, "a"] > 0.5, "hi", "lo"))

# the best agreement of a surrogate on column v, by brute force
.tagr <- function(x, v, left) {
  u <- sort(unique(x[, v]))
  a <- vapply(u[-length(u)], function(c) {
    g <- x[, v] <= c
    max(mean(g == left), mean(g != left))
  }, 0)
  max(a)
}

test_that("perfect surrogates come first and stand in for the split", {
  f <- cartr(sx, sy, sur = 3, maxdepth = 1, cp = 0)
  m <- f$mdl
  expect_identical(m$var[1], 0L)
  s <- seq(m$soff[1] + 1L, m$soff[2])
  expect_identical(m$svar[s][1:2], c(1L, 2L))
  expect_equal(m$sagr[s][1:2], c(1, 1), tolerance = testthat_tolerance())
  expect_identical(m$sdir[s][1:2], c(1L, 0L))
  left <- sx[, "a"] <= m$cut[1]
  if (length(s) > 2L) {
    expect_equal(m$sagr[s][3], .tagr(sx, 4, left), tolerance = 1e-12)
    expect_gt(m$sagr[s][3], max(mean(left), 1 - mean(left)))
  }
  z <- sx
  z[, "a"] <- NA
  expect_identical(predict(f, z), predict(f, sx))
  z[, c("b", "c")] <- NA
  if (length(s) == 2L) z[, "d"] <- NA
  p <- predict(f, z, "node")
  expect_true(all(p %in% f$mdl$id))
})

test_that("rows of nothing but missing values go the majority way", {
  f <- cartr(sx, sy, sur = 1, maxdepth = 1, cp = 0)
  z <- matrix(NA_real_, 2, 4, dimnames = list(NULL, colnames(sx)))
  left <- mean(sx[, "a"] <= f$mdl$cut[1]) >= 0.5
  expect_identical(predict(f, z, "node"),
                   rep(f$mdl$id[if (left) 2L else 3L], 2))
})

test_that("the kept model sends missing values the same way", {
  f <- cartr(sx, sy, sur = 2, cp = 0)
  z <- sx[1:6, ]
  z[1:3, "a"] <- NA
  expect_identical(lrprd(lrmdl(f), z)$pred, predict(f, z))
  expect_error(predict(cartr(sx, sy), z), "missing")
  expect_identical(cartr(sx, sy)$mdl$var, f$mdl$var)
})

test_that("a categorical surrogate is the best partition of its levels", {
  a <- 1:24
  g <- c(rep("u", 8), rep("w", 4), rep("v", 8), "w", "w", "u", "v")
  d <- data.frame(a = a, g = factor(g))
  y <- factor(ifelse(a > 12, "hi", "lo"))
  f <- cartr(d, y, sur = 2, maxdepth = 1, cp = 0)
  m <- f$mdl
  expect_identical(m$var[1], 0L)
  s <- seq(m$soff[1] + 1L, m$soff[2])
  expect_identical(m$svar[s], 1L)
  # by hand: u 8 left 1 right, w 4 left 2 right, v 9 right: 21 of 24
  expect_equal(m$sagr[s], 21 / 24, tolerance = testthat_tolerance())
  expect_identical(m$scs[m$scat[s] + 1:3], c(1L, 0L, 1L))
  z <- data.frame(a = NA_real_, g = factor(c("u", "v", "w"), levels(d$g)))
  expect_identical(as.character(predict(f, z)), c("lo", "hi", "lo"))
  expect_identical(lrprd(lrmdl(f), z)$pred, predict(f, z))
})

test_that("a missing category follows its surrogate", {
  a <- 1:24
  b <- replace(a, 12, 30)
  y <- factor(ifelse(a > 12, "hi", "lo"))
  d <- data.frame(h = factor(ifelse(a > 12, "q", "p")), b = b)
  f <- cartr(d, y, sur = 1, maxdepth = 1, cp = 0)
  m <- f$mdl
  expect_identical(m$var[1], 0L)
  expect_identical(m$svar[1], 1L)
  expect_equal(m$sagr[1], 23 / 24, tolerance = testthat_tolerance())
  z <- data.frame(h = factor(c(NA, NA, "q"), c("p", "q")), b = c(1, 20, 1))
  expect_identical(as.character(predict(f, z)), c("lo", "hi", "hi"))
  expect_identical(lrprd(lrmdl(f), z)$pred, predict(f, z))
})

test_that("training rows missing the split's column go by the surrogate", {
  a <- c(1:24, NA)
  b <- c(1:24, 3)
  y <- c(rep(0, 12), rep(10, 12), 6)
  d <- cbind(a = a, b = b)
  # a: perfect on its 24 rows, gain 600 (on the rows it observes, as
  # rpart's improve); b on all 25 rows: 600.96 - (36 - 36/13) = 567.7; so
  # a splits, and row 25 (b = 3) goes left by its surrogate b
  f <- cartr(d, y, sur = TRUE, maxdepth = 1, cp = 0)
  m <- f$mdl
  expect_identical(m$var[1], 0L)
  expect_equal(m$gain[1], 600, tolerance = testthat_tolerance())
  expect_identical(m$svar[1], 1L)
  expect_equal(m$yval[2:3], c(6 / 13, 10), tolerance = testthat_tolerance())
  expect_identical(m$n[2:3], c(13L, 12L))
  expect_equal(f$pred[25], 6 / 13, tolerance = testthat_tolerance())
  z <- cbind(a = c(NA, NA, 5), b = c(3, 20, NA))
  expect_equal(predict(f, z), c(6 / 13, 10, 6 / 13),
      tolerance = testthat_tolerance())
  expect_equal(lrprd(lrmdl(f), z)$pred, predict(f, z),
      tolerance = testthat_tolerance())
  expect_error(cartr(d, y), "missing")
  expect_message(g <- cartr(d, c(y[-1], NA), sur = 2, maxdepth = 1),
                 "1 row\\(s\\) with a missing `y` dropped")
  expect_identical(sum(g$mdl$n[1]), 24L)
})

test_that("missing values are handled as rpart(usesurrogate = 2) does", {
  set.seed(29)
  n <- 120
  d <- data.frame(u = runif(n), v = runif(n), s = runif(n))
  d$s <- d$u + rnorm(n, sd = 0.05)
  d$y <- 3 * (d$u > 0.5) + 2 * (d$v > 0.3) + rnorm(n, sd = 0.3)
  d$u[sample(n, 15)] <- NA
  d$v[sample(n, 10)] <- NA
  x <- as.matrix(d[c("u", "v", "s")])
  f <- cartr(x, d$y, sur = 5, cp = 0.01, minsplit = 20, minbkt = 7)
  # the split variables and predictions of rpart() (usesurrogate = 2,
  # maxsurrogate = 5), stored in ref/cartsur.txt by dev/ref/cartsur.R
  r <- refget("cartsur")
  expect_equal(c(sum(d$y), sum(is.na(d$u)), sum(is.na(d$v))), r$inp,
               tolerance = 1e-12, info = "inputs changed")
  expect_identical(c("u", "v", "s")[f$mdl$var[f$mdl$var >= 0] + 1L], r$var)
  # rpart ranks and keeps surrogates on its agreement counts; ties of
  # equal splits may fall otherwise (first column here, first cut there)
  expect_equal(unname(predict(f, x)), r$pred, tolerance = 1e-10)
})
