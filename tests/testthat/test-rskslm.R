# rskslm(): the worked example of the specification (175 candidates,
# optimum (-2, 2, 2), loss 0.4100376), an enumeration written out here,
# SLIM's 0-1 loss, the calibration error and AUC of the specification's
# X6 example, the heuristic against the exact optimum and its bound,
# the relaxation against glm(), cross-validation by hand, refusals.

sx <- cbind(a = c(1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0),
            b = c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1))
sy <- c(1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1)

# every candidate (b, l1, l2) of the example, the objective from the
# definition
brute <- function(x, y, lv, bv, c0, lgt, wpos = 1) {
  m <- 2 * y - 1
  w <- ifelse(y == 1, wpos, 1)
  g <- expand.grid(b = bv, l1 = lv, l2 = lv)
  g$obj <- apply(g, 1, function(r) {
    z <- r[["b"]] + x %*% c(r[["l1"]], r[["l2"]])
    l <- if (lgt) log(1 + exp(-m * z)) else as.numeric(m * z <= 0)
    sum(w * l) / length(y) + c0 * sum(c(r[["l1"]], r[["l2"]]) != 0)
  })
  g
}

test_that("the specification's example: (-2, 2, 2), loss 0.4100376", {
  r <- rskslm(sx, sy, size = 2, cmax = 2, imax = 3, c0 = 0.01)
  expect_s3_class(r, "rskslm")
  expect_equal(unname(r$points), c(-2, 2, 2), tolerance = testthat_tolerance())
  expect_named(r$points, c("(Intercept)", "a", "b"))
  # three cases at score 2 (all events), six at 0, three at -2 (none)
  lh <- (6 * log(1 + exp(-2)) + 6 * log(2)) / 12
  expect_equal(r$loss, lh, tolerance = 1e-14)
  expect_equal(round(r$loss, 7), 0.4100376)
  expect_equal(r$obj, lh + 0.02, tolerance = 1e-14)
  expect_equal(round(r$obj, 7), 0.4300376)
  expect_equal(r$ncand, 175, tolerance = testthat_tolerance())
  expect_identical(r$mthd, "enum")
  expect_equal(c(r$lower, r$gap), c(r$obj, 0), tolerance = testthat_tolerance())
  expect_equal(r$nnz, 2, tolerance = testthat_tolerance())
  g <- brute(sx, sy, -2:2, -3:3, 0.01, TRUE)
  expect_equal(nrow(g), 175, tolerance = testthat_tolerance())
  expect_equal(r$obj, min(g$obj), tolerance = 1e-14)
  expect_equal(r$tab$score, c(-2, 0, 2), tolerance = testthat_tolerance())
  expect_equal(r$tab$n, c(3, 6, 3), tolerance = testthat_tolerance())
  expect_equal(r$tab$obs, c(0, 0.5, 1))
  expect_equal(r$tab$risk, 1 / (1 + exp(c(2, 0, -2))), tolerance = 1e-15)
  # AUC: 6 events, 6 non-events; pairs (2 vs 0: 3 x 3), (2 vs -2: 3 x 3),
  # (0 vs -2: 3 x 3) win, (0 vs 0: 3 x 3) tie
  expect_equal(r$auc, (27 + 4.5) / 36, tolerance = 1e-15)
  # calibration error: |plogis(-2) - 0| x 3 + 0 + |plogis(2) - 1| x 3
  expect_equal(r$ece, (3 * plogis(-2) + 3 * (1 - plogis(2))) / 12,
               tolerance = 1e-15)
  expect_output(print(r), "exact, by enumeration")
})

test_that("SLIM's 0-1 loss: least error 2/12 with one point", {
  r <- rskslm(sx, sy, size = 2, cmax = 2, imax = 3, c0 = 0.01, loss = "01")
  g <- brute(sx, sy, -2:2, -3:3, 0.01, FALSE)
  expect_equal(r$obj, min(g$obj), tolerance = 1e-15)
  expect_equal(r$loss, 2 / 12, tolerance = 1e-15)
  expect_equal(r$nnz, 1, tolerance = testthat_tolerance())
  # a score of 0 is an error (SLIM): (0, 0, 1) leaves six cases at 0 and
  # errs on them; (-1, 0, 2) is the tie with the least sum of |points|
  m <- 2 * sy - 1
  expect_equal(mean(m * (sx %*% c(0, 1)) <= 0), 7 / 12,
      tolerance = testthat_tolerance())
  ties <- g[abs(g$obj - min(g$obj)) < 1e-12, ]
  expect_equal(unname(unlist(ties[which.min(rowSums(abs(ties[, 1:3]))),
                                  1:3])), c(-1, 0, 2),
                                      tolerance = testthat_tolerance())
  expect_equal(unname(r$points), c(-1, 0, 2), tolerance = testthat_tolerance())
  expect_true(all(is.nan(r$tab$risk)))
  expect_true(is.nan(r$ece))
})

test_that("calibration error and AUC of the X6 example", {
  s <- c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3)
  y <- c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1)
  expect_equal(round(.rkece(s, y, plogis(-2 + s)), 7), 0.2142391)
  expect_equal(round(.rkauc(s, y), 7), 0.7708333)
})

test_that("case weights for the positives enter the loss", {
  r <- rskslm(sx, sy, size = 2, cmax = 2, imax = 3, c0 = 0.01, wpos = 3)
  g <- brute(sx, sy, -2:2, -3:3, 0.01, TRUE, wpos = 3)
  expect_equal(r$obj, min(g$obj), tolerance = 1e-14)
  r1 <- rskslm(sx, sy, size = 2, cmax = 2, imax = 3, c0 = 0.01, wpos = 3,
               loss = "01")
  g1 <- brute(sx, sy, -2:2, -3:3, 0.01, FALSE, wpos = 3)
  expect_equal(r1$obj, min(g1$obj), tolerance = 1e-14)
})

test_that("the heuristic never beats the optimum and its bound holds", {
  set.seed(3)
  x <- matrix(rbinom(150 * 5, 1, 0.5), 150)
  y <- rbinom(150, 1, plogis(-1 + 1.2 * x[, 1] + 0.8 * x[, 2] - x[, 3]))
  for (sz in 1:3) {
    ex <- rskslm(x, y, size = sz, cmax = 3, imax = 4, c0 = 0.002,
                 exact = TRUE)
    he <- rskslm(x, y, size = sz, cmax = 3, imax = 4, c0 = 0.002,
                 exact = FALSE)
    expect_identical(he$mthd, "heuristic")
    expect_gte(he$obj, ex$obj - 1e-12)
    expect_lte(he$lower, ex$obj + 1e-12)
    expect_equal(he$gap, (he$obj - he$lower) / he$obj, tolerance = 1e-14)
    expect_lte(sum(he$points[-1] != 0), sz)
    expect_true(all(abs(he$points[-1]) <= 3))
    expect_lte(abs(he$points[1]), 4)
  }
  expect_output(print(he), "not certified optimal")
})

test_that("the relaxation is the logistic fit when the box is loose", {
  set.seed(8)
  x <- matrix(rnorm(200 * 3), 200)
  y <- rbinom(200, 1, plogis(0.3 + x %*% c(0.5, -0.4, 0.2)))
  m <- 2 * y - 1
  r <- .rkrlx(x, m, rep(1, 200), list(imax = 50, cmax = 50))
  f <- stats::glm(y ~ x, family = stats::binomial())
  expect_equal(r$f, as.numeric(stats::logLik(f)) / -200, tolerance = 1e-9)
  expect_equal(r$be, unname(stats::coef(f)), tolerance = 1e-5)
  expect_lte(r$lower, r$f)
  expect_equal(r$lower, r$f, tolerance = 1e-8)
})

test_that("cross-validated scores are those of the fits without each fold", {
  set.seed(6)
  x <- matrix(rbinom(80 * 3, 1, 0.5), 80, dimnames = list(NULL, c("p", "q",
                                                                    "r")))
  y <- rbinom(80, 1, plogis(-0.5 + x[, 1] - x[, 2]))
  fo <- rep(1:4, 20)
  r <- rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01, fold = fo)
  z <- numeric(80)
  for (k in 1:4) {
    f <- rskslm(x[fo != k, ], y[fo != k], size = 2, cmax = 2, imax = 3,
                c0 = 0.01)
    z[fo == k] <- f$points[1] + x[fo == k, ] %*% f$points[-1]
  }
  expect_equal(r$cv$z, z, tolerance = testthat_tolerance())
  pairs <- outer(z[y == 1], z[y == 0], "-")
  expect_equal(r$cv$auc, mean((pairs > 0) + 0.5 * (pairs == 0)),
               tolerance = 1e-14)
  # data frame input, row order
  o <- sample(80)
  r2 <- rskslm(as.data.frame(x)[o, ], y[o], size = 2, cmax = 2, imax = 3,
               c0 = 0.01)
  expect_equal(r2$points, r$points, tolerance = testthat_tolerance())
  expect_equal(r2$obj, r$obj, tolerance = 1e-14)
})

test_that("constant columns and size above the columns", {
  x <- cbind(k = rep(1, 12), sx)
  r <- rskslm(x, sy, size = 9, cmax = 2, imax = 3, c0 = 0.01)
  expect_equal(r$obj, 0.4300376, tolerance = 1e-7)
  expect_equal(unname(rskslm(unname(sx), sy, size = 2, cmax = 2, imax = 3,
                             c0 = 0.01)$points), c(-2, 2, 2),
                                 tolerance = testthat_tolerance())
  expect_named(rskslm(unname(sx), sy, size = 0, cmax = 1, imax = 1)$points,
               c("(Intercept)", "x1", "x2"))
})

test_that("rskslm refuses in words", {
  expect_error(rskslm(sx, rep(1, 12)), "`y` must hold both outcomes")
  expect_error(rskslm(sx, sy[-1]), "`y` must be 0 or 1")
  x <- sx
  x[2, 1] <- NA
  expect_error(rskslm(x, sy), "`x` must be finite")
  expect_error(rskslm(data.frame(a = letters[1:12]), sy),
               "`x` column a must be numeric")
  expect_error(rskslm(sx, sy, size = -1), "`size` must be at least 0")
  expect_error(rskslm(sx, sy, cmax = 0), "`cmax` must be at least 1")
  expect_error(rskslm(sx, sy, imax = 1.5), "`imax` must be a whole number")
  expect_error(rskslm(sx, sy, wpos = 0), "`wpos` must be positive")
  expect_error(rskslm(sx, sy, exact = NA), "`exact` must be TRUE or FALSE")
  expect_error(rskslm(sx, sy, loss = "hinge"), "loss")
  expect_error(rskslm(sx, sy, fold = rep(c(1, 3), 6)),
               "`fold` must use every fold from 1 to 3")
  expect_error(rskslm(sx, sy, fold = rep(1, 12)), "at least two")
  expect_error(rskslm(sx, sy, size = 1, cmax = 1, imax = 1,
                      fold = ifelse(sy == 0, 2, 1)),
               "outside fold 1 hold one outcome only")
})
