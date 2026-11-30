# sgbst(fam = "multinom"): K-class gradient boosting (Friedman 2001,
# algorithm 6).

gx <- cbind(x = 1:30)
gy <- factor(c("a", "b", "c")[(gx[, 1] > 10) + (gx[, 1] > 20) + 1])

# one round in plain R: the best cut of each class's residuals by squares,
# then Friedman's leaf values
.tmn <- function(x, y, minnode) {
  lev <- levels(y)
  K <- length(lev)
  f0 <- log(as.numeric(table(y)) / length(y))
  p <- exp(f0) / sum(exp(f0))
  vapply(seq_len(K), function(k) {
    r <- (y == lev[k]) - p[k]
    u <- sort(unique(x))
    best <- -Inf
    for (c in (u[-1] + u[-length(u)]) / 2) {
      l <- x <= c
      if (sum(l) < minnode || sum(!l) < minnode) next
      g <- sum(r[l])^2 / sum(l) + sum(r[!l])^2 / sum(!l) - sum(r)^2 / length(r)
      if (g > best + 1e-12) {
        best <- g
        cb <- c
      }
    }
    lf <- function(s) (K - 1) / K * sum(r[s]) / sum(abs(r[s]) * (1 - abs(r[s])))
    l <- x <= cb
    f0[k] + ifelse(l, lf(l), lf(!l))
  }, numeric(length(x)))
}

test_that("one round is Friedman's step on the best cut", {
  f <- sgbst(gx, gy, "multinom", ntree = 1, nsplit = 1, shr = 1, bag = 1,
             minnode = 5)
  expect_equal(unname(f$fit), .tmn(gx[, 1], gy, 5), tolerance = 1e-12)
  expect_equal(f$f0, log(rep(1 / 3, 3)), tolerance = testthat_tolerance())
  expect_identical(colnames(f$fit), c("a", "b", "c"))
})

test_that("probabilities, classes and folds", {
  f <- sgbst(gx, gy, "multinom", ntree = 40, nsplit = 2, bag = 0.8,
             minnode = 3, newx = gx)
  expect_equal(rowSums(f$pred), rep(1, 30), tolerance = testthat_tolerance())
  expect_true(all(predict(f, gx, "class") == gy))
  expect_lt(f$dev[40], f$dev[1])
  expect_equal(predict(f, gx), f$pred, tolerance = testthat_tolerance())
  expect_equal(predict(f, gx, "link"), f$fit, tolerance = testthat_tolerance())
  g <- sgbst(gx, gy, "multinom", ntree = 20, minnode = 3, fold = 3)
  expect_true(g$ntree >= 1)
  expect_true(g$ntree <= 20)
  expect_error(sgbst(gx, factor(rep("a", 30)), "multinom"), "constant")
})

test_that("the kept model forecasts as predict() does, from JSON too", {
  f <- sgbst(gx, gy, "multinom", ntree = 15, nsplit = 2, bag = 0.8,
             minnode = 3)
  z <- gx[c(1, 15, 30), , drop = FALSE]
  js <- lrmdl(f)
  for (ty in c("response", "link")) {
    expect_equal(unname(lrprd(js, z, ty)$pred), unname(predict(f, z, ty)),
                 tolerance = 1e-14)
    expect_equal(unname(lrprd(f, z, ty)$pred), unname(predict(f, z, ty)),
                 tolerance = 1e-14)
  }
  expect_identical(lrprd(js, z, "class")$pred, predict(f, z, "class"))
  expect_identical(lrprd(js, z)$lev, c("a", "b", "c"))
  expect_equal(rowSums(lrprd(js, z)$pred), rep(1, 3),
      tolerance = testthat_tolerance())
  bad <- f$mdl
  bad$off <- bad$off[-2L]
  expect_error(lrprd(bad, z), "one per class")
})
