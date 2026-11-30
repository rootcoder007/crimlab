# knnfit(): nearest-neighbour votes and means against direct computation
# and knn() of class (stored in ref/knnfit.txt).

set.seed(13)
kx <- cbind(a = runif(40), b = runif(40) * 10)
ky <- factor(ifelse(kx[, 1] + kx[, 2] / 10 > 1, "yes", "no"))

test_that("vote shares are those of the k nearest standardised rows", {
  f <- knnfit(kx, ky, k = 5, newx = kx[1:3, ] + 0.01)
  expect_output(print(f))
  z <- scale(kx)
  for (i in c(1, 9, 30)) {
    d <- colSums((t(z) - z[i, ])^2)
    d[i] <- Inf
    nb <- order(d)[1:5]
    expect_equal(unname(f$prob[i, "yes"]), mean(ky[nb] == "yes"),
        tolerance = testthat_tolerance())
  }
  u <- (kx[2, ] + 0.01 - attr(z, "scaled:center")) / attr(z, "scaled:scale")
  nb <- order(colSums((t(z) - u)^2))[1:5]
  expect_equal(unname(f$pprob[2, "yes"]), mean(ky[nb] == "yes"),
      tolerance = testthat_tolerance())
})

test_that("rows tied with the k-th are all neighbours", {
  x <- cbind(c(0, 1, -1, 2, 5))
  y <- c(10, 20, 30, 40, 50)
  f <- knnfit(x, y, k = 1, scale = FALSE, newx = cbind(0))
  # from 0: rows at 1 and -1 tie with the nearest other row (row 1 at 0)
  expect_equal(f$pred, 10, tolerance = testthat_tolerance())
  g <- knnfit(x, y, k = 2, scale = FALSE, newx = cbind(0))
  expect_equal(g$pred, mean(c(10, 20, 30)), tolerance = testthat_tolerance())
  # leave-one-out: row 1 (at 0) has 1 and -1 tied at distance 1
  expect_equal(g$fit[1], mean(c(20, 30)), tolerance = testthat_tolerance())
  expect_equal(g$mse, mean((g$fit - y)^2), tolerance = testthat_tolerance())
})

test_that("knnfit agrees with knn() of class without ties", {
  # ten new rows and the classes of knn(k = 3) of class, stored in
  # ref/knnfit.txt by dev/ref/knnfit.R
  r <- refget("knnfit")
  expect_equal(sum(kx), r$inp, tolerance = 1e-12, info = "inputs changed")
  f <- knnfit(kx, ky, k = 3, scale = FALSE, newx = r$te)
  expect_equal(f$pred, factor(r$pred, levels(ky)),
      tolerance = testthat_tolerance())
})

test_that("knnfit refuses impossible input", {
  expect_error(knnfit(kx, ky, k = 40), "k")
  expect_error(knnfit(kx, ky[-1]), "one value per row")
  expect_error(knnfit(cbind(rep(1, 5)), 1:5, k = 1), "constant")
  expect_output(print(knnfit(kx, ky)), "Leave-one-out error")
})

test_that("the kept model forecasts as the fit, in R, lrprd() and JSON", {
  te <- cbind(a = runif(6), b = runif(6) * 10)
  f <- knnfit(kx, ky, k = 4, newx = te)
  expect_identical(predict(f, te)$class, f$pred)
  g <- lrprd(lrmdl(f), te)
  expect_identical(g$pred, f$pred)
  expect_equal(g$prob, f$pprob, tolerance = 0)
  h <- knnfit(kx, kx[, 2], k = 3, newx = te)
  expect_equal(lrprd(h, te)$pred, h$pred, tolerance = 0)
  expect_equal(h$mdl$scl, unname(apply(kx, 2, sd)),
      tolerance = testthat_tolerance())
})

test_that("task takes numeric codes as classes and is checked", {
  yc <- as.integer(kx[, 1] > median(kx[, 1]))
  a <- knnfit(kx, yc, k = 3, task = "class")
  b <- knnfit(kx, factor(yc), k = 3)
  expect_identical(a$task, "class")
  expect_equal(unname(a$prob), unname(b$prob), tolerance = 0)
  expect_identical(as.character(a$class), as.character(b$class))
  expect_identical(knnfit(kx, kx[, 2], task = "numeric")$fit,
                   knnfit(kx, kx[, 2])$fit)
  expect_error(knnfit(kx, yc, task = "count"),
               "`task` must be \"class\" or \"numeric\".", fixed = TRUE)
  expect_error(knnfit(kx, factor(yc), task = "numeric"), "must be numbers")
})
