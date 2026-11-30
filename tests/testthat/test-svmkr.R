# svmkr(): SMO with second-order working sets against the hand solution
# of a separable problem, the optimality conditions and e1071's decision
# values (stored in ref/svmkr.txt).

test_that("two points: the maximal margin machine by hand", {
  f <- svmkr(cbind(c(-1, 1)), factor(c("a", "b")), "linear", cost = 100)
  m <- f$mdl[[1]]
  expect_equal(sort(m$ay), c(-0.5, 0.5), tolerance = 1e-8)
  expect_equal(m$rho, 0, tolerance = 1e-8)
  expect_equal(drop(predict(f, cbind(c(-2, 0.5)), "dec")), c(-2, 0.5),
               tolerance = 1e-8)
})

test_that("the solution meets the optimality conditions", {
  set.seed(22)
  x <- cbind(a = rnorm(60), b = rnorm(60))
  y <- factor(ifelse(x[, 1] + x[, 2] + rnorm(60, sd = 0.7) > 0, "y", "n"))
  for (k in c("radial", "linear", "polynomial", "sigmoid")) {
    f <- svmkr(x, y, k, cost = 2, degree = 2, eps = 1e-6)
    m <- f$mdl[[1]]
    expect_true(f$pairs$conv)
    expect_equal(sum(m$ay), 0, tolerance = 1e-8)
    expect_true(all(abs(m$ay) <= 2 + 1e-10))
  }
  f <- svmkr(x, y, "radial", cost = 2, eps = 1e-6)
  d <- predict(f, x, "dec")[, 1]
  # rows that are not support vectors lie on or beyond the margin
  nsv <- !(paste(x[, 1], x[, 2]) %in% paste(f$mdl[[1]]$sv[, 1],
                                            f$mdl[[1]]$sv[, 2]))
  yy <- ifelse(y == "y", 1, -1)
  expect_true(all((yy * d)[nsv] >= 1 - 1e-4))
  # svm() of e1071, stored in ref/svmkr.txt by dev/ref/svmkr.R
  e <- refget("svmkr")
  expect_equal(sum(x), e$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(e$dec, abs(unname(d)), tolerance = 1e-3)
})

test_that("several classes vote over the pairs", {
  set.seed(23)
  ctr <- rbind(c(0, 0), c(5, 0), c(0, 5))
  g <- rep(1:3, each = 20)
  x <- ctr[g, ] + matrix(rnorm(120, sd = 0.5), 60)
  y <- factor(c("p", "q", "r")[g])
  f <- svmkr(x, y, "linear", newx = ctr)
  expect_equal(nrow(f$pairs), 3L, tolerance = testthat_tolerance())
  expect_identical(as.character(f$pred), c("p", "q", "r"))
  expect_true(all(f$class == y))
  expect_equal(ncol(predict(f, ctr, "dec")), 3L,
      tolerance = testthat_tolerance())
  expect_output(print(f), "linear kernel")
})

test_that("the kept model forecasts as predict() does, from JSON too", {
  set.seed(24)
  x <- cbind(a = rnorm(45), b = rnorm(45))
  y <- factor(rep(c("u", "v", "w"), 15))
  x[y == "v", 1] <- x[y == "v", 1] + 3
  f <- svmkr(x, y, "polynomial", degree = 2, cost = 3)
  expect_identical(f$port$kind, "svmkr")
  js <- lrmdl(f)
  expect_identical(lrprd(js, x)$pred, predict(f, x))
  expect_equal(lrprd(f, x, "dec")$pred, unname(predict(f, x, "dec")),
               tolerance = 1e-12)
  expect_error(lrprd(f, x, "prob"), "must be one of")
})
