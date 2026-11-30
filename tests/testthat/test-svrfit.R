# svrfit(): the dual optimality conditions, a hand case and e1071's fits
# (stored in ref/svrfit.txt).

test_that("the dual solution meets its conditions", {
  set.seed(1)
  x <- cbind(runif(40), runif(40))
  y <- sin(4 * x[, 1]) + x[, 2] + rnorm(40, sd = 0.1)
  f <- svrfit(x, y, cost = 2, epsilon = 0.1, gamma = 0.5, eps = 1e-9)
  expect_true(f$conv)
  expect_equal(sum(f$coef), 0, tolerance = 1e-10)
  expect_true(all(abs(f$coef) <= 2 + 1e-12))
  r <- y - f$fit
  # inside the tube: no weight; outside: weight C; on the edge: free
  expect_true(all(f$coef[abs(r) < 0.1 - 1e-6] == 0))
  out <- abs(r) > 0.1 + 1e-6
  expect_equal(f$coef[out], 2 * sign(r[out]), tolerance = 1e-8)
  K <- exp(-0.5 * unname(as.matrix(stats::dist(x)))^2)
  expect_equal(f$fit, drop(K %*% f$coef) + f$b, tolerance = 1e-10)
  expect_equal(predict(f, x[1:3, ]), f$fit[1:3], tolerance = 1e-10)
})

test_that("linear kernel by hand and e1071", {
  f <- svrfit(cbind(c(0, 1)), c(0, 2), "linear", cost = 100, epsilon = 0.5,
              eps = 1e-10)
  # the flattest line within 0.5 of both points: slope 1, intercept 0.5
  expect_equal(f$fit, c(0.5, 1.5), tolerance = 1e-8)
  set.seed(1)
  x <- cbind(runif(40), runif(40))
  y <- sin(4 * x[, 1]) + x[, 2] + rnorm(40, sd = 0.1)
  # svm(type = "eps-regression") of e1071, stored in ref/svrfit.txt by
  # the generator dev/ref/svrfit.R
  e <- refget("svrfit")
  expect_equal(c(sum(x), sum(y)), e$inp, tolerance = 1e-12,
               info = "inputs changed")
  for (k in c("radial", "polynomial")) {
    f <- svrfit(x, y, k, cost = 2, gamma = 0.5, coef0 = 1, degree = 2,
                eps = 1e-8)
    m <- e[[k]]
    expect_equal(f$fit, m$fit, tolerance = 1e-6)
    # libsvm keeps its kernel cache in single precision (Qfloat): its rho
    # is good to about 1e-6 relative
    expect_equal(f$b, -m$rho, tolerance = 1e-5)
    expect_equal(sort(f$sv), m$sv, tolerance = testthat_tolerance())
  }
})

test_that("refusals and print", {
  x <- cbind(1:5)
  expect_error(svrfit(x, 1:4), "y")
  expect_error(svrfit(x, 1:5, "sigmoid"), "kern")
  expect_error(svrfit(x, 1:5, cost = 0), "cost")
  expect_error(svrfit(x, 1:5, newx = cbind(1, 2)), "newx")
  expect_warning(svrfit(x, c(1, 5, 2, 8, 3), maxit = 1), "convergence")
  expect_output(print(svrfit(x, c(1, 5, 2, 8, 3))), "support vectors")
})
