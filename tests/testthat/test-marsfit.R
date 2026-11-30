# marsfit(): the first forward step by brute force over all hinge pairs,
# the GCV of the backward path, predict(), and earth's fit (stored in
# ref/marsfit.txt).

test_that("the first pair is the best of all candidate pairs", {
  set.seed(3)
  x <- cbind(runif(15), runif(15))
  y <- 2 * pmax(x[, 1] - 0.5, 0) + 0.3 * x[, 2] + rnorm(15, sd = 0.05)
  f <- marsfit(x, y, nk = 3, nknot = 100, thresh = 0)
  best <- Inf
  for (v in 1:2) {
    for (t in sort(unique(x[, v]))[-15]) {
      r <- sum(resid(lm(y ~ pmax(x[, v] - t, 0) + pmax(t - x[, v], 0)))^2)
      best <- min(best, r)
    }
  }
  expect_equal(f$path$rss[1], best, tolerance = 1e-9)
  expect_equal(f$nfwd, 3L, tolerance = testthat_tolerance())
})

test_that("backward path, GCV, coefficients and predict()", {
  set.seed(2)
  x <- cbind(runif(80), runif(80), runif(80))
  y <- 3 * pmax(x[, 1] - 0.4, 0) + 2 * x[, 2] + rnorm(80, sd = 0.05)
  f <- marsfit(x, y, nk = 11, nknot = 1000, thresh = 0,
               newx = rbind(c(0.5, 0.5, 0.5)))
  C <- f$path$size + 2 * (f$path$size - 1) / 2
  expect_equal(f$path$gcv, f$path$rss / 80 / (1 - C / 80)^2,
               tolerance = 1e-12)
  expect_equal(f$gcv, min(f$path$gcv), tolerance = testthat_tolerance())
  expect_equal(predict(f, x), f$fit, tolerance = 1e-10)
  expect_equal(predict(f, rbind(c(0.5, 0.5, 0.5))), f$pred, tolerance = 1e-10)
  B <- vapply(seq_along(f$coef), function(k) {
    h <- f$terms[f$terms$term == k, ]
    v <- rep(1, 80)
    for (q in seq_len(nrow(h))) {
      v <- v * pmax(0, h$sign[q] * (x[, match(h$var[q], f$nm)] - h$knot[q]))
    }
    v
  }, FUN.VALUE = numeric(80))
  m <- lm(y ~ B - 1)
  expect_equal(unname(f$coef), unname(coef(m)), tolerance = 1e-9)
  expect_equal(f$rss, sum(resid(m)^2), tolerance = 1e-9)
  expect_setequal(unique(f$terms$var), c("x1", "x2"))
  # earth() of earth (degree 1, nk 11, backward), stored in
  # ref/marsfit.txt by dev/ref/marsfit.R
  e <- refget("marsfit")
  expect_equal(c(sum(x), sum(y)), e$inp, tolerance = 1e-12,
               info = "inputs changed")
  expect_lte(f$rss, e$rss + 1e-8)
  expect_length(f$coef, e$nterm)
})

test_that("interactions, refusals, print", {
  set.seed(4)
  x <- cbind(a = runif(60), b = runif(60))
  y <- 4 * pmax(x[, 1] - 0.5, 0) * pmax(x[, 2] - 0.3, 0) +
    rnorm(60, sd = 0.01)
  f <- marsfit(x, y, degree = 2, nk = 9, thresh = 0)
  expect_true(any(table(f$terms$term) == 2))
  expect_gt(f$rsq, 0.95)
  expect_error(marsfit(x, y[-1]), "y")
  expect_error(marsfit(x, y, nk = 2), "nk")
  expect_error(marsfit(x, y, newx = 1), "newx")
  expect_output(print(f), "MARS")
})
