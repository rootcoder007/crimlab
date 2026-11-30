# gasel(), gaopt(): the brute-force optimum of a subset problem, the
# same run from the compiled search and from R's loop, determinism.

cvols <- function(x, y, fo, s) {
  e <- 0
  for (k in sort(unique(fo))) {
    tr <- fo != k
    X <- cbind(1, x[, s, drop = FALSE])
    b <- qr.solve(X[tr, , drop = FALSE], y[tr])
    e <- e + sum((y[!tr] - X[!tr, , drop = FALSE] %*% b)^2)
  }
  e / length(y)
}

test_that("gasel finds the subset brute force finds", {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(8)
  x <- matrix(rnorm(360), 60)
  y <- 1 + x[, 2] - 0.7 * x[, 5] + 0.4 * x[, 6] + rnorm(60)
  s <- gasel(x, y, popsize = 20, maxgen = 30, stall = 10, seed = 4)
  expect_output(print(s))
  set.seed(4)
  p <- sample.int(60)
  fo <- integer(60)
  fo[p] <- (seq_len(60) - 1) %% 5
  expect_equal(s$fold, fo, tolerance = testthat_tolerance())
  all <- as.matrix(expand.grid(rep(list(0:1), 6)))
  l <- apply(all, 1, function(r) cvols(x, y, fo, which(r == 1)))
  expect_equal(unname(s$sel), unname(which(all[which.min(l), ] == 1)),
      tolerance = testthat_tolerance())
  expect_equal(s$loss, min(l), tolerance = 1e-10)
  expect_identical(gasel(x, y, popsize = 20, maxgen = 30, stall = 10,
                         seed = 4)$hist, s$hist)
  g <- gaopt(function(c) -cvols(x, y, fo, which(c == 1)), 6, popsize = 20,
             maxgen = 30, stall = 10, seed = 4)
  expect_output(print(g))
  expect_equal(g$hist, -s$hist, tolerance = 1e-10)
  expect_equal(which(g$par == 1), unname(s$sel),
      tolerance = testthat_tolerance())
  expect_equal(g$pop, s$pop, tolerance = testthat_tolerance())
})

test_that("logit selection and a real-coded maximum", {
  set.seed(9)
  x <- matrix(rnorm(400), 100)
  y <- rbinom(100, 1, plogis(x[, 1] - x[, 3]))
  s <- gasel(x, y, "logit", popsize = 16, maxgen = 15, seed = 2)
  expect_true(all(c(1L, 3L) %in% s$sel))
  g <- gaopt(function(c) -sum((c - c(0.3, 0.7))^2), 2, "real",
             lo = c(0, 0), hi = c(1, 1), popsize = 30, maxgen = 60,
             stall = 60, seed = 1)
  expect_equal(unname(g$par), c(0.3, 0.7), tolerance = 0.05)
  expect_true(all(diff(g$hist) >= 0))
})

test_that("refusals and print", {
  x <- matrix(rnorm(40), 10)
  expect_error(gasel(x, rnorm(10), "logit"), "0 and 1")
  expect_error(gasel(x, rnorm(9)), "y")
  expect_error(gasel(x, rnorm(10), elite = 50), "elite")
  expect_error(gaopt(1, 2), "function")
  expect_error(gaopt(function(c) 1, 2, "real"), "lo")
  expect_output(print(gasel(x, rnorm(10), popsize = 4, maxgen = 2)),
                "Genetic selection")
})
