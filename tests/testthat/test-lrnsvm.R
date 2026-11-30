# Tests of R/lrnsvm.R (moved here from test-lrnk.R).

near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

kdat <- function() {
  set.seed(3)
  n <- 150
  x <- matrix(round(rnorm(n * 2), 3), n)
  y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 + rnorm(n, sd = 0.3) > 1.2, "b",
                     "a"))
  list(x = x, y = y)
}

test_that("svmfit: two points and the dual by hand", {
  # two points, one of each class: alpha = 1 / (1 - K) when below the
  # bound, rho = 0 by symmetry, f(x_i) = +-1
  x <- rbind(c(0, 0), c(1, 0))
  f <- svmfit(x, c("a", "b"), cost = 10, gamma = 1, eps = 1e-12)
  K <- exp(-1)
  near(abs(f$coef), rep(1 / (1 - K), 2), 1e-10)
  near(f$rho, 0, 1e-12)
  near(f$dec, c(-1, 1), 1e-10)
  # at a bound below that: alpha = C, f(x_i) = +-C (1 - K)
  f <- svmfit(x, c("a", "b"), cost = 0.5, gamma = 1)
  near(f$dec, c(-0.5, 0.5) * (1 - K), 1e-12)
})

test_that("svmfit: the optimality conditions and the decision values", {
  d <- kdat()
  f <- svmfit(d$x, d$y, cost = 2, gamma = 0.5, cw = c(a = 1, b = 3),
              eps = 1e-10)
  K <- exp(-0.5 * as.matrix(dist(d$x))^2)
  al <- numeric(150)
  al[f$sv] <- abs(f$coef)
  yy <- ifelse(d$y == "b", 1, -1)
  C <- 2 * ifelse(d$y == "b", 3, 1)
  near(sum(yy * al), 0, 1e-12)
  expect_true(all(al >= 0 & al <= C + 1e-12))
  dec <- drop(K %*% (yy * al)) - f$rho
  near(f$dec, dec, 1e-10)
  # KKT: y f >= 1 at alpha = 0, = 1 when free, <= 1 at the bound
  m <- yy * dec
  expect_true(all(m[al == 0] > 1 - 1e-6))
  fr <- al > 1e-9 & al < C - 1e-9
  near(m[fr], 1, 1e-6)
  expect_true(all(m[al >= C - 1e-9] < 1 + 1e-6))
  near(f$obj, 0.5 * sum(outer(yy * al, yy * al) * K) - sum(al), 1e-8)
  expect_identical(predict(f, d$x), f$class)
  near(predict(f, d$x[1:5, ], "dec"), f$dec[1:5], 1e-12)
})

test_that("svmfit: e1071 (hard-coded and stored)", {
  d <- kdat()
  f <- svmfit(d$x, d$y, cost = 2, gamma = 0.5, eps = 1e-8)
  # svm(x, y, scale = FALSE, kernel = "radial", gamma = 0.5, cost = 2,
  # tolerance = 1e-8): rho and the number of support vectors
  near(f$rho, -1.640641, 5e-6)
  expect_length(f$sv, 50L)
  # svm() of e1071 with both class weightings: decision values, rho and
  # the support vectors, stored in ref/lrnk.txt by dev/ref/lrnk.R
  rk <- refget("lrnk")
  expect_equal(sum(d$x), rk$inp[1], tolerance = 1e-12,
               info = "inputs changed")
  cws <- list(c(a = 1, b = 1), c(a = 1, b = 4))
  for (k in 1:2) {
    e <- rk$svm[[k]]
    f <- svmfit(d$x, d$y, cost = 2, gamma = 0.5, cw = cws[[k]], eps = 1e-8)
    near(f$dec, e$dec, 1e-5)
    near(f$rho, e$rho, 1e-5)
    expect_identical(sort(f$sv), e$sv)
  }
})

test_that("svmfit: weights, refusals", {
  d <- kdat()
  f <- svmfit(d$x, d$y, w = rep(c(1, 0), 75), eps = 1e-10)
  g <- svmfit(d$x[c(TRUE, FALSE), ], d$y[c(TRUE, FALSE)], eps = 1e-10)
  near(f$rho, g$rho, 1e-10)
  expect_output(print(f), "radial kernel")
  expect_error(svmfit(d$x, rep(1:3, 50)), "two classes")
  expect_error(svmfit(d$x, d$y, cost = 0), "`cost`")
  expect_error(svmfit(d$x, d$y, cw = c(a = 1, b = -1)), "`cw` must be")
  expect_error(svmfit(data.frame(g = letters[1:150]), d$y), "categorical")
  expect_warning(svmfit(d$x, d$y, maxit = 2), "no convergence")
})
