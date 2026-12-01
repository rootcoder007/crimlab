test_that("zicnt checks `maxit` and prints negbin and unconverged fits", {
  set.seed(7)
  n <- 80
  x <- data.frame(x1 = rnorm(n))
  y <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(0.5 + 0.4 * x$x1)))
  expect_error(zicnt(y, x, maxit = 0), "`maxit` must be one whole number")
  r <- zicnt(y, x, dist = "negbin", type = "hurdle")
  expect_output(v <- print(r), "hurdle negbin fit to 80 counts")
  expect_identical(v, r)
  expect_output(print(r), "theta .* \\(alpha")
  p <- suppressWarnings(zicnt(y, x, maxit = 1))
  expect_false(p$conv)
  expect_output(print(p), "the optimiser did not converge")
  # a covariate equal to the intercept leaves the information singular
  expect_error(zicnt(y, data.frame(a = rep(1, n))),
               "the information matrix is not positive definite at the fit")
})

test_that("tfarim checks level and inputs", {
  set.seed(5)
  n <- 40
  x <- rnorm(n)
  y <- 2 + x + rnorm(n)
  expect_error(tfarim(y, x, level = 1), "`level` must be below 1")
  expect_error(tfarim(y, x, xnew = matrix(1, 2, 2)),
               "`xnew` must have 1 columns, as `x`")
  a <- tfarim(y, data.frame(x = x))
  b <- tfarim(y, x)
  expect_identical(a$coef$est, b$coef$est)
  m0 <- tfarim(y, order = c(1, 0, 0))
  expect_identical(ncol(m0$eff), 0L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(m0), m0$eff)
})

test_that("tfarim forecasts with lagged inputs and MA noise", {
  set.seed(9)
  n <- 60
  x <- cbind(a = rnorm(n), b = rnorm(n))
  y <- 1 + 0.8 * c(0, x[-n, 1L]) - 0.5 * c(0, x[-n, 1L]) +
    x[, 2L] + rnorm(n)
  m <- tfarim(y, x, tf = rbind(c(0, 1, 1), c(0, 0, 0)), order = c(0, 0, 1),
              xnew = matrix(0, 3, 2))
  expect_identical(nrow(m$fc), 3L)
  expect_true(all(diff(m$fc$se) >= 0))
  expect_output(print(m), "2 inputs")
  # with no inputs, an empty `xnew` asks for no forecast
  e <- tfarim(y, order = c(0, 0, 1), xnew = matrix(0, 0, 0))
  expect_null(e$fc)
})

test_that("ssinf takes a data frame and may select nothing", {
  set.seed(2)
  x <- matrix(rnorm(120), 40, dimnames = list(NULL, letters[1:3]))
  y <- rnorm(40)
  expect_error(ssinf(matrix("a", 4, 2), 1:4), "`x` must be numeric")
  a <- ssinf(as.data.frame(x), y, crit = "bic", seed = 3)
  b <- ssinf(x, y, crit = "bic", seed = 3)
  expect_identical(a$sel, b$sel)
  expect_length(a$sel, 0L)
  expect_output(print(a), "rows: none")
})

test_that("sslr checks the shapes of `es` and the covariances", {
  es <- matrix(c(1, 2, 3, 1, 2, 2), 3)
  expect_error(sslr(c(1, 2), cbind(es, 1), c(0, 0), diag(2), diag(2)),
               "`es` must have 2 columns")
  expect_error(sslr(c(1, 2), es, c(0, 0), 1, diag(2)),
               "`cb` must be a 2 x 2 matrix")
})

test_that("tpsreg takes a data frame and a vector of new points", {
  set.seed(4)
  x <- cbind(runif(25), runif(25))
  y <- x[, 1L] + x[, 2L]^2 + rnorm(25, sd = 0.05)
  a <- tpsreg(as.data.frame(x), y, lambda = 0.01, newx = c(0.5, 0.5))
  b <- tpsreg(x, y, lambda = 0.01, newx = rbind(c(0.5, 0.5)))
  expect_identical(a$pred, b$pred)
  expect_length(a$pred, 1L)
})

test_that("tpsurf refuses more than 4000 points", {
  x <- seq_len(4001)
  expect_error(tpsurf(x, rev(x), x %% 7), "at most 4000 points")
})

test_that("ulcate prints its mean effect and range", {
  set.seed(51)
  n <- 60
  x <- matrix(rnorm(n * 2), n)
  d <- rep(0:1, length.out = n)
  y <- x[, 1L] + d + rnorm(n)
  r <- ulcate(y, d, x, fold = rep(1:2, length.out = n),
              pred = cbind(y, rep(0.5, n)))
  expect_output(v <- print(r), "U-learner of the effect of d, 60 rows")
  expect_identical(v, r)
  expect_output(print(r), "tau from")
})
