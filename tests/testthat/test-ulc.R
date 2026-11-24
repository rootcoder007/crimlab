test_that("ulcate() from given nuisances is least squares on the clipped U", {
  set.seed(51)
  n <- 120
  x <- matrix(rnorm(n * 2), n)
  d <- rbinom(n, 1, 0.5)
  y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
  m <- y + rnorm(n, sd = 0.5)
  e <- c(0.995, 0.002, runif(n - 2, 0.1, 0.9))
  d[1:2] <- c(1, 0)
  r <- ulcate(y, d, x, fold = rep(1:2, length.out = n), lrnt = "glm",
              pred = cbind(m, e), clip = 0.01)
  den <- d - e
  lo <- abs(den) < 0.01
  den[lo] <- ifelse(den[lo] >= 0, 0.01, -0.01)
  u <- (y - m) / den
  expect_equal(r$u, u, tolerance = 1e-14)
  expect_equal(den[1:2], c(0.01, -0.01))
  tau <- drop(cbind(1, x) %*% stats::lm.fit(cbind(1, x), u)$coefficients)
  expect_equal(r$tau, tau, tolerance = 1e-10)
  expect_equal(r$ate, mean(tau), tolerance = 1e-12)
  expect_identical(unname(r$pred), unname(cbind(m, e)))
  expect_identical(colnames(r$pred), c("m", "e"))
  expect_s3_class(r, "ulcate")
})

test_that("ulcate() learns m and e out of fold", {
  set.seed(52)
  n <- 150
  x <- matrix(rnorm(n * 2), n)
  d <- rbinom(n, 1, plogis(0.4 * x[, 1]))
  y <- x[, 2] + d * (1 + x[, 1]) + rnorm(n)
  fold <- sample(rep(1:3, length.out = n))
  r <- ulcate(y, d, x, fold, lrn = "glm", lrnd = "glm", lrnt = "glm")
  m <- e <- numeric(n)
  for (k in 1:3) {
    tr <- fold != k
    xt <- cbind(1, x[tr, ])
    b <- stats::lm.fit(xt, y[tr])$coefficients
    g <- stats::glm.fit(xt, d[tr], family = stats::binomial(),
                        control = list(epsilon = 1e-14, maxit = 100))
    m[!tr] <- drop(cbind(1, x[!tr, ]) %*% b)
    e[!tr] <- stats::plogis(drop(cbind(1, x[!tr, ]) %*% g$coefficients))
  }
  expect_equal(unname(r$pred[, "m"]), m, tolerance = 1e-10)
  expect_equal(unname(r$pred[, "e"]), e, tolerance = 1e-8)
  u <- (y - m) / (d - e)
  expect_equal(r$u, u, tolerance = 1e-7)
  # tau is the least-squares fit of u
  b <- stats::lm.fit(cbind(1, x), r$u)$coefficients
  expect_equal(r$tau, drop(cbind(1, x) %*% b), tolerance = 1e-9)
})

test_that("ulcate() refuses bad input in words", {
  x <- matrix(rnorm(20), 10)
  y <- rnorm(10)
  d <- rep(0:1, 5)
  f <- rep(1:2, 5)
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(ulcate(y, rep(2, 10), x, f),
    "ulcate: `d` must be 0 or 1 for a binary outcome.")
  e(ulcate(y, rep(1, 10), x, f), "ulcate: `d` is constant.")
  e(ulcate(y, d, x, f, clip = 0.5), "ulcate: `clip` must be below 0.5.")
  e(ulcate(y, d, x, f, pred = matrix(0.5, 10, 3)),
    "ulcate: `pred` must be a matrix of 10 rows and 2 columns.")
  e(ulcate(y, d, x, f, pred = matrix(c(NA, rep(0.5, 19)), 10)),
    "ulcate: `pred` must be finite.")
  e(ulcate(y, d, x[1:3, , drop = FALSE], f[1:3]),
    "ulcate: `x` must have at least four rows and one column.")
})

test_that("ulcate(oof = TRUE) fits tau without the row's own fold", {
  set.seed(53)
  n <- 120
  x <- matrix(rnorm(n * 2), n)
  d <- rbinom(n, 1, 0.5)
  y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
  m <- y + rnorm(n, sd = 0.5)
  e <- runif(n, 0.2, 0.8)
  fold <- sample(rep(1:3, length.out = n))
  r <- ulcate(y, d, x, fold, lrnt = "glm", pred = cbind(m, e), oof = TRUE)
  u <- (y - m) / (d - e)
  expect_equal(r$u, u, tolerance = 1e-13)
  # each fold from least squares of u on the other folds
  tau <- numeric(n)
  for (k in 1:3) {
    tr <- fold != k
    b <- stats::lm.fit(cbind(1, x[tr, ]), u[tr])$coefficients
    tau[!tr] <- drop(cbind(1, x[!tr, ]) %*% b)
  }
  expect_equal(r$tau, tau, tolerance = 1e-10)
  expect_equal(r$ate, mean(tau), tolerance = 1e-12)
  # the default is the in-sample fit, which differs
  r0 <- ulcate(y, d, x, fold, lrnt = "glm", pred = cbind(m, e))
  expect_identical(r0$u, r$u)
  expect_gt(max(abs(r0$tau - r$tau)), 1e-3)
  expect_error(ulcate(y, d, x, fold, pred = cbind(m, e), oof = NA),
               "ulcate: `oof`", fixed = TRUE)
})

test_that("ulcate(oof = TRUE) does not reproduce a row's own noise", {
  # no effect at all: an in-sample forest follows the noise of u, so its
  # tau correlates with u; out of fold it does not
  set.seed(54)
  n <- 400
  x <- matrix(rnorm(n * 2), n)
  d <- rbinom(n, 1, 0.5)
  y <- rnorm(n)
  fold <- sample(rep(1:5, length.out = n))
  pr <- cbind(m = 0, e = 0.5)[rep(1, n), ]
  a <- ulcate(y, d, x, fold, lrnt = "forest", ntree = 100, pred = pr)
  b <- ulcate(y, d, x, fold, lrnt = "forest", ntree = 100, pred = pr,
              oof = TRUE)
  expect_gt(cor(a$tau, a$u), 0.3)
  expect_lt(abs(cor(b$tau, b$u)), 0.2)
})
