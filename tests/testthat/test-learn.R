# The learners against glmnet and glm(), with reference values from
# dev/ref-learn.R; the kernels' own checks are in src/t_learn.cpp.
ref <- readRDS(test_path("ref-learn.rds"))

test_that("enpath agrees with glmnet on the same lambdas and folds", {
  for (f in ref$fits) {
    yy <- if (f$fam == "gaussian") ref$y else ref$yb
    r <- enpath(ref$x, yy, f$fam, f$alpha, lambda = f$lambda,
               fold = ref$fold, tol = 1e-20, maxit = 1e7)
    info <- paste(f$fam, f$alpha)
    # coefficients and losses to 1e-8: both converged with threshold 1e-20
    expect_lt(max(abs(r$beta - f$beta)), 1e-8, label = info)
    expect_lt(max(abs(r$a0 - f$a0)), 1e-8, label = info)
    expect_lt(max(abs(r$cvm - f$cvm)), 1e-8, label = info)
    expect_lt(max(abs(r$cvsd - f$cvsd)), 1e-8, label = info)
    expect_identical(r$lmin, f$lmin, info = info)
    expect_identical(r$l1se, f$l1se, info = info)
    expect_identical(rownames(r$beta), colnames(ref$x))
    # the path from the data is glmnet's
    a <- enpath(ref$x, yy, f$fam, f$alpha, nlam = 15, lmr = 0.02)
    # (both stop early by the same rule)
    expect_equal(a$lambda, f$lambda, tolerance = 1e-12, info = info)
  }
})

# the penalised objective of a path at its k-th penalty
obj <- function(r, x, y, fam, alpha, k) {
  s <- sqrt(colMeans(sweep(x, 2, colMeans(x))^2))
  b <- r$beta[, k] * s
  eta <- r$a0[k] + drop(x %*% r$beta[, k])
  if (fam == "gaussian") {
    ys <- sqrt(mean((y - mean(y))^2))
    loss <- mean((y - eta)^2) / 2 / ys^2
    pen <- r$lambda[k] / ys * sum((1 - alpha) / 2 * (b / ys)^2 +
                                     alpha * abs(b / ys))
  } else {
    loss <- -mean(y * eta - log1p(exp(eta)))
    pen <- r$lambda[k] * sum((1 - alpha) / 2 * b^2 + alpha * abs(b))
  }
  loss + pen
}

test_that("the default threshold is within 1e-6 of the exact objective", {
  for (f in ref$fits) {
    yy <- if (f$fam == "gaussian") ref$y else ref$yb
    a <- enpath(ref$x, yy, f$fam, f$alpha, lambda = f$lambda)
    e <- enpath(ref$x, yy, f$fam, f$alpha, lambda = f$lambda, tol = 1e-20,
                maxit = 1e7)
    s <- enpath(ref$x, yy, f$fam, f$alpha, lambda = f$lambda, tol = 1e-20,
                maxit = 1e7, scr = FALSE)
    expect_lt(max(abs(s$beta - e$beta)), 1e-8)
    gap <- vapply(seq_along(f$lambda), function(k) {
      oa <- obj(a, ref$x, yy, f$fam, f$alpha, k)
      oe <- obj(e, ref$x, yy, f$fam, f$alpha, k)
      (oa - oe) / oe
    }, 0)
    expect_true(all(gap > -1e-12))
    expect_lt(max(gap), 1e-6)
  }
})

test_that("enpath(w = ) is the fit to copies of rows, and glmnet's", {
  x <- ref$x[1:60, ]
  fd <- rep(1:4, 15)
  w <- rep(c(1, 3, 2, 1, 2), 12)
  i <- rep(seq_len(60), w)
  for (fam in c("gaussian", "binomial")) {
    yy <- if (fam == "gaussian") ref$y[1:60] else ref$yb[1:60]
    for (a in c(1, 0.4)) {
      info <- paste(fam, a)
      r <- enpath(x, yy, fam, a, nlam = 8, lmr = 0.05, fold = fd, w = w,
                  tol = 1e-20, maxit = 1e7)
      # whole-number weights: the rows written out that many times, each
      # copy in its row's fold
      d <- enpath(x[i, ], yy[i], fam, a, nlam = 8, lmr = 0.05, fold = fd[i],
                  tol = 1e-20, maxit = 1e7)
      expect_equal(r$lambda, d$lambda, tolerance = 1e-12, info = info)
      expect_lt(max(abs(r$beta - d$beta)), 1e-9, label = info)
      expect_lt(max(abs(r$a0 - d$a0)), 1e-9, label = info)
      expect_lt(max(abs(r$cvm - d$cvm)), 1e-9, label = info)
      expect_lt(max(abs(r$cvsd - d$cvsd)), 1e-9, label = info)
      expect_identical(match(c(r$lmin, r$l1se), r$lambda),
                       match(c(d$lmin, d$l1se), d$lambda), info = info)
      # weights of one value are no weights
      u <- enpath(x, yy, fam, a, lambda = r$lambda, fold = fd,
                  w = rep(2.5, 60))
      e <- enpath(x, yy, fam, a, lambda = r$lambda, fold = fd)
      expect_equal(u$beta, e$beta, tolerance = 1e-10, info = info)
      expect_equal(u$cvm, e$cvm, tolerance = 1e-10, info = info)
    }
  }
  expect_error(enpath(x, ref$y[1:60], w = c(0, rep(1, 59))), "`w`")
  expect_error(enpath(x, ref$y[1:60], w = 1:3), "`w`")
  expect_error(enpath(x, ref$y[1:60], w = c(NA, rep(1, 59))), "`w`")
})

test_that("enpath(w = ) agrees with glmnet(weights = ) and cv.glmnet", {
  skip_if_not_installed("glmnet")
  x <- ref$x[1:80, ]
  fd <- rep(1:4, 20)
  v <- 0.5 + (seq_len(80) %% 7) / 3
  for (fam in c("gaussian", "binomial")) {
    yy <- if (fam == "gaussian") ref$y[1:80] else ref$yb[1:80]
    for (a in c(1, 0.3)) {
      info <- paste(fam, a)
      lam <- enpath(x, yy, fam, a, nlam = 6, lmr = 0.05, w = v)$lambda
      r <- enpath(x, yy, fam, a, lambda = lam, fold = fd, w = v,
                  tol = 1e-20, maxit = 1e7)
      ctl <- list(thresh = 1e-20, maxit = 1e7)
      g <- glmnet::glmnet(x, yy, family = fam, alpha = a, lambda = lam,
                          weights = v, control = ctl)
      cv <- glmnet::cv.glmnet(x, yy, family = fam, alpha = a, lambda = lam,
                              weights = v, foldid = fd, control = ctl)
      expect_lt(max(abs(r$beta - as.matrix(g$beta))), 1e-8, label = info)
      expect_lt(max(abs(r$a0 - unname(g$a0))), 1e-8, label = info)
      expect_lt(max(abs(r$cvm - cv$cvm)), 1e-8, label = info)
      expect_lt(max(abs(r$cvsd - cv$cvsd)), 1e-8, label = info)
      # glmnet's own path from the weighted data starts at the same penalty
      g0 <- glmnet::glmnet(x, yy, family = fam, alpha = a, weights = v,
                           nlambda = 6, lambda.min.ratio = 0.05)
      expect_equal(lam[1L], g0$lambda[1L], tolerance = 1e-10, info = info)
    }
  }
})

test_that("lgtreg agrees with glm", {
  r <- lgtreg(ref$x, ref$yb)
  expect_equal(unname(r$coef), ref$glm$coef, tolerance = 1e-10)
  # glm() takes its covariance from the weights of its last iteration
  expect_equal(unname(r$se), ref$glm$se, tolerance = 1e-7)
  expect_equal(r$dev, ref$glm$dev, tolerance = 1e-12)
  expect_named(r$coef, c("(Intercept)", colnames(ref$x)))
  expect_identical(names(lgtreg(unname(ref$x), ref$yb)$se)[2:3],
                   c("x1", "x2"))
})

test_that("lgtreg(w = ) is glm() with weights, and copies of rows", {
  set.seed(21)
  x <- matrix(rnorm(80 * 2), 80)
  y <- rbinom(80, 1, plogis(0.3 + x[, 1] - 0.5 * x[, 2]))
  w <- rep(c(1, 2, 3, 1), 20)
  r <- lgtreg(x, y, w = w)
  # whole-number weights: the rows written out that many times
  i <- rep(seq_len(80), w)
  d <- lgtreg(x[i, ], y[i])
  expect_equal(r$coef, d$coef, tolerance = 1e-10)
  expect_equal(r$se, d$se, tolerance = 1e-10)
  expect_equal(r$dev, d$dev, tolerance = 1e-10)
  # costs that are not whole numbers: glm() with the same prior weights
  v <- ifelse(y == 1, 2.5, 1)
  g <- suppressWarnings(stats::glm(y ~ x, family = stats::binomial(),
                                   weights = v,
                                   control = list(epsilon = 1e-14)))
  s <- lgtreg(x, y, w = v)
  expect_equal(unname(s$coef), unname(stats::coef(g)), tolerance = 1e-8)
  expect_equal(unname(s$se), unname(sqrt(diag(stats::vcov(g)))),
               tolerance = 1e-7)
  expect_equal(s$dev, stats::deviance(g), tolerance = 1e-8)
  expect_identical(lgtreg(x, y, w = rep(1, 80)), lgtreg(x, y))
  expect_error(lgtreg(x, y, w = c(0, rep(1, 79))), "`w`")
  expect_error(lgtreg(x, y, w = 1:3), "`w`")
})

test_that("the learners stop on bad input, naming the argument", {
  x <- ref$x[1:40, ]
  y <- ref$y[1:40]
  yb <- ref$yb[1:40]
  errs("enpath", list(
    list("`x` must be a numeric matrix", as.data.frame(x), y),
    list("`x` must be a numeric matrix", x[, 1], y),
    list("`x` must be finite", replace(x, 3, NA), y),
    list("two rows and one column", x[1, , drop = FALSE], y[1]),
    list("`y` must have length 40", x, y[-1]),
    list("`fam` must be one of", x, y, "poisson"),
    list("`fam` must be one of", x, y, NA_character_),
    list("`y` must be 0 or 1", x, y, "binomial"),
    list("`y` is constant", x, rep(1, 40)),
    list("`y` is constant", x, rep(1, 40), "binomial"),
    list("`alpha`", x, y, alpha = 2),
    list("`nlam`", x, y, nlam = 0),
    list("`lmr`", x, y, lmr = 1),
    list("`lambda` must be decreasing", x, y, lambda = c(0.1, 0.2)),
    list("`lambda` must be at least 0", x, y, lambda = -1),
    list("`fold` must be whole", x, y, fold = rep(1.5, 40)),
    list("at least two folds", x, y, fold = rep(1, 40)),
    list("leaves fold 2 empty", x, y, fold = rep(c(1, 3), 20)),
    list("`tol`", x, y, tol = 0),
    list("`maxit`", x, y, maxit = 0.5),
    list("no fit", x, y, maxit = 1, tol = 1e-30),
    list("`scr`", x, y, scr = NA)
  ))
  sep <- as.numeric(x[, 1] > mean(x[, 1]))
  errs("lgtreg", list(
    list("`x` must be a numeric matrix", "a", yb),
    list("`y` must be 0 or 1", x, y),
    list("`y` is constant", x, rep(0, 40)),
    list("more rows than columns", x[1:9, ], rep(0:1, length.out = 9)),
    list("`tol`", x, yb, tol = -1),
    list("`maxit`", x, yb, maxit = NA),
    list("no fit", x[, 1, drop = FALSE], sep)
  ))
})

test_that("enpath() refuses a path longer than its bound", {
  set.seed(1)
  x <- matrix(rnorm(40), 20)
  expect_error(enpath(x, rnorm(20), nlam = 1e9),
               "enpath: `nlam` must be at most 67108864.", fixed = TRUE)
})
