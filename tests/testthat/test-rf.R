# The forest against ranger on known functions, with ranger's errors from
# dev/ref-rf.R; the kernel's own checks are in src/t_rf.cpp.
ref <- readRDS(test_path("ref-rf.rds"))

test_that("rfor's error is within 15 per cent of ranger's, like for like", {
  # ranger's defaults: mtry floor(sqrt(6)) = 2, node size 5 (10 for a
  # probability), bags of all rows with replacement
  e <- mean(vapply(1:5, function(s) {
    mean((rfor(ref$x, ref$y, ref$xt, mtry = 2, seed = s)$pred - ref$ft)^2)
  }, 0))
  expect_lt(e, 1.15 * ref$reg)
  e <- mean(vapply(1:5, function(s) {
    mean((rfor(ref$x, ref$yb, ref$xt, mtry = 2, minnode = 10,
               seed = s)$pred - ref$pt)^2)
  }, 0))
  expect_lt(e, 1.15 * ref$prob)
  # its own defaults stay within the same bound on the regression
  e <- mean(vapply(1:5, function(s) {
    mean((rfor(ref$x, ref$y, ref$xt, seed = s)$pred - ref$ft)^2)
  }, 0))
  expect_lt(e, 1.15 * ref$reg)
})

test_that("rfor is fixed by its seed and blind to increasing transforms", {
  a <- rfor(ref$x, ref$y, ref$xt, ntree = 50, seed = 3)
  expect_identical(rfor(ref$x, ref$y, ref$xt, ntree = 50, seed = 3), a)
  expect_false(identical(rfor(ref$x, ref$y, ref$xt, ntree = 50,
                              seed = 4)$pred, a$pred))
  b <- rfor(exp(ref$x), ref$y, exp(ref$xt), ntree = 50, seed = 3)
  expect_identical(b, a)
  # rows in another order: another forest, the same error up to noise
  o <- sample(nrow(ref$x))
  c1 <- rfor(ref$x[o, ], ref$y[o], ref$xt, ntree = 200, seed = 3)
  expect_lt(abs(mean((c1$pred - ref$ft)^2) -
                  mean((rfor(ref$x, ref$y, ref$xt, ntree = 200,
                             seed = 3)$pred - ref$ft)^2)), 0.1)
  expect_length(a$oob, nrow(ref$x))
  h <- rfor(ref$x, ref$y, ref$xt, ntree = 100, frac = 0.5, repl = FALSE,
            hon = TRUE, imb = 0.05)
  expect_lt(mean((h$pred - ref$ft)^2), 2 * ref$reg)
  s <- rfor(ref$x, ref$y, ntree = 20, mtry = 6, frac = 0.5, repl = FALSE)
  expect_length(s$pred, nrow(ref$x))
})

test_that("rfor(w = ) without bootstrap is the weighted tree, literally", {
  # one split (minnode 9 of 10 rows): the weighted stump written out
  x <- matrix(c(0.3, 1.9, -0.7, 2.4, 0.8, -1.5, 1.1, 3.0, -0.2, 1.6))
  y <- c(1.2, 3.1, 0.4, 2.2, 0.9, -0.8, 2.7, 4.1, 0.1, 1.5)
  w <- c(1, 2.5, 0.5, 3, 1, 1.5, 0.25, 2, 1, 4)
  nx <- matrix(c(-2, -0.45, 0.05, 1.35, 2.1, 3.3))
  r <- rfor(x, y, newx = nx, ntree = 1, mtry = 1, minnode = 9, frac = 1,
            repl = FALSE, w = w)
  s <- sort(unique(x[, 1]))
  cut <- (s[-1] + s[-length(s)]) / 2
  crit <- vapply(cut, function(cc) {
    l <- x[, 1] <= cc
    sum(w[l] * y[l])^2 / sum(w[l]) + sum(w[!l] * y[!l])^2 / sum(w[!l])
  }, 0)
  cc <- cut[which.max(crit)]
  l <- x[, 1] <= cc
  m <- c(sum(w[l] * y[l]) / sum(w[l]), sum(w[!l] * y[!l]) / sum(w[!l]))
  expect_equal(r$pred, ifelse(nx[, 1] <= cc, m[1], m[2]), tolerance = 1e-12)
  # the same stump without weights splits elsewhere here
  u <- rfor(x, y, newx = nx, ntree = 1, mtry = 1, minnode = 9, frac = 1,
            repl = FALSE)
  expect_gt(max(abs(u$pred - r$pred)), 0.1)
  # whole-number weights: the trees of the rows written out w times
  set.seed(5)
  x2 <- matrix(rnorm(60), 30)
  y2 <- x2[, 1] - x2[, 2] + rnorm(30)
  k <- rep(1:3, 10)
  i <- rep(seq_len(30), k)
  a <- rfor(x2, y2, ntree = 5, mtry = 2, minnode = 1, frac = 1,
            repl = FALSE, w = k)
  b <- rfor(x2[i, ], y2[i], newx = x2, ntree = 5, mtry = 2, minnode = 1,
            frac = 1, repl = FALSE)
  expect_equal(a$pred, b$pred, tolerance = 1e-10)
  # weights of 1 in the criterion are no weights
  expect_identical(rfor(x2, y2, ntree = 5, frac = 0.8, repl = FALSE,
                        w = rep(1, 30)),
                   rfor(x2, y2, ntree = 5, frac = 0.8, repl = FALSE))
})

test_that("rfor(w = ) bootstrap draws follow the weights", {
  # unsplit trees (minnode = n): each tree is the mean of its bag, so the
  # forest's mean is the weighted mean of y within its Monte Carlo error
  set.seed(7)
  x <- matrix(rnorm(40))
  y <- rnorm(40) + rep(c(0, 2), 20)
  w <- rep(c(1, 4), 20)
  r <- rfor(x, y, newx = x[1:2, , drop = FALSE], ntree = 4000, mtry = 1,
            minnode = 40, w = w, seed = 3)
  mw <- sum(w * y) / sum(w)
  se <- sqrt(sum(w * (y - mw)^2) / sum(w) / 40 / 4000)
  expect_lt(abs(r$pred[1] - mw), 4 * se)
  expect_gt(abs(mean(y) - mw), 40 * se)
  # with splits: the forest on the rows written out w times, its bags of
  # the same size (frac = n / N), agrees within Monte Carlo error
  x2 <- matrix(rnorm(80), 40)
  y2 <- x2[, 1] + rnorm(40)
  k <- ifelse(y2 > 0, 4, 1)
  i <- rep(seq_len(40), k)
  nx <- matrix(rnorm(40), 20)
  a <- rfor(x2, y2, newx = nx, ntree = 3000, mtry = 2, w = k, seed = 1)
  b <- rfor(x2[i, ], y2[i], newx = nx, ntree = 3000, mtry = 2,
            frac = 40 / length(i), seed = 2)
  u <- rfor(x2, y2, newx = nx, ntree = 3000, mtry = 2, seed = 1)
  expect_lt(mean(abs(a$pred - b$pred)), 0.2 * mean(abs(a$pred - u$pred)))
})

test_that("rfor stops on bad input, naming the argument", {
  x <- ref$x[1:20, ]
  y <- ref$y[1:20]
  errs("rfor", list(
    list("`x` must be a numeric matrix", y, y),
    list("at least two rows", x[1, , drop = FALSE], y[1]),
    list("`y` must have length 20", x, y[-1]),
    list("`newx` must have the 6 columns", x, y, x[, -1]),
    list("`ntree`", x, y, ntree = 0),
    list("`mtry` must be one whole", x, y, mtry = 0),
    list("`mtry` must be at most", x, y, mtry = 7),
    list("`minnode`", x, y, minnode = 0),
    list("`frac` must be greater than 0", x, y, frac = 0),
    list("`frac` must be at most 1", x, y, frac = 2),
    list("`frac` leaves too few rows", x, y, frac = 0.01),
    list("`frac` leaves too few rows", x, y, frac = 0.06, hon = TRUE),
    list("`hon`", x, y, hon = NA),
    list("`imb` must be at least 0", x, y, imb = -1),
    list("`imb` must be below 0.5", x, y, imb = 0.5),
    list("`repl`", x, y, repl = NA),
    list("`seed`", x, y, seed = -2)
  ))
})

test_that("a kept forest forecasts new rows as the fit does, to the bit", {
  set.seed(4)
  x <- matrix(rnorm(300 * 3), 300)
  y <- x[, 1] - x[, 2]^2 + rnorm(300, sd = 0.2)
  z <- matrix(rnorm(40 * 3), 40)
  for (a in list(list(), list(hon = TRUE), list(repl = FALSE, frac = 0.7),
                 list(w = rep(1:3, 100)), list(mtry = 1, minnode = 1))) {
    f <- do.call(rfor, c(list(x, y, z, ntree = 30, seed = 3), a))
    k <- do.call(rfor, c(list(x, y, ntree = 30, seed = 3, keep = TRUE), a))
    expect_s3_class(k, "rfor")
    expect_identical(predict(k, z), f$pred)
    expect_identical(k$oob, f$oob)
  }
  # the forecast written out: walk each tree from its first node
  walk <- function(m, r) {
    v <- numeric(length(m$off) - 1L)
    for (b in seq_along(v)) {
      at <- m$off[b] + 1L
      while (m$var[at] >= 0L) {
        at <- 1L + if (r[m$var[at] + 1L] <= m$cut[at]) m$lft[at] else m$rgt[at]
      }
      v[b] <- m$val[at]
    }
    mean(v)
  }
  k <- rfor(x, y, ntree = 30, seed = 3, keep = TRUE, hon = TRUE)
  expect_equal(apply(z, 1L, walk, m = k$mdl), predict(k, z),
               tolerance = 1e-14)
  # a 0/1 outcome: probabilities
  yb <- as.numeric(y > 0)
  k <- rfor(x, yb, ntree = 20, keep = TRUE)
  expect_true(all(predict(k, z) >= 0 & predict(k, z) <= 1))
  expect_null(rfor(x, y, ntree = 2)$mdl)
  expect_identical(names(rfor(x, y, ntree = 2)), c("pred", "oob"))
  expect_error(predict(rfor(x, y, ntree = 2, keep = TRUE), z[, 1:2]),
               "the 3 columns of `x`")
  expect_error(predict.rfor(rfor(x, y, ntree = 2), z), "keep = TRUE")
  expect_error(rfor(x, y, ntree = 2, keep = NA), " must be TRUE or FALSE")
})
