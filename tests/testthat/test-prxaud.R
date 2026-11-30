test_that("prxaud with the logit agrees with glm() on the same folds", {
  set.seed(31)
  n <- 240
  a <- rbinom(n, 1, 0.5)
  x <- cbind(prior = rpois(n, 1 + a), age = round(rnorm(n, 30, 8)),
             noise = rnorm(n))
  y <- rbinom(n, 1, plogis(-1 + 0.6 * x[, 1] - 0.03 * x[, 2]))
  r <- prxaud(x, y, a, lrn = "logit", nfold = 4, seed = 7)
  f <- integer(n)
  f[order(cunif(n, 7))] <- rep_len(1:4, n)
  oof <- function(cols, out) {
    p <- numeric(n)
    for (k in 1:4) {
      d <- data.frame(o = out, x[, cols, drop = FALSE])
      m <- stats::glm(o ~ ., binomial, d[f != k, ], control = list(
        epsilon = 1e-14, maxit = 100))
      p[f == k] <- stats::predict(m, d[f == k, ], type = "response")
    }
    p
  }
  auc <- function(p, o) {
    rk <- rank(p)
    (sum(rk[o == 1]) - sum(o) * (sum(o) + 1) / 2) / (sum(o) * sum(1 - o))
  }
  p0 <- oof(1:3, y)
  expect_equal(r$tab$brier[1], mean((p0 - y)^2), tolerance = 1e-8)
  expect_equal(r$tab$auc[1], auc(p0, y), tolerance = 1e-12)
  expect_equal(r$auc, auc(oof(1:3, a), a), tolerance = 1e-12)
  p1 <- oof(2:3, y)
  expect_equal(r$tab$brier[2], mean((p1 - y)^2), tolerance = 1e-8)
  expect_equal(r$tab$dbrier[2], mean((p1 - y)^2) - mean((p0 - y)^2),
               tolerance = 1e-8)
  ct <- mean(y)
  fl <- p0 >= ct
  expect_equal(r$tab$gflag[1], mean(fl[a == 1]) - mean(fl[a == 0]),
               tolerance = 1e-15)
  expect_equal(r$tab$gfpr[1], mean(fl[a == 1 & y == 0]) -
                 mean(fl[a == 0 & y == 0]), tolerance = 1e-15)
  expect_equal(r$tab$gfnr[1], mean(!fl[a == 1 & y == 1]) -
                 mean(!fl[a == 0 & y == 1]), tolerance = 1e-15)
  expect_identical(r$tab$drop, c("", "prior", "age", "noise"))
  # a noise column costs nothing beyond fold noise
  expect_lt(abs(r$tab$dbrier[4]), 0.01)
  s <- prxaud(x, y, a, drop = list(c("prior", "age")), lrn = "logit",
              nfold = 4, seed = 7)
  expect_identical(s$tab$drop, c("", "prior+age"))
  expect_equal(s$tab$brier[2], mean((oof(3, y) - y)^2), tolerance = 1e-8)
})

test_that("prxaud: a copy of the attribute is recovered; forest; refusals", {
  set.seed(2)
  n <- 200
  a <- rbinom(n, 1, 0.5)
  x <- cbind(copy = a, z = rnorm(n))
  y <- rbinom(n, 1, 0.3 + 0.3 * a)
  r <- prxaud(x, y, ifelse(a == 1, "b", "w"), ntree = 50, nfold = 3)
  # grp "w" is second in sorted order, so recovery is of a == 0: AUC 1
  expect_equal(r$auc, 1, tolerance = testthat_tolerance())
  expect_identical(prxaud(x, y, a, ntree = 50, nfold = 3)$tab,
                   prxaud(x, y, a, ntree = 50, nfold = 3)$tab)
  expect_error(prxaud(cbind(x, d = 2 * x[, 2]), y, a, lrn = "logit"),
               "prxaud: column `d` of `x` is a linear combination")
  expect_error(prxaud(x, y, rep(1, n)), "prxaud: `grp` must hold exactly two")
  expect_error(prxaud(x, rep(0, n), a), "prxaud: `y` must take both values")
  expect_error(prxaud(x, y, a, drop = "q"), "prxaud: `drop` must name")
  expect_error(prxaud(x, y, a, lrn = "svm"), "prxaud: `lrn` must be one of")
  xs <- cbind(s = c(rep(0, 100), rep(1, 100)))
  expect_error(prxaud(xs, xs[, 1], a, lrn = "logit", nfold = 2),
               "prxaud: the logistic fit of `y` found no fit in fold 1")
  xn <- x
  xn[1, 2] <- NA
  expect_error(prxaud(xn, y, a), "prxaud: `x` has missing values")
  expect_equal(prxaud(xn, y, a, narm = TRUE, ntree = 20)$ndrop, 1L,
      tolerance = testthat_tolerance())
  expect_output(print(r), "prxaud: 200 cases")
})

test_that("prxaud: the permutation test of recovery, by hand", {
  set.seed(17)
  n <- 120
  a <- rbinom(n, 1, 0.5)
  x <- cbind(p = rnorm(n, 0.4 * a), q = rnorm(n))
  y <- rbinom(n, 1, 0.4)
  st <- rep(c("s1", "s2", "s3"), 40)
  r <- prxaud(x, y, a, lrn = "logit", nfold = 3, seed = 5, nperm = 19,
              strata = st)
  f <- integer(n)
  f[order(cunif(n, 5))] <- rep_len(1:3, n)
  oofa <- function(o) {
    p <- numeric(n)
    for (k in 1:3) {
      d <- data.frame(o = o, x)
      m <- stats::glm(o ~ ., binomial, d[f != k, ],
                      control = list(epsilon = 1e-14, maxit = 100))
      p[f == k] <- stats::predict(m, d[f == k, ], type = "response")
    }
    rk <- rank(p)
    (sum(rk[o == 1]) - sum(o) * (sum(o) + 1) / 2) / (sum(o) * sum(1 - o))
  }
  a0 <- oofa(a)
  expect_equal(r$auc, a0, tolerance = 1e-12)
  sc <- match(st, sort(unique(st)))
  o0 <- order(sc)
  hit <- 0
  for (e in floor(cunif(19, 5) * 2^52)) {
    ap <- a
    ap[order(sc, cunif(n, e))] <- a[o0]
    hit <- hit + (oofa(ap) >= a0 - 1e-9)
  }
  expect_equal(r$pperm, (1 + hit) / 20, tolerance = 1e-15)
  # a copy of the attribute: no permutation reaches it
  xc <- cbind(copy = a + rnorm(n, sd = 0.01), q = x[, 2])
  s <- prxaud(xc, y, a, ntree = 50, nfold = 3, nperm = 9)
  expect_equal(s$pperm, 0.1)
  expect_true(is.na(prxaud(x, y, a, lrn = "logit")$pperm))
})
