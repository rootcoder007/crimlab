# sgbst(fam = "adam1"): AdaBoost.M1 with stumps against the algorithm
# written independently in plain R (exhaustive weighted Gini stumps).

stumpr <- function(x, k, w, K) {
  gi <- function(s) {
    cw <- tapply(w[s], factor(k[s], 0:(K - 1)), sum, default = 0)
    sum(cw) - sum(cw^2) / max(sum(cw), 1e-300)
  }
  best <- list(g = gi(rep(TRUE, length(k))) - 1e-12 * sum(w))
  for (j in seq_len(ncol(x))) {
    u <- sort(unique(x[, j]))
    if (length(u) < 2) next
    for (c in (u[-1] + u[-length(u)]) / 2) {
      L <- x[, j] <= c
      g <- gi(L) + gi(!L)
      if (g < best$g) best <- list(g = g, j = j, c = c)
    }
  }
  cls <- function(s) {
    which.max(tapply(w[s], factor(k[s], 0:(K - 1)), sum, default = 0)) - 1
  }
  L <- x[, best$j] <= best$c
  ifelse(L, cls(L), cls(!L))
}

test_that("weights, alphas and votes follow Freund and Schapire", {
  set.seed(3)
  x <- cbind(runif(60), runif(60))
  k <- as.integer(x[, 1] + x[, 2] + rnorm(60, sd = 0.3) > 1)
  y <- factor(c("no", "yes")[k + 1])
  f <- sgbst(x, y, fam = "adam1", ntree = 6, nsplit = 1, minnode = 1)
  expect_output(print(f))
  w <- rep(1 / 60, 60)
  V <- matrix(0, 60, 2)
  al <- er <- numeric(0)
  for (m in 1:6) {
    g <- stumpr(x, k, w, 2)
    e <- sum(w[g != k])
    a <- log((1 - e) / e)
    al <- c(al, a)
    er <- c(er, e)
    V[cbind(1:60, g + 1)] <- V[cbind(1:60, g + 1)] + a
    w <- w * exp(a * (g != k))
    w <- w / sum(w)
  }
  expect_equal(f$alpha, al, tolerance = 1e-10)
  expect_equal(f$err, er, tolerance = 1e-10)
  expect_equal(unname(f$votes), V, tolerance = 1e-10)
  expect_equal(predict(f, x, "votes"), f$votes, ignore_attr = TRUE,
               tolerance = 1e-12)
  expect_identical(predict(f, x), f$class)
  expect_identical(f$pred, f$class)
})

test_that("three classes, early stop, refusals", {
  set.seed(4)
  x <- cbind(runif(90), runif(90))
  y <- factor(cut(x[, 1], c(0, 0.3, 0.7, 1), labels = c("a", "b", "c")))
  f <- sgbst(x, y, fam = "adam1", ntree = 20, nsplit = 2, minnode = 1)
  # a depth-2 tree separates the three intervals: no error, one tree
  expect_equal(f$ntree, 1L, tolerance = testthat_tolerance())
  expect_equal(f$err, 0, tolerance = testthat_tolerance())
  expect_identical(f$class, y)
  expect_output(print(f), "AdaBoost.M1")
  expect_error(sgbst(x, rep("a", 90), fam = "adam1"), "constant")
  expect_error(sgbst(x, y, fam = "adam1", nsplit = 0), "depth")
})
