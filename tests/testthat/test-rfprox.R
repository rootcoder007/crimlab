# rfcls(prox =, gini =) and rfimp(): the walk, proximities and Gini
# importance against hand computations on a forest written out by hand.

# two trees in the portable form of rfcls(): tree 1 splits column 1 at
# 0.5 (leaves: class 0, class 1); tree 2 splits column 2, a category of
# three levels, sending level 0 and 2 left (leaves: class 1, class 0)
hm <- list(off = c(0L, 3L, 6L), var = c(0L, -1L, -1L, 1L, -1L, -1L),
           cut = c(0.5, 0, 0, 0, 0, 0), cat = c(-1L, -1L, -1L, 0L, -1L, -1L),
           cs = c(0L, 1L, 0L, 1L), rgt = c(2L, -1L, -1L, 5L, -1L, -1L),
           lc = c(0L, 0L, 1L, 0L, 1L, 0L))
hx <- cbind(c(0.2, 0.7, 0.4, 0.9), c(0, 1, 2, 1))

test_that("the walk reaches the leaves the splits say", {
  w <- .rfwalk(hm, hx, ncat = c(0L, 3L))
  expect_equal(w$node, cbind(c(1, 2, 1, 2), c(4, 5, 4, 5)),
      tolerance = testthat_tolerance())
  # an unseen category (code -1 block entry 0) goes right
  expect_equal(.rfwalk(hm, cbind(0.1, 5), c(0L, 3L))$node[1, 2], 5,
      tolerance = testthat_tolerance())
})

test_that("proximities are shares of trees with a common leaf", {
  P <- .rfprx(.rfwalk(hm, hx, c(0L, 3L))$node)
  expect_equal(P, outer(1:4, 1:4, function(i, j) (i %% 2 == j %% 2) * 1),
      tolerance = testthat_tolerance())
  nd <- cbind(c(1, 1, 2), c(4, 5, 5))
  expect_equal(.rfprx(nd), rbind(c(1, 0.5, 0), c(0.5, 1, 0.5),
                                 c(0, 0.5, 1)),
                                     tolerance = testthat_tolerance())
})

test_that("Gini importance is the weighted decrease of impurity", {
  k <- c(0L, 1L, 0L, 0L)
  w <- c(1, 1, 1, 2)
  r <- .rfwalk(hm, hx, c(0L, 3L), k, w, 2L)
  # root counts: class 0 weight 4, class 1 weight 1
  expect_equal(r$cnt[1, ], c(4, 1), tolerance = testthat_tolerance())
  g <- function(a) sum(a) * (1 - sum((a / sum(a))^2))
  # tree 1: left {1, 3} = (2, 0), right {2, 4} = (2, 1)
  d1 <- g(c(4, 1)) - g(c(2, 0)) - g(c(2, 1))
  # tree 2: left {1, 3} codes 0 and 2 = (2, 0), right {2, 4} = (2, 1)
  d2 <- g(c(4, 1)) - g(c(2, 0)) - g(c(2, 1))
  expect_equal(.rfgini(hm, r$cnt, 2L), c(d1, d2) / 2 / 5,
      tolerance = testthat_tolerance())
})

test_that("rfcls() returns proximities and Gini importance", {
  set.seed(8)
  x <- cbind(a = runif(60), b = runif(60), z = rnorm(60))
  x[2, ] <- x[1, ]
  y <- factor(ifelse(x[, 1] + 0.3 * rnorm(60) > 0.5, "yes", "no"))
  f <- rfcls(x, y, ntree = 50, prox = TRUE, gini = TRUE)
  expect_null(f$mdl)
  expect_equal(dim(f$prox), c(60L, 60L), tolerance = testthat_tolerance())
  expect_equal(diag(f$prox), rep(1, 60), tolerance = testthat_tolerance())
  expect_equal(f$prox, t(f$prox), tolerance = testthat_tolerance())
  expect_equal(f$prox[1, 2], 1, tolerance = testthat_tolerance())
  expect_named(f$gini, c("a", "b", "z"))
  expect_gt(f$gini[["a"]], f$gini[["z"]])
  k <- rfcls(x, y, ntree = 50, prox = TRUE, keep = TRUE)
  expect_equal(k$prox, f$prox, tolerance = testthat_tolerance())
  expect_equal(k$prox, .rfprx(.rfwalk(k$mdl, x, k$xi$ncat)$node, k$inb),
      tolerance = testthat_tolerance())
})

test_that("rfimp() fills missing values from the proximities", {
  set.seed(9)
  x <- data.frame(a = rnorm(80), b = rnorm(80),
                  g = factor(sample(c("p", "q"), 80, TRUE)))
  y <- factor(ifelse(x$a > 0, "yes", "no"))
  x$a[c(3, 7)] <- NA
  x$g[5] <- NA
  r <- rfimp(x, y, iter = 1, ntree = 30)
  expect_false(anyNA(r$x))
  expect_equal(unname(r$miss), c(2, 0, 1), tolerance = testthat_tolerance())
  expect_length(r$err, 1L)
  # one round by hand: the start fill, the forest, the weighted means
  d <- x
  d$a[c(3, 7)] <- median(x$a, na.rm = TRUE)
  d$g[5] <- names(which.max(table(x$g)))
  f <- rfcls(d, y, ntree = 30, seed = 1, prox = TRUE)
  o <- which(!is.na(x$a))
  expect_equal(r$x$a[3], sum(f$prox[3, o] * x$a[o]) / sum(f$prox[3, o]),
      tolerance = testthat_tolerance())
  expect_identical(r$x$b, x$b)
  expect_error(rfimp(data.frame(a = c(NA, NA)), factor(1:2)),
               "no observed value: a")
})
