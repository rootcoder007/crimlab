# ctrhon(): the criterion and the chosen split against every cut by the
# definition, honesty (estimation rows never move the tree), the leaf
# estimates written out, recovery of a known split, the refusals.

# Q of the partition given by leaf labels lt of the training scores gt.
ctq <- function(gt, lt, nt, ne) {
  m <- tapply(gt, lt, mean)
  sum(table(lt) * m^2) / nt - (1 / nt + 1 / ne) * sum(tapply(gt, lt, var))
}

test_that("ctrhon: depth 1 against every cut by the definition", {
  x <- cbind(a = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
             b = c(5, 3, 8, 1, 9, 2, 7, 4, 10, 6))
  g <- c(0, 1, -1, 0, 4, 5, 3, 6, 4, 5)
  # ten training rows and ten estimation rows at the same points
  x2 <- rbind(x, x)
  g2 <- c(g, g + c(1, -1))
  sp <- rep(c(TRUE, FALSE), each = 10)
  f <- ctrhon(x2, score = g2, split = sp, depth = 1, minnode = 2)
  q0 <- ctq(g, rep(1, 10), 10, 10)
  best <- -Inf
  for (j in 1:2) for (c in sort(unique(x[, j]))[-10]) {
    l <- x[, j] <= c
    if (sum(l) < 2 || sum(!l) < 2) next
    v <- ctq(g, l, 10, 10) - q0
    if (v > best) {
      best <- v
      bj <- j
      bc <- c
    }
  }
  expect_identical(f$tree$col[1], bj)
  expect_identical(f$tree$cut[1], bc)
  expect_equal(f$tree$gain[1], best, tolerance = 1e-12)
  expect_identical(c(bj, bc), c(1, 4))
  # leaves: the means of the estimation rows' scores
  le <- x[, bj] <= bc
  ge <- g2[11:20]
  lv <- f$tree[is.na(f$tree$col), ]
  expect_equal(lv$est, c(mean(ge[le]), mean(ge[!le])), tolerance = 1e-14)
  expect_equal(lv$se, c(sd(ge[le]) / sqrt(4), sd(ge[!le]) / sqrt(6)),
               tolerance = 1e-14)
  expect_equal(lv$lo, lv$est - qnorm(0.975) * lv$se, tolerance = 1e-14)
  expect_equal(f$crit, ctq(g, le, 10, 10), tolerance = 1e-12)
  expect_equal(f$tau, ifelse(c(le, le), lv$est[1], lv$est[2]),
      tolerance = testthat_tolerance())
  expect_identical(lv$nest, c(4L, 6L))
})

test_that("ctrhon: estimation rows never move the tree", {
  set.seed(4)
  n <- 600
  x <- matrix(runif(n * 3), n)
  g <- 2 * (x[, 2] > 0.5) + rnorm(n)
  a <- ctrhon(x, score = g, depth = 3, minnode = 20, seed = 2)
  g2 <- g
  g2[!a$split] <- rnorm(sum(!a$split), sd = 10)
  b <- ctrhon(x, score = g2, depth = 3, minnode = 20, seed = 2)
  expect_identical(b$split, a$split)
  cols <- c("node", "col", "cut", "left", "right", "n", "gain", "nest")
  expect_identical(b$tree[cols], a$tree[cols])
  expect_false(isTRUE(all.equal(b$tree$est, a$tree$est)))
  # every leaf estimate is the mean of its estimation rows only
  e <- !a$split
  m <- tapply(g[e], factor(a$leaf[e], a$tree$node), mean)
  l <- is.na(a$tree$col)
  expect_equal(a$tree$est[l], as.vector(m[l]), tolerance = 1e-14)
  # training rows' scores do move it
  g3 <- g
  g3[a$split] <- rnorm(sum(a$split))
  c3 <- ctrhon(x, score = g3, depth = 3, minnode = 20, seed = 2)
  expect_false(identical(c3$tree[cols], a$tree[cols]))
})

test_that("ctrhon: a known split, inputs, predict, order", {
  set.seed(1)
  n <- 4000
  x <- matrix(runif(n * 3), n, dimnames = list(NULL, c("u", "v", "w")))
  d <- rbinom(n, 1, 0.5)
  y <- x[, 1] + d * (x[, 2] > 0.5) + rnorm(n, sd = 0.5)
  f <- ctrhon(x, y, d, m1 = 0, m0 = 0, ps = 0.5, depth = 1,
              minnode = 50)
  expect_identical(f$tree$var[1], "v")
  expect_equal(f$tree$cut[1], 0.5, tolerance = 0.05)
  expect_equal(f$tree$est[2:3], c(0, 1), tolerance = 0.25)
  g <- (y * (d - 0.5)) / 0.25
  expect_identical(ctrhon(x, score = g, depth = 1, minnode = 50)$tree,
                   f$tree)
  expect_identical(ctrhon(x, score = cbind(0, g), depth = 1,
                          minnode = 50)$tree, f$tree)
  expect_identical(predict(f, x), f$tau)
  expect_identical(predict(f, as.data.frame(x[1:3, ])), f$tau[1:3])
  # the row order does not matter with the split given
  o <- sample(n)
  p <- ctrhon(x[o, ], score = g[o], split = f$split[o], depth = 2,
              minnode = 50)
  q <- ctrhon(x, score = g, split = f$split, depth = 2, minnode = 50)
  expect_equal(p$tree[c("col", "cut", "n", "nest")],
               q$tree[c("col", "cut", "n", "nest")],
                   tolerance = testthat_tolerance())
  expect_equal(p$tree$est, q$tree$est, tolerance = 1e-12)
  # depth 0 is one leaf; on noise the greedy search still splits, and
  # the honest leaf estimates stay centred on the truth, 0
  expect_identical(nrow(ctrhon(x, score = g, depth = 0)$tree), 1L)
  z <- ctrhon(x, score = rnorm(n), depth = 3, minnode = 50)$tree
  z <- z[is.na(z$col), ]
  expect_lt(max(abs(z$est / z$se)), 3.5)
  # R's random state is left as it was
  set.seed(3)
  s <- .Random.seed
  ctrhon(x, score = g, depth = 1)
  expect_identical(.Random.seed, s)
  expect_output(print(f), "ctrhon: honest causal tree, 2000 training")
})

test_that("ctrhon: refusals", {
  x <- matrix(runif(40), 20)
  g <- rnorm(20)
  expect_error(ctrhon(x, score = g, split = rep(TRUE, 19)),
               "`split` must be TRUE or FALSE for each of the 20 rows")
  expect_error(ctrhon(x, score = g, split = rep(TRUE, 20)),
               "one estimation row")
  expect_error(ctrhon(x, score = g, minnode = 1), "`minnode`")
  expect_error(ctrhon(x, score = g, frac = 1), "`frac` must be above 0")
  expect_error(ctrhon(x[1:5, ], score = g), "one row per observation")
  expect_error(ctrhon(x, y = g, d = rep(0:1, 10)), "must all be given")
  f <- ctrhon(x, score = g, minnode = 2)
  expect_error(predict(f, x[, 1]), "`newx` must have the 2 columns")
})
