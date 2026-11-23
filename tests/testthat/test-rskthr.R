# eqthr(): the detention quotas of the specification (KX3), rules worked
# by hand, the randomised rule at tied scores computed from its
# definition, the Neyman-Pearson property against every deterministic
# cut, edge cases and refusals.

test_that("quotas of 1 and 2 detain 0.9, then 0.8 and 0.6", {
  g <- rep(c("a", "b"), each = 4)
  s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
  r <- eqthr(s, NULL, g, crit = "use", target = c(a = 0.25, b = 0.5))
  expect_s3_class(r, "eqthr")
  expect_equal(r$p, c(1, 0, 0, 0, 1, 1, 0, 0))
  expect_equal(r$rule$cut, c(0.7, 0.4))
  expect_equal(r$rule$q, c(0, 0))
  expect_equal(r$tab$use, c(0.25, 0.5))
  # the unconstrained rule at three detentions takes 0.9, 0.8, 0.7
  expect_equal(which(rank(-s) <= 3), c(1L, 2L, 5L))
  # targets in the order of the groups, and named in another order
  r2 <- eqthr(s, NULL, g, crit = "use", target = c(b = 0.5, a = 0.25))
  expect_equal(r2$p, r$p)
  expect_equal(eqthr(s, NULL, g, crit = "use", target = c(0.25, 0.5))$p,
               r$p)
  expect_true(all(is.nan(r$tab$tpr)))
  expect_output(print(r), "Cuts by group for a stated use")
})

test_that("fpr takes the last rule at the rate, tpr the first", {
  g <- rep(c("a", "b"), each = 4)
  s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
  y <- c(1, 0, 1, 0, 1, 1, 0, 0)
  # group a: flagging 0.9, 0.7 gives one false positive of two; adding
  # 0.3 (a positive) keeps it: the last such rule flags 0.9, 0.7, 0.3
  r <- eqthr(s, y, g, crit = "fpr", target = 0.5)
  expect_equal(r$p, c(1, 1, 1, 0, 1, 1, 1, 0))
  expect_equal(r$rule$cut, c(0.1, 0.2))
  expect_equal(r$tab$fpr, c(0.5, 0.5))
  expect_equal(r$tab$tpr, c(1, 1))
  # tpr 0.5: one positive of two, the fewest false positives
  r <- eqthr(s, y, g, crit = "tpr", target = 0.5)
  expect_equal(r$p, c(1, 0, 0, 0, 1, 0, 0, 0))
  expect_equal(r$rule$cut, c(0.7, 0.6))
  expect_equal(r$tab$fpr, c(0, 0))
})

test_that("tied scores give a randomised rule with exact rates", {
  s <- c(1, 1, 1, 2, 2, 2)
  y <- c(0, 0, 1, 0, 1, 1)
  r <- eqthr(s, y, rep("a", 6), crit = "fpr", target = 0.5)
  # three negatives, 1.5 to flag: the one at 2, half of the two at 1
  expect_equal(r$rule$cut, 1)
  expect_equal(r$rule$q, 0.25, tolerance = 1e-15)
  p <- as.numeric(s > 1) + 0.25 * (s == 1)
  expect_equal(r$p, p)
  expect_equal(r$tab$fpr, sum(p * (1 - y)) / 3, tolerance = 1e-15)
  expect_equal(r$tab$tpr, sum(p * y) / 3, tolerance = 1e-15)
  expect_equal(r$tab$ppv, sum(p * y) / sum(p), tolerance = 1e-15)
  expect_equal(r$tab$fnn, sum((1 - p) * y) / 6, tolerance = 1e-15)
  # everybody and nobody
  expect_equal(eqthr(s, y, rep("a", 6), "fpr", 1)$rule$cut, -Inf)
  expect_equal(eqthr(s, y, rep("a", 6), "fpr", 1)$p, rep(1, 6))
  expect_equal(eqthr(s, y, rep("a", 6), "tpr", 0)$p, rep(0, 6))
  # constant scores: only the probability moves
  r <- eqthr(rep(3, 4), c(0, 1, 0, 1), rep("a", 4), "use", 0.25)
  expect_equal(c(r$rule$cut, r$rule$q), c(3, 0.25))
})

test_that("at a stated fpr the rule has the most true positives", {
  set.seed(5)
  n <- 60
  s <- round(runif(n), 1)
  y <- rbinom(n, 1, s)
  g <- rep("a", n)
  # every deterministic cut and its counts, from the definitions
  cs <- c(sort(unique(s)), -Inf)
  fp <- vapply(cs, function(t) sum(s > t & y == 0), 0)
  tp <- vapply(cs, function(t) sum(s > t & y == 1), 0)
  for (k in unique(fp)) {
    r <- eqthr(s, y, g, crit = "fpr", target = k / sum(y == 0))
    expect_equal(r$tab$fpr * sum(y == 0), k, tolerance = 1e-12)
    expect_equal(r$tab$tpr * sum(y == 1), max(tp[fp == k]),
                 tolerance = 1e-12)
  }
  for (k in unique(tp)) {
    r <- eqthr(s, y, g, crit = "tpr", target = k / sum(y == 1))
    expect_equal(r$tab$fpr * sum(y == 0), min(fp[tp == k]),
                 tolerance = 1e-12)
  }
})

test_that("the default target is the pooled rate of the common cut", {
  set.seed(9)
  g <- sample(c("x", "y", "z"), 300, TRUE)
  y <- rbinom(300, 1, 0.3)
  s <- plogis(rnorm(300) + y + (g == "x"))
  r <- eqthr(s, y, g, crit = "fpr", cut = 0.6)
  f0 <- sum(s > 0.6 & y == 0) / sum(y == 0)
  expect_equal(r$rule$target, rep(f0, 3))
  expect_equal(r$tab$fpr, rep(f0, 3), tolerance = 1e-12)
  expect_equal(r$tab0$fpr, as.vector(tapply(s > 0.6 & y == 0, g, sum) /
                                       tapply(y == 0, g, sum)))
  # row order and factor levels
  o <- sample(300)
  expect_equal(eqthr(s[o], y[o], g[o], crit = "fpr", cut = 0.6)$p, r$p[o])
  expect_identical(
    eqthr(s, y, factor(g, c("z", "y", "x")), cut = 0.6)$rule$group,
    c("z", "y", "x")
  )
  expect_equal(eqthr(s, y == 1, g, cut = 0.6)$p, r$p)
})

test_that("eqthr refuses in words", {
  s <- c(0.1, 0.5, 0.9, 0.3)
  y <- c(0, 1, 1, 0)
  g <- c("a", "a", "b", "b")
  expect_error(eqthr(s, NULL, g), "`y` must be given for crit = \"fpr\"")
  expect_error(eqthr(s, c(0, 1, 1, 1), g), "group b has no case with y = 0")
  expect_error(eqthr(s, y, g, "tpr"), NA)
  expect_error(eqthr(s, c(0, 0, 1, 0), g, "tpr"),
               "group a has no case with y = 1")
  expect_error(eqthr(s, y, NULL), "`grp` must be a vector of labels")
  expect_error(eqthr(s, y, g, target = 1.5), "`target` must be between")
  expect_error(eqthr(s, y, g, target = c(0.1, 0.2, 0.3)),
               "one rate or one per group \\(2\\), not 3")
  expect_error(eqthr(s, y, g, target = c(a = 0.1, c = 0.2)),
               "no rate for group b")
  expect_error(eqthr(c(s[-1], NA), y, g), "`score` must be finite")
  expect_error(eqthr(s, y, c("a", NA, "b", "b")), "no missing values")
  expect_error(eqthr(s, y, g, crit = "ppv"), "crit")
})
