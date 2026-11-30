# eqthr(): the detention quotas of the specification (KX3), rules worked
# by hand, the randomised rule at tied scores computed from its
# definition, the Neyman-Pearson property against every deterministic
# cut, edge cases and refusals.

test_that("quotas of 1 and 2 detain 0.9, then 0.8 and 0.6", {
  g <- rep(c("a", "b"), each = 4)
  s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
  r <- eqthr(s, NULL, g, crit = "use", target = c(a = 0.25, b = 0.5))
  expect_s3_class(r, "eqthr")
  expect_equal(r$p, c(1, 0, 0, 0, 1, 1, 0, 0), tolerance = testthat_tolerance())
  expect_equal(r$rule$cut, c(0.7, 0.4))
  expect_equal(r$rule$q, c(0, 0), tolerance = testthat_tolerance())
  expect_equal(r$tab$use, c(0.25, 0.5))
  # the unconstrained rule at three detentions takes 0.9, 0.8, 0.7
  expect_equal(which(rank(-s) <= 3), c(1L, 2L, 5L),
      tolerance = testthat_tolerance())
  # targets in the order of the groups, and named in another order
  r2 <- eqthr(s, NULL, g, crit = "use", target = c(b = 0.5, a = 0.25))
  expect_equal(r2$p, r$p, tolerance = testthat_tolerance())
  expect_equal(eqthr(s, NULL, g, crit = "use", target = c(0.25, 0.5))$p,
               r$p, tolerance = testthat_tolerance())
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
  expect_equal(r$p, c(1, 1, 1, 0, 1, 1, 1, 0), tolerance = testthat_tolerance())
  expect_equal(r$rule$cut, c(0.1, 0.2))
  expect_equal(r$tab$fpr, c(0.5, 0.5))
  expect_equal(r$tab$tpr, c(1, 1), tolerance = testthat_tolerance())
  # tpr 0.5: one positive of two, the fewest false positives
  r <- eqthr(s, y, g, crit = "tpr", target = 0.5)
  expect_equal(r$p, c(1, 0, 0, 0, 1, 0, 0, 0), tolerance = testthat_tolerance())
  expect_equal(r$rule$cut, c(0.7, 0.6))
  expect_equal(r$tab$fpr, c(0, 0), tolerance = testthat_tolerance())
})

test_that("tied scores give a randomised rule with exact rates", {
  s <- c(1, 1, 1, 2, 2, 2)
  y <- c(0, 0, 1, 0, 1, 1)
  r <- eqthr(s, y, rep("a", 6), crit = "fpr", target = 0.5)
  # three negatives, 1.5 to flag: the one at 2, half of the two at 1
  expect_equal(r$rule$cut, 1, tolerance = testthat_tolerance())
  expect_equal(r$rule$q, 0.25, tolerance = 1e-15)
  p <- as.numeric(s > 1) + 0.25 * (s == 1)
  expect_equal(r$p, p, tolerance = testthat_tolerance())
  expect_equal(r$tab$fpr, sum(p * (1 - y)) / 3, tolerance = 1e-15)
  expect_equal(r$tab$tpr, sum(p * y) / 3, tolerance = 1e-15)
  expect_equal(r$tab$ppv, sum(p * y) / sum(p), tolerance = 1e-15)
  expect_equal(r$tab$fnn, sum((1 - p) * y) / 6, tolerance = 1e-15)
  # everybody and nobody
  expect_equal(eqthr(s, y, rep("a", 6), "fpr", 1)$rule$cut, -Inf,
      tolerance = testthat_tolerance())
  expect_equal(eqthr(s, y, rep("a", 6), "fpr", 1)$p, rep(1, 6),
      tolerance = testthat_tolerance())
  expect_equal(eqthr(s, y, rep("a", 6), "tpr", 0)$p, rep(0, 6),
      tolerance = testthat_tolerance())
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
  expect_equal(r$rule$target, rep(f0, 3), tolerance = testthat_tolerance())
  expect_equal(r$tab$fpr, rep(f0, 3), tolerance = 1e-12)
  expect_equal(r$tab0$fpr, as.vector(tapply(s > 0.6 & y == 0, g, sum) /
                                       tapply(y == 0, g, sum)),
                                           tolerance = testthat_tolerance())
  # row order and factor levels
  o <- sample(300)
  expect_equal(eqthr(s[o], y[o], g[o], crit = "fpr", cut = 0.6)$p, r$p[o],
      tolerance = testthat_tolerance())
  expect_identical(
    eqthr(s, y, factor(g, c("z", "y", "x")), cut = 0.6)$rule$group,
    c("z", "y", "x")
  )
  expect_equal(eqthr(s, y == 1, g, cut = 0.6)$p, r$p,
      tolerance = testthat_tolerance())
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

# the example of the specification (Barocas, Hardt and Narayanan's
# setting): ROC hull vertices of group a (0, 0), (0.1, 0.5), (0.3, 0.8),
# (1, 1) and of group b (0, 0), (0.2, 0.4), (0.5, 0.8), (1, 1); 100 cases
# each, base rates 0.3 and 0.5
hx <- local({
  s <- c(rep(3:1, c(15, 9, 6)), rep(3:1, c(7, 14, 49)),
         rep(3:1, c(20, 20, 10)), rep(3:1, c(10, 15, 25)))
  y <- c(rep(1, 30), rep(0, 70), rep(1, 50), rep(0, 50))
  list(s = s, y = y, g = rep(c("a", "b"), each = 100))
})

test_that("equalised odds: (0.2, 0.4), cost 72 against 57", {
  r <- eqthr(hx$s, hx$y, hx$g, crit = "odds")
  expect_null(r$rule)
  expect_equal(r$tab$fpr, c(0.2, 0.2), tolerance = 1e-14)
  expect_equal(r$tab$tpr, c(0.4, 0.4), tolerance = 1e-14)
  expect_equal(r$cost$con * 200, 72, tolerance = 1e-12)
  expect_equal(r$cost$unc * 200, 57, tolerance = 1e-12)
  expect_equal(r$cost$price * 200, 15, tolerance = 1e-12)
  # the mixing weights sum to one and give the rates
  for (l in c("a", "b")) {
    m <- r$mix[r$mix$group == l, ]
    expect_equal(sum(m$w), 1, tolerance = 1e-14)
    expect_equal(sum(m$w * m$fpr), 0.2, tolerance = 1e-14)
    expect_equal(sum(m$w * m$tpr), 0.4, tolerance = 1e-14)
  }
  # each case's probability is the weighted share of the rules flagging it
  m <- r$mix
  p <- vapply(seq_along(hx$s), function(i) {
    k <- m$group == hx$g[i]
    sum(m$w[k] * (hx$s[i] > m$cut[k]))
  }, 0)
  expect_equal(r$p, p, tolerance = 1e-14)
  # the minimum over a grid of common points under both upper hulls,
  # from the vertices written out
  f <- seq(0, 1, by = 0.001)
  ua <- approx(c(0, 0.1, 0.3, 1), c(0, 0.5, 0.8, 1), f)$y
  ub <- approx(c(0, 0.2, 0.5, 1), c(0, 0.4, 0.8, 1), f)$y
  cst <- 120 * f + 80 * (1 - pmin(ua, ub))
  expect_equal(min(cst), 72, tolerance = 1e-12)
  expect_equal(f[which.min(cst)], 0.2)
  # the ROC points and their hull
  ro <- r$roc[r$roc$group == "a", ]
  expect_equal(ro$fpr, c(0, 0.1, 0.3, 1), tolerance = 1e-15)
  expect_equal(ro$tpr, c(0, 0.5, 0.8, 1), tolerance = 1e-15)
  expect_true(all(ro$up))
  expect_equal(ro$low, c(TRUE, FALSE, FALSE, TRUE),
      tolerance = testthat_tolerance())
  expect_output(print(r), "Least-cost randomised rules")
})

test_that("equal opportunity: the least cost at a common tpr", {
  r <- eqthr(hx$s, hx$y, hx$g, crit = "opp")
  expect_equal(r$tab$tpr, c(0.5, 0.5), tolerance = 1e-14)
  # least fpr at tpr t on each upper hull, cost over a grid of t
  t <- seq(0, 1, by = 0.0005)
  fa <- approx(c(0, 0.5, 0.8, 1), c(0, 0.1, 0.3, 1), t)$y
  fb <- approx(c(0, 0.4, 0.8, 1), c(0, 0.2, 0.5, 1), t)$y
  cst <- 70 * fa + 50 * fb + 80 * (1 - t)
  expect_equal(r$cost$con * 200, min(cst), tolerance = 1e-12)
  expect_equal(r$cost$con * 200, 60.75, tolerance = 1e-12)
  expect_equal(r$tab$fpr, c(0.1, 0.275), tolerance = 1e-14)
  # with a cost ratio the optimum moves
  r2 <- eqthr(hx$s, hx$y, hx$g, crit = "opp", ratio = 4)
  cst2 <- 70 * fa + 50 * fb + 4 * 80 * (1 - t)
  expect_equal(r2$cost$con * 200, min(cst2), tolerance = 1e-12)
})

test_that("on random scores no grid point does better", {
  set.seed(21)
  g <- rep(c("u", "v", "w"), c(30, 40, 30))
  y <- rbinom(100, 1, 0.4)
  s <- round(runif(100) + 0.4 * y + 0.2 * (g == "v"), 1)
  # the upper hull of a group's ROC points by grDevices::chull()
  up <- function(l) {
    i <- g == l
    u <- c(Inf, sort(unique(s[i]), decreasing = TRUE), -Inf)
    pts <- t(vapply(u[-1], function(c) {
      c(sum(s[i] > c & y[i] == 0) / sum(i & y == 0),
        sum(s[i] > c & y[i] == 1) / sum(i & y == 1))
    }, numeric(2)))
    pts <- rbind(c(0, 0), pts)
    h <- pts[grDevices::chull(pts), ]
    h <- h[order(h[, 1], -h[, 2]), ]
    # keep the upper chain: the largest tpr at each fpr, non-decreasing
    h <- h[!duplicated(h[, 1]), ]
    h[cummax(h[, 2]) == h[, 2], , drop = FALSE]
  }
  hs <- lapply(c("u", "v", "w"), up)
  nn <- tapply(y == 0, g, sum)
  np <- tapply(y == 1, g, sum)
  for (ratio in c(1, 3)) {
    r <- eqthr(s, y, g, crit = "odds", ratio = ratio)
    f <- seq(0, 1, by = 1e-4)
    uu <- do.call(pmin, lapply(hs, function(h) {
      approx(h[, 1], h[, 2], f, ties = max)$y
    }))
    cst <- sum(nn) * f + ratio * sum(np) * (1 - uu)
    expect_lte(r$cost$con * 100, min(cst) + 1e-9)
    expect_lt(min(cst) - r$cost$con * 100, 0.01)
    expect_equal(diff(r$tab$fpr), c(0, 0), tolerance = 1e-12)
    expect_equal(diff(r$tab$tpr), c(0, 0), tolerance = 1e-12)
    r <- eqthr(s, y, g, crit = "opp", ratio = ratio)
    t <- seq(0, 1, by = 1e-4)
    fs <- lapply(hs, function(h) {
      approx(h[, 2], h[, 1], t, ties = min, rule = 2)$y
    })
    cst <- nn[1] * fs[[1]] + nn[2] * fs[[2]] + nn[3] * fs[[3]] +
      ratio * sum(np) * (1 - t)
    expect_lte(r$cost$con * 100, min(cst) + 1e-9)
    expect_lt(min(cst) - r$cost$con * 100, 0.01)
    expect_equal(diff(r$tab$tpr), c(0, 0), tolerance = 1e-12)
  }
  expect_error(eqthr(s, y, g, crit = "odds", ratio = -1),
               "`ratio` must be positive")
  expect_error(eqthr(s, ifelse(g == "u", 1, y), g, crit = "odds"),
               "group u has no case with y = 0: its fpr is undefined")
})
