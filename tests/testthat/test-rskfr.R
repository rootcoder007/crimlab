# fairfr(): a frontier worked by hand, the rules it reports recomputed
# from the definition of the randomised rule, a search over a fine grid
# of rules that it must not lose to, edge cases and refusals.

# expected cost per case of rules (cut, q) by group, from the definition
frcost <- function(s, y, g, cut, q, ratio, crit) {
  lev <- sort(unique(g))
  p <- numeric(length(s))
  for (k in seq_along(lev)) {
    i <- g == lev[k]
    p[i] <- (s[i] > cut[k]) + q[k] * (s[i] == cut[k])
  }
  rt <- vapply(lev, function(l) {
    i <- g == l
    switch(crit, fpr = sum(p[i] * (1 - y[i])) / sum(1 - y[i]),
           tpr = sum(p[i] * y[i]) / sum(y[i]), use = mean(p[i]))
  }, 0)
  c(loss = (sum(p * (1 - y)) + ratio * sum((1 - p) * y)) / length(s),
    gap = max(rt) - min(rt))
}

test_that("a frontier worked by hand", {
  s <- rep(4:1, 2)
  y <- c(1, 1, 0, 0, 1, 0, 0, 0)
  g <- rep(c("a", "b"), each = 4)
  r <- fairfr(s, y, g, crit = "use")
  expect_s3_class(r, "fairfr")
  # unconstrained: a flags two, b one, no error, gap 0.25; with gap d the
  # least is (1 - 4 d) errors in 8 cases
  d <- seq(0, 0.25, length.out = 11)
  expect_equal(r$front$delta, d, tolerance = testthat_tolerance())
  expect_equal(r$front$loss, (1 - 4 * d) / 8, tolerance = 1e-14)
  expect_equal(r$front$acc, 1 - (1 - 4 * d) / 8, tolerance = 1e-14)
  expect_equal(r$front$unc, c(rep(FALSE, 10), TRUE),
      tolerance = testthat_tolerance())
  expect_true(all(r$front$gap <= r$front$delta + 1e-14))
  # at gap 0 the first window: both flag one case
  r0 <- r$rule[r$rule$delta == 0, ]
  expect_equal(r0$use, c(0.25, 0.25))
  expect_equal(r0$cut, c(3, 3), tolerance = testthat_tolerance())
  for (k in seq_along(d)) {
    rk <- r$rule[r$rule$delta == d[k], ]
    v <- frcost(s, y, g, rk$cut, rk$q, 1, "use")
    expect_equal(v[["loss"]], r$front$loss[k], tolerance = 1e-14)
  }
  expect_output(print(r), "Least cost")
})

test_that("no rule on a fine grid does better", {
  set.seed(11)
  n <- 24
  g <- rep(c("a", "b"), each = n / 2)
  y <- rbinom(n, 1, ifelse(g == "a", 0.6, 0.3))
  s <- round(plogis(rnorm(n) + y), 1)
  for (crit in c("fpr", "tpr", "use")) {
    r <- fairfr(s, y, g, crit = crit, ratio = 2, grid = c(0, 0.1, 0.3))
    # every cut at a score of the group, q on a grid of 0.05
    rl <- lapply(c("a", "b"), function(l) {
      u <- sort(unique(s[g == l]))
      expand.grid(cut = c(u, -Inf), q = seq(0, 0.95, 0.05))
    })
    best <- c(Inf, Inf, Inf)
    for (i in seq_len(nrow(rl[[1]]))) {
      for (j in seq_len(nrow(rl[[2]]))) {
        v <- frcost(s, y, g, c(rl[[1]]$cut[i], rl[[2]]$cut[j]),
                    c(rl[[1]]$q[i], rl[[2]]$q[j]), 2, crit)
        ok <- v[["gap"]] <= c(0, 0.1, 0.3) + 1e-12
        best[ok] <- pmin(best[ok], v[["loss"]])
      }
    }
    k <- match(c(0, 0.1, 0.3), r$front$delta)
    expect_true(all(r$front$loss[k] <= best + 1e-12))
    # the grid reaches the frontier where the optimum is a vertex; never
    # far from it with q in steps of 0.05
    expect_true(all(best - r$front$loss[k] < 0.05))
    for (kk in k) {
      rk <- r$rule[r$rule$delta == r$front$delta[kk], ]
      v <- frcost(s, y, g, rk$cut, rk$q, 2, crit)
      expect_equal(v[["loss"]], r$front$loss[kk], tolerance = 1e-12)
      expect_lte(v[["gap"]], r$front$delta[kk] + 1e-12)
      expect_equal(v[["gap"]], r$front$gap[kk], tolerance = 1e-12)
    }
  }
})

test_that("one group, three groups, row order and refusals", {
  s <- c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7)
  y <- c(0, 0, 1, 1, 0, 1)
  r <- fairfr(s, y, rep("z", 6))
  expect_equal(r$front$loss, 0, tolerance = testthat_tolerance())
  expect_equal(r$front$gap, 0, tolerance = testthat_tolerance())
  set.seed(4)
  g <- sample(c("x", "y", "z"), 90, TRUE)
  y <- rbinom(90, 1, 0.4)
  s <- round(runif(90) + 0.3 * y, 2)
  r <- fairfr(s, y, g, crit = "tpr", grid = c(0, 0.2))
  expect_equal(nrow(r$rule), 3L * nrow(r$front),
      tolerance = testthat_tolerance())
  expect_true(all(diff(r$front$loss[order(r$front$delta)]) <= 1e-14))
  o <- sample(90)
  expect_equal(fairfr(s[o], y[o], g[o], crit = "tpr",
                      grid = c(0, 0.2))$front, r$front,
                          tolerance = testthat_tolerance())
  expect_error(fairfr(s, NULL, g), "`y` must be given for crit = \"fpr\"")
  expect_error(fairfr(s, y, g, crit = "use"), NA)
  expect_error(fairfr(s, NULL, g, crit = "use"), "`y` must be given")
  expect_error(fairfr(s, y, g, ratio = 0), "`ratio` must be positive")
  expect_error(fairfr(s, y, g, grid = c(0, 2)), "`grid` must be between")
  expect_error(fairfr(s, y), "`grp` must be a vector of labels")
})

test_that("the five policies on calibrated scores (costs 1 and 2)", {
  lv <- c(0.2, 0.4, 0.6, 0.8)
  mk <- function(n) {
    e <- n * lv
    list(s = c(rep(lv, e), rep(lv, n - e)),
         y = rep(c(1, 0), c(sum(e), sum(n - e))))
  }
  a <- mk(c(40, 30, 20, 10))
  b <- mk(c(10, 20, 30, 40))
  s <- c(a$s, b$s)
  y <- c(a$y, b$y)
  g <- rep(c("a", "b"), each = 100)
  r <- fairfr(s, y, g, ratio = 2)
  expect_identical(r$tot$policy, c("maxutil", "single", "parity", "opp",
                               "odds"))
  # the Bayes cut 1/3 flags the scores 0.4 and above: cost 44 + 36
  expect_equal(r$tot$loss[1:2] * 200, c(80, 80), tolerance = 1e-12)
  pa <- r$pol[r$pol$policy == "single", ]
  expect_equal(pa$use, c(0.6, 0.9), tolerance = 1e-14)
  # demographic parity: the best common selection rate over a grid,
  # flagging the highest scores first in each group
  # cases at the boundary score flagged with a common probability
  cst <- function(x, sel) {
    k <- sel * 100
    p <- numeric(100)
    for (v in rev(lv)) {
      i <- x$s == v
      take <- min(sum(i), k)
      p[i] <- take / sum(i)
      k <- k - take
    }
    sum(p * (1 - x$y)) + 2 * sum((1 - p) * x$y)
  }
  sl <- seq(0, 1, by = 0.005)
  dp <- vapply(sl, function(v) cst(a, v) + cst(b, v), 0)
  expect_equal(r$tot$loss[3] * 200, min(dp), tolerance = 1e-9)
  expect_equal(r$tot$loss[3] * 200, 88, tolerance = 1e-12)
  pp <- r$pol[r$pol$policy == "parity", ]
  expect_equal(pp$use, c(0.7, 0.7), tolerance = 1e-14)
  # the hull-based policies agree with eqthr()
  expect_equal(r$tot$loss[4], eqthr(s, y, g, "opp", ratio = 2)$cost$con,
               tolerance = 1e-14)
  expect_equal(r$tot$loss[5], eqthr(s, y, g, "odds", ratio = 2)$cost$con,
               tolerance = 1e-14)
  expect_equal(r$tot$diff, r$tot$loss - r$tot$loss[1], tolerance = 1e-14)
  # a group with one outcome: no policies
  expect_null(fairfr(s, ifelse(g == "a", 1, y), g, crit = "tpr")$pol)
})
