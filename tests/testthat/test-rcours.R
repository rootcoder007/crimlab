# rcours(): the map's worked example, hand solutions of the fractional
# knapsack, a brute-force search over whole steps, lpSolve's linear
# programme where installed, infeasible people and the refusals.

test_that("rcours: the worked example", {
  r <- rcours(c(prior = 4, prog = 0), c(prior = 0.3, prog = -0.8), b = -1,
              act = "prog")
  expect_s3_class(r, "rcours")
  expect_equal(r$tab$score, 0.2, tolerance = 1e-14)
  expect_equal(unname(r$delta[1, ]), c(0, 0.25), tolerance = 1e-14)
  expect_equal(r$tab$cost, 0.25, tolerance = 1e-14)
  expect_equal(r$tab$new, 0, tolerance = 1e-14)
  expect_true(r$tab$flag)
  expect_true(r$tab$feasible)
  s <- rcours(c(prior = 4, prog = 0), c(prior = 0.3, prog = -0.8), b = -1,
              act = "prog", step = c(0, 1))
  expect_equal(unname(s$delta[1, ]), c(0, 1))
  expect_equal(s$tab$cost, 1)
  expect_output(print(r), "rcours: 1 people, 1 flagged, 0 without recourse")
})

test_that("rcours: the fractional knapsack by hand", {
  # gap 3; per unit of reduction: f1 costs 2/1, f2 costs 1/2 (room 2,
  # reduction 4 at most), f3 costs 1/0.5
  x <- c(f1 = 5, f2 = 1, f3 = 0)
  w <- c(f1 = 1, f2 = -2, f3 = 0.5)
  r <- rcours(x, w, b = -3.5, hi = c(Inf, 2, Inf), cost = c(2, 1, 1),
              lo = c(0, -Inf, -10))
  # s = 5 - 2 + 0 - 3.5 = -0.5: not flagged
  expect_false(r$tab$flag)
  r <- rcours(x, w, b = 0, t = 0.5, hi = c(Inf, 2, Inf), cost = c(2, 1, 1),
              lo = c(0, -Inf, -10))
  # s = 3, gap 2.5: f2 first (0.5 per unit), room 1 -> reduction 2, cost 1;
  # then f1 and f3 tie at 2 per unit: f1 first by order, 0.5 units, cost 1
  expect_equal(unname(r$delta[1, ]), c(-0.5, 1, 0), tolerance = 1e-14)
  expect_equal(r$tab$cost, 2, tolerance = 1e-14)
  expect_equal(r$tab$new, 0.5, tolerance = 1e-14)
})

test_that("rcours: whole steps against a brute-force search", {
  set.seed(7)
  for (k in 1:20) {
    w <- round(runif(3, -2, 2), 1)
    x <- round(runif(3, 0, 4))
    st <- c(1, 2, 0.5)
    cc <- round(runif(3, 0.2, 2), 1)
    b <- 1
    s <- b + sum(w * x)
    r <- rcours(x, w, b = b, t = 0, step = st, cost = cc, lo = rep(-3, 3),
                hi = rep(6, 3))
    sq <- function(j) {
      seq(ceiling((-3 - x[j]) / st[j]) * st[j],
          floor((6 - x[j]) / st[j]) * st[j], by = st[j])
    }
    g <- as.matrix(expand.grid(sq(1), sq(2), sq(3)))
    ok <- s + g %*% w <= 1e-12
    if (s <= 0) {
      expect_equal(r$tab$cost, 0)
    } else if (any(ok)) {
      expect_equal(r$tab$cost, min(abs(g[ok, , drop = FALSE]) %*% cc),
                   tolerance = 1e-12)
    } else {
      expect_false(r$tab$feasible)
    }
  }
})

test_that("rcours: lpSolve's linear programme", {
  skip_if_not_installed("lpSolve")
  w <- c(0.7, -1.2, 0.4, 2)
  x <- c(3, 1, 5, 0.5)
  cc <- c(1, 3, 0.5, 4)
  lo <- c(0, -Inf, 2, 0)
  hi <- c(Inf, 3, Inf, Inf)
  r <- rcours(x, w, b = 0, t = 0, lo = lo, hi = hi, cost = cc)
  # variables: decreases of f1, f3, f4 and increase of f2, bounded
  room <- c(x[1] - lo[1], hi[2] - x[2], x[3] - lo[3], x[4] - lo[4])
  rate <- abs(w)
  s <- sum(w * x)
  lp <- lpSolve::lp("min", cc, rbind(rate, diag(4)), c(">=", rep("<=", 4)),
                    c(s, room))
  expect_equal(r$tab$cost, lp$objval, tolerance = 1e-10)
})

test_that("rcours: infeasible people, groups, refusals", {
  x <- rbind(c(4, 0), c(1, 0), c(9, 0))
  r <- rcours(x, c(0.3, -0.8), b = -1, act = 2, hi = c(Inf, 2),
              grp = c("a", "a", "b"))
  expect_identical(r$tab$flag, c(TRUE, FALSE, TRUE))
  expect_identical(r$tab$feasible, c(TRUE, TRUE, FALSE))
  expect_equal(r$tab$cost, c(0.25, 0, Inf))
  expect_identical(r$sum$group, c("all", "a", "b"))
  expect_identical(r$sum$ninf, c(1L, 0L, 1L))
  expect_equal(r$sum$shinf, c(0.5, 0, 1))
  expect_equal(r$sum$cost, c(0.25, 0.25, NaN))
  expect_error(rcours(x, c(1, 2, 3)), "one value per feature")
  expect_error(rcours(x, c(0.3, -0.8), act = "z"), "names no feature")
  expect_error(rcours(x, c(0.3, -0.8), lo = c(1, 1), hi = c(0, 2)),
               "must not exceed")
  expect_error(rcours(x, c(0.3, -0.8), cost = c(-1, 1)), "0 or more")
  expect_error(rcours(rbind(c(NA, 1)), c(1, 1)), "missing")
  expect_error(rcours(c(a = 1, b = 2), c(a = 1, c = 2)), "no feature `b`")
  expect_error(rcours(c(50, 50), c(1, 1), step = c(1, 1), lo = c(0, 0),
                      maxcomb = 100), "maxcomb")
})
