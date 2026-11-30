# The definitions of the cnftab(), cstcut() and eqbase() help pages.

test_that("cnftab() rates and Wilson limits are those of its help", {
  y <- c(1, 1, 2, 2, 2, 3, 3, 1, 2, 3, 3, 3)
  p <- c(1, 2, 2, 2, 3, 3, 1, 1, 2, 3, 2, 3)
  r <- cnftab(y, p)
  tb <- table(factor(y, 1:3), factor(p, 1:3))
  cl <- r$cls
  expect_equal(cl$cacc, unname(diag(tb) / rowSums(tb)),
      tolerance = testthat_tolerance())
  expect_equal(cl$facc, unname(diag(tb) / colSums(tb)),
      tolerance = testthat_tolerance())
  expect_equal(cl$base, unname(rowSums(tb) / 12),
      tolerance = testthat_tolerance())
  z <- qnorm(0.975)
  x <- diag(tb)[1]
  m <- sum(tb[1, ])
  lo <- (x + z^2 / 2) / (m + z^2) - z / (m + z^2) *
    sqrt(x * (m - x) / m + z^2 / 4)
  expect_equal(cl$cacclo[1], unname(lo), tolerance = 1e-12)
})

test_that("cstcut() cost rule is the argmin of FP + r FN", {
  set.seed(2)
  s <- round(runif(60), 2)
  y <- rbinom(60, 1, s)
  r <- cstcut(s, y, ratio = 3, mthd = "cost")
  cand <- c(-Inf, sort(unique(s)))
  cost <- vapply(cand, function(c) {
    sum(s > c & y == 0) + 3 * sum(s <= c & y == 1)
  }, FUN.VALUE = 0)
  best <- max(cand[cost == min(cost)])
  expect_equal(r$cut, best, tolerance = testthat_tolerance())
  expect_equal(r$bayes, 1 / 4, tolerance = testthat_tolerance())
  t <- r$tab[r$tab$group == "all", ]
  expect_equal(t$loss, min(cost) / 60, tolerance = testthat_tolerance())
})

test_that("eqbase() weights give each group the target and keep totals", {
  y <- c(1, 0, 0, 1, 1, 1, 0, 0, 0, 0)
  g <- rep(c("a", "b"), each = 5)
  r <- eqbase(y, g)
  ps <- mean(y)
  pg <- tapply(y, g, mean)[g]
  w <- ifelse(y == 1, ps / pg, (1 - ps) / (1 - pg))
  expect_equal(r$w, unname(w), tolerance = 1e-14)
  expect_equal(r$fac$basew, rep(ps, 2), tolerance = 1e-14)
  ess <- tapply(w, g, function(v) sum(v)^2 / sum(v^2))
  expect_equal(r$fac$ess, unname(c(ess)), tolerance = 1e-12)
})
