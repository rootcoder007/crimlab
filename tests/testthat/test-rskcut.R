# cstcut(): against a brute-force search over every cut written here, hand
# examples, the formulas of the help page, a bootstrap written here, edge
# cases and refusals.

# every rule "score > cut" by direct counting: cut -Inf and each score
brute <- function(s, y, r = 1) {
  cuts <- c(-Inf, sort(unique(s)))
  t(vapply(cuts, function(k) {
    f <- s > k
    c(cut = k, tp = sum(f & y == 1), fp = sum(f & y == 0),
      tn = sum(!f & y == 0), fn = sum(!f & y == 1))
  }, numeric(5)))
}
# the choice from the brute-force table; ties to the highest cut
choose <- function(b, mthd, r, cap = 1) {
  n <- sum(b[1, 2:5])
  ok <- (b[, "tp"] + b[, "fp"]) / n <= cap
  crit <- switch(mthd,
    ratio = abs(log(b[, "fp"] / b[, "fn"]) - log(r)),
    cost = b[, "fp"] + r * b[, "fn"],
    cap = seq_len(nrow(b))
  )
  crit[!ok | !is.finite(crit)] <- Inf
  b[max(which(crit == min(crit))), "cut"]
}
set.seed(21)
yy <- rbinom(400, 1, 0.25)
ss <- round(plogis(rnorm(400, 1.2 * yy - 1.4)), 3)
gg <- sample(c("m", "f"), 400, TRUE)

test_that("the cut is the brute-force choice, for each rule", {
  b <- brute(ss, yy)
  for (r in c(0.5, 1, 3, 10)) {
    expect_identical(cstcut(ss, yy, ratio = r)$cut,
                     unname(choose(b, "ratio", r)))
    expect_identical(cstcut(ss, yy, ratio = r, mthd = "cost")$cut,
                     unname(choose(b, "cost", r)))
    for (cp in c(0.05, 0.3)) {
      expect_identical(cstcut(ss, yy, ratio = r, cap = cp)$cut,
                       unname(choose(b, "ratio", r, cp)))
      expect_identical(cstcut(ss, yy, ratio = r, cap = cp, mthd = "cost")$cut,
                       unname(choose(b, "cost", r, cp)))
    }
  }
  for (cp in c(0, 0.1, 0.5, 1)) {
    expect_identical(cstcut(ss, yy, cap = cp)$cut,
                     unname(choose(b, "cap", 1, cp)))
  }
  # the path is the brute-force table
  p <- cstcut(ss, yy, ratio = 3)$path
  expect_equal(as.matrix(p[, c("cut", "tp", "fp", "tn", "fn")]), b,
               ignore_attr = TRUE)
  expect_equal(p$loss, (b[, "fp"] + 3 * b[, "fn"]) / 400, tolerance = 1e-14)
  expect_equal(p$fpfn, unname(b[, "fp"] / b[, "fn"]),
      tolerance = testthat_tolerance())
})

test_that("a hand example", {
  s <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
  y <- c(0, 0, 0, 1, 0, 0, 1, 0, 1, 1)
  # cut 0.3: flagged 0.4..0.95 = 7, TP 4, FP 3, FN 0
  # cut 0.4: TP 3, FP 3, FN 1 (ratio 3); cut 0.6: TP 3, FP 1, FN 1 (1)
  # cut 0.7: TP 2, FP 1, FN 2 (0.5); cut 0.8: TP 2, FP 0
  r <- cstcut(s, y, ratio = 3)
  expect_identical(r$cut, 0.4)
  expect_equal(unlist(r$tab[1, c("n", "tp", "fp", "tn", "fn")]),
               c(n = 10, tp = 3, fp = 3, tn = 3, fn = 1),
                   tolerance = testthat_tolerance())
  expect_equal(r$tab$fpfn, 3, tolerance = testthat_tolerance())
  expect_equal(r$tab$fpt, 1, tolerance = testthat_tolerance())
  expect_equal(r$tab$ppv, 1 / (1 + r$tab$fpt), tolerance = testthat_tolerance())
  expect_equal(r$tab$use, 0.6)
  expect_equal(r$tab$tpr, 0.75)
  expect_equal(r$tab$fpr, 0.5)
  expect_equal(r$tab$npv, 0.75)
  expect_equal(r$tab$loss, (3 + 3 * 1) / 10, tolerance = testthat_tolerance())
  expect_equal(r$bayes, 0.25)
  expect_false(r$capped)
  # ratio 1 is met at cuts 0.5 (2:... ) and 0.6: the highest such cut
  expect_identical(cstcut(s, y, ratio = 1)$cut, 0.6)
  # a cap of 30 per cent: at most 3 flagged, cut 0.7; the ratio rule
  # wanted 0.4
  r <- cstcut(s, y, ratio = 3, cap = 0.3)
  expect_identical(r$cut, 0.7)
  expect_true(r$capped)
  expect_identical(r$path$ok, r$path$use <= 0.3)
  # the cap alone: the lowest cut with at most 3 flagged
  expect_identical(cstcut(s, y, cap = 0.3)$cut, 0.7)
  expect_identical(cstcut(s, y, cap = 0.3)$mthd, "cap")
  expect_identical(cstcut(s, y, cap = 1)$cut, -Inf)
  expect_identical(cstcut(s, y, cap = 0)$cut, 0.95)
  # least cost with a false negative worth 3: cut 0.3 costs 3, cut 0.6
  # costs 1 + 3 = 4, cut 0.4 costs 6
  expect_identical(cstcut(s, y, ratio = 3, mthd = "cost")$cut, 0.3)
  # the Bayes cut is one over one plus the cost ratio of 3
  r <- cstcut(s, y, ratio = 3, mthd = "bayes")
  expect_identical(r$cut, 0.25)
  expect_equal(r$tab$use, 0.8)
  r <- cstcut(s, y, ratio = 3, mthd = "bayes", cap = 0.5)
  expect_identical(r$cut, 0.5)
  expect_true(r$capped)
  expect_false(cstcut(s, y, ratio = 3, mthd = "bayes", cap = 0.8)$capped)
})

test_that("the Bayes cut minimises the expected cost of a calibrated score", {
  # the derivation of the help page: flag when (1 - p) Rfp < p Rfn
  for (r in c(0.5, 2, 15)) {
    p <- seq(0.001, 0.999, by = 0.001)
    flag <- (1 - p) * 1 < p * r
    expect_lt(abs(min(p[flag]) - 1 / (1 + r)), 0.0011)
  }
  # on a large calibrated sample the least-cost cut is near 1 / (1 + r)
  set.seed(4)
  p <- runif(20000)
  y <- rbinom(20000, 1, p)
  expect_lt(abs(cstcut(p, y, ratio = 4, mthd = "cost")$cut - 0.2), 0.06)
})

test_that("the table by group is at the one cut, as fair() gives it", {
  r <- cstcut(ss, yy, ratio = 4, grp = gg)
  expect_identical(r$tab$group, c("all", "f", "m"))
  f <- fair(ss, yy, gg, cut = r$cut)
  expect_equal(r$tab$tpr[-1], f$met$tpr, tolerance = 1e-12)
  expect_equal(r$tab$fpr[-1], f$met$fpr, tolerance = 1e-12)
  expect_equal(r$tab$ppv[-1], f$met$ppv, tolerance = 1e-12)
  expect_equal(r$tab$npv[-1], f$met$npv, tolerance = 1e-12)
  expect_equal(r$tab$use[-1], f$met$ppos, tolerance = 1e-12)
  expect_equal(r$tab$fpfn[-1], f$cnt$fp / f$cnt$fn, tolerance = 1e-12)
  expect_equal(r$tab$fp[1], sum(r$tab$fp[-1]), tolerance = testthat_tolerance())
  # the order of the cases does not matter
  o <- sample(400)
  r2 <- cstcut(ss[o], yy[o], ratio = 4, grp = gg[o])
  expect_equal(r2$tab, r$tab, tolerance = testthat_tolerance())
  expect_identical(r2$cut, r$cut)
})

test_that("the bootstrap repeats the choice in each resample", {
  set.seed(8)
  old <- .Random.seed
  r <- cstcut(ss, yy, ratio = 4, grp = gg, nboot = 60, seed = 5)
  expect_identical(.Random.seed, old)
  expect_equal(cstcut(ss, yy, ratio = 4, grp = gg, nboot = 60, seed = 5)$lo,
               r$lo, tolerance = testthat_tolerance())
  # by hand: the same resamples, the brute-force choice on each
  set.seed(5L)
  bt <- vapply(1:60, function(b) {
    i <- sample.int(400, 400, TRUE)
    k <- choose(brute(ss[i], yy[i]), "ratio", 4)
    f <- ss[i] > k
    fm <- f & gg[i] == "m"
    c(k, mean(f), sum(f & yy[i] == 1) / sum(yy[i] == 1),
      sum(f & yy[i] == 0) / (sum(f & yy[i] == 0) + sum(!f & yy[i] == 1)),
      sum(fm & yy[i] == 1) / sum(fm))
  }, numeric(5))
  q <- function(v) quantile(v, c(0.025, 0.975), names = FALSE)
  expect_equal(c(r$cutlo, r$cuthi),
               quantile(bt[1, ], c(0.025, 0.975), names = FALSE, type = 1),
                   tolerance = testthat_tolerance())
  expect_equal(c(r$lo$use[1], r$hi$use[1]), q(bt[2, ]), tolerance = 1e-12)
  expect_equal(c(r$lo$tpr[1], r$hi$tpr[1]), q(bt[3, ]), tolerance = 1e-12)
  w <- q(bt[4, ])
  expect_equal(c(r$lo$fpfn[1], r$hi$fpfn[1]), w / (1 - w), tolerance = 1e-12)
  expect_equal(c(r$lo$ppv[3], r$hi$ppv[3]), q(bt[5, ]), tolerance = 1e-12)
  expect_lte(r$cutlo, r$cut)
  expect_lte(r$cut, r$cuthi)
  expect_null(cstcut(ss, yy, ratio = 4)$lo)
  expect_true(is.nan(cstcut(ss, yy, ratio = 4)$cutlo))
  expect_output(print(r), "bootstrap limits")
})

test_that("edge cases", {
  # ties: tied scores stay together
  s <- c(1, 1, 1, 2, 2, 2)
  y <- c(0, 0, 1, 0, 1, 1)
  r <- cstcut(s, y, ratio = 1)
  expect_identical(r$cut, 1)
  expect_equal(nrow(r$path), 3L, tolerance = testthat_tolerance())
  expect_equal(r$tab$fpfn, 1, tolerance = testthat_tolerance())
  # constant score: flag all or none; neither has both errors
  expect_error(cstcut(rep(1, 4), c(0, 1, 0, 1), ratio = 2),
               "no cut leaves both false positives and false negatives")
  expect_identical(cstcut(rep(1, 4), c(0, 1, 0, 1), cap = 0.5)$cut, 1)
  expect_identical(
    cstcut(rep(1, 4), c(0, 1, 0, 1), ratio = 2, mthd = "cost")$cut, -Inf
  )
  # perfect separation: no cut has both kinds of error
  expect_error(cstcut(1:6, c(0, 0, 0, 1, 1, 1), ratio = 1), "no cut leaves")
  expect_identical(cstcut(1:6, c(0, 0, 0, 1, 1, 1), ratio = 1,
                          mthd = "cost")$cut, 3)
  # two cases; a group of one; logical outcomes; factor groups
  expect_identical(cstcut(c(0.2, 0.8), c(TRUE, FALSE), cap = 0.5)$cut, 0.2)
  r <- cstcut(c(1, 2, 3, 4), c(0, 1, 0, 1), cap = 0.5,
              grp = factor(c("b", "b", "b", "a"), c("b", "a")))
  expect_identical(r$tab$group, c("all", "b", "a"))
  expect_equal(r$tab$n, c(4, 3, 1), tolerance = testthat_tolerance())
  expect_true(is.nan(r$tab$fpr[3]))
})

test_that("refusals name the argument", {
  s <- c(0.1, 0.4, 0.6, 0.9)
  y <- c(0, 1, 0, 1)
  expect_error(cstcut(s, y), "cstcut: give `ratio`, `cap` or both")
  expect_error(cstcut(c(s[-1], NA), y, cap = 0.5), "`score` must be finite")
  expect_error(cstcut(s, c(0, 1, 2, 1), cap = 0.5), "`y` must be 0 or 1")
  expect_error(cstcut(s, c(0, 1, NA, 1), cap = 0.5), "`y` must be 0 or 1")
  expect_error(cstcut(s, c(1, 1, 1, 1), cap = 0.5), "both outcomes")
  expect_error(cstcut(s, y[-1], cap = 0.5), "`y` must be 0 or 1")
  expect_error(cstcut(s, y, ratio = 0), "`ratio` must be positive")
  expect_error(cstcut(s, y, cap = 1.5), "`cap` must be between 0 and 1")
  expect_error(cstcut(s, y, ratio = 2, mthd = "x"), "`mthd` must be one of")
  expect_error(cstcut(s * 10, y, ratio = 2, mthd = "bayes"),
               "probabilities in \\[0, 1\\]")
  expect_error(cstcut(numeric(0), numeric(0), cap = 0.5), "at least one value")
  expect_error(cstcut(s, y, cap = 0.5, grp = c("a", "b")), "`grp` must have")
  expect_error(cstcut(matrix(s, 2), y, cap = 0.5), "`score` must be a vector")
})
