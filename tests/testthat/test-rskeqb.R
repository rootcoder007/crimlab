# eqbase(): against the worked example of the specification, the formulas
# of the help page written out here, the reweighing of Kamiran and Calders
# (2012) computed from sample shares, edge cases and refusals.

test_that("a group at 0.4 moved to 0.2 gets 0.5 and 4/3", {
  y <- c(rep(c(1, 0), c(40, 60)), rep(c(1, 0), c(20, 80)))
  g <- rep(c("a", "b"), each = 100)
  r <- eqbase(y, g, target = 0.2)
  expect_s3_class(r, "eqbase")
  expect_equal(r$fac$base, c(0.4, 0.2))
  expect_equal(r$fac$fpos, c(0.5, 1), tolerance = 1e-14)
  expect_equal(r$fac$fneg, c(4 / 3, 1), tolerance = 1e-14)
  expect_equal(round(r$fac$fneg[1], 4), 1.3333)
  expect_equal(r$fac$basew, c(0.2, 0.2), tolerance = 1e-14)
  expect_equal(r$target, 0.2)
  # the weighted base rate, computed here
  wb <- tapply(r$w * y, g, sum) / tapply(r$w, g, sum)
  expect_equal(as.vector(wb), c(0.2, 0.2), tolerance = 1e-14)
  # each group's total weight is unchanged
  expect_equal(as.vector(tapply(r$w, g, sum)), c(100, 100), tolerance = 1e-12)
  # Kish: (sum w)^2 / sum w^2 = 100^2 / (40 * 0.25 + 60 * 16 / 9)
  expect_equal(r$fac$ess, c(1e4 / (10 + 960 / 9), 100), tolerance = 1e-12)
  expect_equal(r$fac$essr, r$fac$ess / 100, tolerance = 1e-12)
  # the same through the group's label
  expect_equal(eqbase(y, g, ref = "b")$w, r$w, tolerance = 1e-14)
  expect_output(print(r), "Weights to base rate 0.2")
})

test_that("the pooled target is the reweighing of Kamiran and Calders", {
  set.seed(31)
  g <- sample(c("x", "y", "z"), 500, TRUE, c(0.5, 0.3, 0.2))
  y <- rbinom(500, 1, c(x = 0.5, y = 0.3, z = 0.15)[g])
  r <- eqbase(y, g)
  # P(G = g) P(Y = y) / P(G = g, Y = y) in sample shares
  pg <- table(g) / 500
  py <- table(y) / 500
  pj <- table(g, y) / 500
  kc <- pg[g] * py[as.character(y)] / pj[cbind(g, as.character(y))]
  expect_equal(r$w, as.vector(kc), tolerance = 1e-12)
  expect_equal(r$target, mean(y), tolerance = 1e-14)
  # under the weights the outcome is independent of the group
  wt <- tapply(r$w, list(g, y), sum)
  expect_equal(wt / sum(wt), outer(rowSums(wt), colSums(wt)) / sum(wt)^2,
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(sum(r$w), 500, tolerance = 1e-10)
  # the order of the cases; factor groups in their order
  o <- sample(500)
  expect_equal(eqbase(y[o], g[o])$w, r$w[o], tolerance = 1e-12)
  expect_identical(
    eqbase(y, factor(g, c("z", "y", "x")))$fac$group, c("z", "y", "x")
  )
  expect_equal(eqbase(y, as.integer(factor(g)))$w, r$w, tolerance = 1e-12)
})

test_that("prior weights enter the base rates and the result", {
  y <- c(1, 0, 0, 1, 1, 0)
  g <- c("a", "a", "a", "b", "b", "b")
  w <- c(2, 1, 1, 1, 1, 2)
  # a: 2 / 4 = 0.5, b: 2 / 4 = 0.5 already equal: factors 1
  expect_equal(eqbase(y, g, w = w)$w, w, tolerance = testthat_tolerance())
  w <- c(1, 1, 2, 3, 1, 1)
  # a: 1 / 4, b: 4 / 5; pooled 5 / 9
  r <- eqbase(y, g, w = w)
  expect_equal(r$fac$base, c(0.25, 0.8))
  expect_equal(r$target, 5 / 9, tolerance = testthat_tolerance())
  expect_equal(r$w, w * c((5 / 9) / 0.25, rep((4 / 9) / 0.75, 2),
                          rep((5 / 9) / 0.8, 2), (4 / 9) / 0.2),
               tolerance = 1e-14)
  expect_equal(r$fac$basew, c(5 / 9, 5 / 9), tolerance = 1e-14)
  # integer prior weights are the duplication of rows
  i <- rep(1:6, w)
  d <- eqbase(y[i], g[i])
  expect_equal(d$fac$fpos, r$fac$fpos, tolerance = 1e-14)
  expect_equal(d$fac$fneg, r$fac$fneg, tolerance = 1e-14)
})

test_that("the before and after tables are those of fair()", {
  set.seed(5)
  g <- rep(c("a", "b"), each = 150)
  y <- rbinom(300, 1, ifelse(g == "a", 0.45, 0.2))
  s <- plogis(rnorm(300, y - 0.5))
  p1 <- as.integer(s > 0.5)
  p2 <- as.integer(s > ifelse(g == "a", 0.6, 0.45))
  r <- eqbase(y, g, pred = p1, pred2 = p2)
  f <- fair(p1, y, g, cut = 0.5)
  expect_equal(r$tab$tpr, f$met$tpr, tolerance = 1e-12)
  expect_equal(r$tab$fpr, f$met$fpr, tolerance = 1e-12)
  expect_equal(r$tab$fnr, f$met$fnr, tolerance = 1e-12)
  expect_equal(r$tab$ppv, f$met$ppv, tolerance = 1e-12)
  expect_equal(r$tab$npv, f$met$npv, tolerance = 1e-12)
  expect_equal(r$tab$use, f$met$ppos, tolerance = 1e-12)
  expect_equal(r$tab$fpfn, f$cnt$fp / f$cnt$fn, tolerance = 1e-12)
  expect_equal(r$tab$base, as.vector(tapply(y, g, mean)), tolerance = 1e-14)
  f2 <- fair(p2, y, g, cut = 0.5)
  expect_equal(r$tab2$fpr, f2$met$fpr, tolerance = 1e-12)
  expect_null(eqbase(y, g)$tab)
  expect_null(eqbase(y, g, pred = p1)$tab2)
  expect_output(print(r), "After \\(pred2\\)")
})

test_that("edge cases", {
  # one group: the pooled rate is its own, factors 1
  r <- eqbase(c(0, 1, 1, 0), rep("a", 4))
  expect_equal(r$w, rep(1, 4), tolerance = testthat_tolerance())
  # two cases in a group, one of each outcome
  r <- eqbase(c(0, 1, 0, 0, 0, 1), c("a", "a", "b", "b", "b", "b"))
  expect_equal(r$fac$base, c(0.5, 0.25))
  expect_equal(r$fac$basew, rep(1 / 3, 2), tolerance = 1e-14)
  # a group that cannot be moved is named
  expect_error(eqbase(c(0, 1, 0, 0), c("a", "a", "b", "b")),
               "eqbase: group b has base rate 0: it cannot be moved")
  expect_error(eqbase(c(0, 1, 1, 1), c("a", "a", "b", "b")),
               "group b has base rate 1")
  expect_error(eqbase(c(0, 0, 0, 0), c("a", "a", "b", "b")),
               "target base rate must be strictly between 0 and 1")
})

test_that("refusals name the argument", {
  y <- c(0, 1, 0, 1)
  g <- c("a", "a", "b", "b")
  expect_error(eqbase(c(0, 2, 0, 1), g), "eqbase: `y` must be 0 or 1")
  expect_error(eqbase(c(0, NA, 0, 1), g), "`y` must be 0 or 1")
  expect_error(eqbase(numeric(0), character(0)), "`y` must hold at least one")
  expect_error(eqbase(y, NULL), "`grp` must be a vector of labels")
  expect_error(eqbase(y, c("a", NA, "b", "b")), "`grp` must have no missing")
  expect_error(eqbase(y, g[-1]), "`grp` must have one value per case")
  expect_error(eqbase(y, g, target = 0.3, ref = "a"), "not both")
  expect_error(eqbase(y, g, target = 1), "strictly between 0 and 1")
  expect_error(eqbase(y, g, ref = "c"), "`ref` must be the label of one group")
  expect_error(eqbase(y, g, w = c(1, 1, 0, 1)), "`w` must be positive")
  expect_error(eqbase(y, g, w = c(1, 1)), "`w` must have one value per case")
  expect_error(eqbase(y, g, pred = c(0, 1, 2, 1)), "`pred` must be 0 or 1")
  expect_error(eqbase(y, g, pred2 = c(0, 1)), "`pred2` must be 0 or 1")
})
