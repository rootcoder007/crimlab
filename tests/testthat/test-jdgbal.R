test_that("jdgbal reproduces the hand example: F = 8, exact p = 1/3", {
  r <- jdgbal(c(1, 2, 3, 4), len = c("a", "a", "b", "b"), seed = 1)
  expect_equal(r$cells$f, 8, tolerance = 1e-14)
  expect_equal(r$cells$p, 1 / 3, tolerance = 1e-15)
  expect_true(r$cells$exact)
  expect_equal(r$cells$nperm, 6, tolerance = testthat_tolerance())
  # random permutations instead (6 arrangements > nperm = 5)
  m <- jdgbal(c(1, 2, 3, 4), len = c("a", "a", "b", "b"), nperm = 5,
              seed = 1)$cells
  expect_false(m$exact)
  expect_gte(m$p, 1 / 6)
  expect_lte(m$p, 1)
})

test_that("jdgbal agrees with anova() and literal enumeration", {
  set.seed(5)
  x <- round(rnorm(9), 2)
  g <- c(1, 1, 2, 2, 2, 3, 3, 3, 3)
  r <- jdgbal(x, len = g, nperm = 2000, seed = 2)$cells
  a <- stats::anova(stats::lm(x ~ factor(g)))
  expect_equal(r$f, a[["F value"]][1], tolerance = 1e-12)
  # every assignment of the labels to positions, by brute force
  pm <- function(v) {
    if (length(v) <= 1) return(list(v))
    out <- list()
    for (i in unique(v)) {
      for (q in pm(v[-match(i, v)])) out[[length(out) + 1]] <- c(i, q)
    }
    out
  }
  fs <- vapply(pm(g), function(gp) {
    stats::anova(stats::lm(x ~ factor(gp)))[["F value"]][1]
  }, 0)
  expect_length(fs, 1260L)
  expect_true(r$exact)
  expect_equal(r$p, mean(fs >= r$f - 1e-9 * (1 + r$f)), tolerance = 1e-15)
})

test_that("jdgbal: cells, permutations, KS, groups formed, order", {
  set.seed(9)
  n <- 300
  cell <- sample(paste0("c", 1:6), n, TRUE)
  len <- sample(c("L1", "L2", "L3"), n, TRUE)
  x <- rnorm(n)
  r <- jdgbal(x, len, cell, nperm = 99, seed = 4)
  expect_equal(nrow(r$cells), 6L, tolerance = testthat_tolerance())
  expect_false(any(r$cells$exact))
  expect_true(all(r$cells$p > 0 & r$cells$p <= 1))
  # the p-values are (1 + hits) / 100
  expect_equal(r$cells$p * 100, round(r$cells$p * 100), tolerance = 1e-12)
  expect_identical(jdgbal(x, len, cell, nperm = 99, seed = 4)$cells,
                   r$cells)
  ks <- suppressWarnings(stats::ks.test(r$cells$p, "punif", exact = FALSE))
  expect_equal(r$ks[["d"]], unname(ks$statistic), tolerance = 1e-14)
  expect_equal(r$ks[["p"]], ks$p.value, tolerance = 1e-10)
  expect_equal(sum(r$hist), 6L, tolerance = testthat_tolerance())
  # one cell: the F of each cell is anova()'s
  i <- cell == "c3"
  expect_equal(r$cells$f[r$cells$cell == "c3"],
               stats::anova(stats::lm(x[i] ~ factor(len[i])))[["F value"]][1],
               tolerance = 1e-12)
  # an index shifted by group gives small p-values
  x2 <- x + 2 * (len == "L1")
  s <- jdgbal(x2, len, cell, nperm = 99, seed = 4)
  expect_true(all(s$cells$p <= 0.02))
  # groups from decision-makers: five judges per cell with distinct rates
  dm <- paste0(cell, "-", sample(1:5, n, TRUE))
  rel <- runif(n) < 0.3 + 0.1 * as.numeric(substring(dm, 4))
  g <- jdgbal(x, strata = cell, dm = dm, rel = rel, nperm = 49, seed = 1)
  expect_equal(nrow(g$cells), 6L, tolerance = testthat_tolerance())
  expect_true(all(g$cells$groups == 5L))
  expect_equal(g$nout, 0L, tolerance = testthat_tolerance())
  # the KS p-value on both sides of t = 1 against ks.test()
  for (pv in list(c(0.1, 0.35, 0.5, 0.62, 0.9), c(0.01, 0.02, 0.05, 0.1,
                                                   0.12, 0.2, 0.3))) {
    k <- .j2ks(pv)
    ks <- stats::ks.test(pv, "punif", exact = FALSE)
    expect_equal(k[["p"]], ks$p.value, tolerance = 1e-10)
  }
  pv <- c(0.01, 0.02, 0.05, 0.1, 0.12, 0.2, 0.3)
  expect_gt(sqrt(7) * .j2ks(pv)[["d"]], 1)
})

test_that("jdgbal: constant index, Inf, refusals", {
  r <- jdgbal(c(1, 1, 1, 1), len = c(1, 1, 2, 2))
  expect_equal(nrow(r$cells), 0L, tolerance = testthat_tolerance())
  expect_equal(r$nskip, 1L, tolerance = testthat_tolerance())
  i <- jdgbal(c(1, 1, 2, 2), len = c(1, 1, 2, 2))$cells
  expect_equal(i$f, Inf, tolerance = testthat_tolerance())
  expect_equal(i$p, 2 / 6, tolerance = 1e-15)
  expect_error(jdgbal(1:4), "jdgbal: `len`, or `dm` and `rel` to form")
  expect_error(jdgbal(c(1, NA, 3, 4), len = c(1, 1, 2, 2)),
               "jdgbal: `idx` has missing values")
  expect_equal(jdgbal(c(1, NA, 3, 4, 5), len = c(1, 1, 2, 2, 2),
                      narm = TRUE)$ndrop, 1L, tolerance = testthat_tolerance())
  expect_error(jdgbal(1:4, len = 1:4, nperm = 0), "jdgbal: `nperm` must be")
  expect_output(print(jdgbal(c(1, 2, 3, 4), len = c(1, 1, 2, 2), seed = 1)),
                "jdgbal: 1 cells")
})
