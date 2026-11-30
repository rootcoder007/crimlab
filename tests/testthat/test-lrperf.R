# lrperf(): each metric from its definition on small sets, the DeLong
# variance against pROC, and the hull EER against the max-min Bayes error.

test_that("lrperf on a separated set: Brier 0.06677, AUC 1, EER 0", {
  s <- c(50, 200, 8)
  d <- c(0.01, 0.2, 1.5)
  r <- lrperf(s, d)
  ps <- s / (1 + s)
  pd <- d / (1 + d)
  expect_equal(r[["stat"]][["brier"]], (mean((1 - ps)^2) + mean(pd^2)) / 2,
               tolerance = 1e-14)
  expect_equal(round(r[["stat"]][["brier"]], 5), 0.06677)
  expect_identical(r[["stat"]][["auc"]], 1)
  expect_identical(r[["stat"]][["eer"]], 0)
  expect_equal(r[["rme"]][["rate"]], c(0, 1 / 3),
      tolerance = testthat_tolerance())
  expect_equal(r[["stat"]][["cllr"]],
               (mean(log2(1 + 1 / s)) + mean(log2(1 + d))) / 2,
               tolerance = 1e-12)
})

test_that("lrperf Brier weighs the classes by the prior", {
  s <- c(5, 0.5, 30)
  d <- c(0.1, 2, 0.4, 0.05)
  p0 <- 0.2
  ps <- p0 * s / (p0 * s + 1 - p0)
  pd <- p0 * d / (p0 * d + 1 - p0)
  expect_equal(lrperf(s, d, p0 = p0)[["stat"]][["brier"]],
               p0 * mean((1 - ps)^2) + (1 - p0) * mean(pd^2),
               tolerance = 1e-14)
})

test_that("lrperf AUC, DeLong interval and misleading-evidence intervals", {
  s <- c(5, 0.5, 30, 2, 2, 9)
  d <- c(0.1, 2, 0.4, 0.05, 3, 0.7, 0.2)
  r <- lrperf(s, d, level = 0.9)
  psi <- outer(s, d, ">") + 0.5 * outer(s, d, "==")
  se <- sqrt(stats::var(rowMeans(psi)) / 6 + stats::var(colMeans(psi)) / 7)
  expect_equal(r[["stat"]][["auc"]], mean(psi),
      tolerance = testthat_tolerance())
  expect_equal(r[["stat"]][["auclo"]], mean(psi) - stats::qnorm(0.95) * se,
               tolerance = 1e-13)
  # the DeLong error of pROC, stored in ref/lrperf.txt by dev/ref/lrperf.R
  expect_equal(refget("lrperf")$se, se, tolerance = 1e-12)
})

test_that("lrperf misleading-evidence intervals are Clopper-Pearson", {
  s <- c(5, 0.5, 30, 2, 0.9, 9)
  d <- c(0.1, 2, 0.4, 0.05, 3, 0.7, 0.2)
  r <- lrperf(s, d)[["rme"]]
  expect_identical(r[["x"]], c(2L, 2L))
  bt <- stats::binom.test(2, 6)[["conf.int"]]
  expect_equal(c(r[["lo"]][1], r[["hi"]][1]), as.numeric(bt),
               tolerance = 1e-12)
})

test_that("lrperf EER is the max over priors of the least Bayes error", {
  s <- c(5, 0.5, 30, 2, 0.9, 9, 1.2)
  d <- c(0.1, 2, 0.4, 0.05, 3, 0.7, 0.2, 1.1)
  r <- lrperf(s, d)
  det <- r[["det"]]
  pg <- seq(0, 1, length.out = 20001)
  be <- vapply(pg, function(p) min(p * det[["fnr"]] + (1 - p) * det[["fpr"]]),
               0)
  expect_equal(r[["stat"]][["eer"]], max(be), tolerance = 1e-4)
  # the DET points count ratios at or above the threshold as same-source
  expect_equal(det[["fpr"]][det[["log10lr"]] == log10(2)], 2 / 8,
      tolerance = testthat_tolerance())
  expect_equal(det[["fnr"]][det[["log10lr"]] == log10(2)], 3 / 7,
      tolerance = testthat_tolerance())
})

test_that("lrperf bound and cal columns", {
  s <- c(5, 0.05, 30, 200)
  d <- c(0.1, 20, 400, 0.05)
  r <- lrperf(s, d, k = c(10, 100))
  expect_equal(r[["bound"]][["diff"]], c(2, 1) / 4,
      tolerance = testthat_tolerance())
  expect_equal(r[["bound"]][["same"]], c(1, 0) / 4,
      tolerance = testthat_tolerance())
  lc <- lrcal(s, d)
  expect_equal(r[["cal"]][["cal"]], c(lc[["same"]], lc[["diff"]]),
      tolerance = testthat_tolerance())
  expect_equal(r[["stat"]][["cllr"]] - r[["stat"]][["min"]],
               r[["stat"]][["cal"]], tolerance = 1e-12)
})

test_that("lrperf refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(lrperf(numeric(0), 1), "lrperf: `same` must be positive finite numbers")
  e(lrperf(1, 0), "lrperf: `diff` must be positive finite numbers")
  e(lrperf(1, 1, p0 = 1), "lrperf: `p0` must be in (0, 1).")
  e(lrperf(1, 1, k = 0.5), "lrperf: `k` must be at least 1.")
})
