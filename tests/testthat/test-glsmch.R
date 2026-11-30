# glsmch(): the handbook's Table 18.1 (printed bounds, two decimals), the
# ASTM rule computed literally, t intervals from t.test(), Hotelling's T2
# from its definition, and simulated rates against closed forms.

t181 <- function() {
  k <- rbind(c(30500, 2217, 4169, 206, 112, 2.994, 5.728, 2.54, 0.542, 1.086),
             c(30110, 2150, 4213, 194, 111, 3.034, 5.648, 2.81, 0.68, 1.056),
             c(30580, 2226, 4155, 208, 115, 2.954, 5.69, 2.58, 0.89, 1.13))
  colnames(k) <- c("Mg", "Al", "Fe", "Ti", "Mn", "La", "Ce", "Nd", "Sm", "Pb")
  list(k = k, r = c(30400, 2321, 4590, 240, 112, 2.4, 5.8, 3, 0.7, 1.3))
}

test_that("glsmch reproduces Table 18.1", {
  d <- t181()
  g <- glsmch(d$k, d$r)
  # printed lower and upper bounds (Table 18.1); Nd, Sm and Pb are
  # printed from rounded means and SDs, so those three are left out here
  lo <- c(26749.07, 1933.95, 3677.52, 172.39, 99.15, 2.63, 5.01)
  hi <- c(34044.27, 2461.39, 4680.48, 232.95, 126.19, 3.35, 6.37)
  # (Ti's lower bound is printed as 172.39 from the rounded SD 7.57;
  # unrounded it is 172.379)
  expect_lte(max(abs(round(g$tab$lo[1:7], 2) - lo)), 0.0100001)
  expect_lte(max(abs(round(g$tab$hi[1:7], 2) - hi)), 0.0100001)
  # the handbook names Ti and Pb; La (2.4 < 2.63) is outside too
  expect_identical(g$tab$elem[g$tab$out], c("Ti", "La", "Pb"))
  expect_false(g$match)
  m <- colMeans(d$k)
  s <- pmax(0.03 * m, apply(d$k, 2, sd))
  expect_equal(g$tab$lo, unname(m - 4 * s), tolerance = 1e-14)
  expect_equal(g$tab$hi, unname(m + 4 * s), tolerance = 1e-14)
  expect_null(g$t2)
  expect_null(g$rate)
  expect_true(glsmch(d$k, d$r, nsd = 100)$match)
})

test_that("glsmch on the log scale floors the SD at rsd itself", {
  d <- t181()
  g <- glsmch(d$k, d$r, log = TRUE)
  lk <- log(d$k)
  s <- pmax(0.03, apply(lk, 2, sd))
  expect_equal(g$tab$hi, unname(colMeans(lk) + 4 * s), tolerance = 1e-14)
  expect_equal(g$tab$r, log(d$r), tolerance = 1e-14)
})

set.seed(11)
kk <- matrix(rnorm(8 * 3, 5), 8, 3)
rr <- matrix(rnorm(6 * 3, 5.3), 6, 3)

test_that("glsmch t intervals equal t.test with equal variances", {
  g <- glsmch(kk, rr, mthd = "t", level = 0.998)
  for (j in 1:3) {
    ci <- t.test(kk[, j], rr[, j], var.equal = TRUE,
                 conf.level = 0.998)$conf.int
    expect_equal(c(g$tab$lo[j], g$tab$hi[j]), as.numeric(ci),
                 tolerance = 1e-12)
  }
  expect_identical(g$match, all(g$tab$lo <= 0 & g$tab$hi >= 0))
})

test_that("glsmch Hotelling T2 from its definition", {
  g <- glsmch(kk, rr, mthd = "t2")
  m <- 8
  n <- 6
  d <- colMeans(kk) - colMeans(rr)
  sp <- ((m - 1) * cov(kk) + (n - 1) * cov(rr)) / (m + n - 2)
  t2 <- m * n / (m + n) * drop(t(d) %*% solve(sp) %*% d)
  f <- (m + n - 3 - 1) / ((m + n - 2) * 3) * t2
  expect_equal(g$t2[["stat"]], t2, tolerance = 1e-12)
  expect_equal(g$t2[["f"]], f, tolerance = 1e-12)
  expect_equal(g$t2[["df2"]], 10, tolerance = testthat_tolerance())
  expect_equal(g$t2[["p"]], pf(f, 3, 10, lower.tail = FALSE),
               tolerance = 1e-12)
  expect_identical(g$match, g$t2[["p"]] > 0.05)
  # row order does not matter
  expect_equal(glsmch(kk[8:1, ], rr[6:1, ], mthd = "t2")$t2, g$t2,
               tolerance = 1e-12)
})

test_that("glsmch simulated rates match closed forms", {
  # p = 1, rsd so large that s* = rsd always: match iff |ybar - xbar| <=
  # nsd * rsd, ybar - xbar ~ N(delta, 2 sigma^2 / nrep)
  v <- matrix(0.05^2)
  k1 <- matrix(c(1, 1.1), 2, 1)
  g <- glsmch(k1, 1, nsd = 2, rsd = 0.05, log = TRUE,
              sim = list(v = v, delta = c(0, 0.1), nrep = 3, nsim = 10000,
                         seed = 5))
  sd <- 0.05 * sqrt(2 / 3)
  h <- 2 * 0.05
  rt <- pnorm((h - c(0, 0.1)) / sd) - pnorm((-h - c(0, 0.1)) / sd)
  # s* = max(0.05, s): s exceeds 0.05 with probability P(chisq_2 > 2 * 2)
  # = exp(-2) when sigma = 0.05; the rate then only grows: bound below
  expect_true(all(g$rate$rate >= rt - 4 * g$rate$se))
  expect_equal(g$rate$se, sqrt(g$rate$rate * (1 - g$rate$rate) / 10000),
      tolerance = testthat_tolerance())
  # T2 is exact: at delta = 0 the match rate is the level
  set.seed(1)
  a <- matrix(rnorm(4), 2)
  v2 <- crossprod(a) + diag(2) * 0.1
  g <- glsmch(kk[, 1:2], rr[, 1:2], mthd = "t2", log = FALSE,
              sim = list(v = v2, delta = 0, nrep = 5, nsim = 10000,
                         seed = 2))
  expect_lt(abs(g$rate$rate - 0.95), 4 * sqrt(0.95 * 0.05 / 10000))
})

test_that("glsmch simulation restores the caller's random stream", {
  set.seed(9)
  s0 <- .Random.seed
  glsmch(kk, rr[1, ], log = TRUE,
         sim = list(v = diag(0.01, 3), delta = 0, nsim = 50, seed = 1,
                    wdf = 20, tdf = 5))
  expect_identical(.Random.seed, s0)
  a <- glsmch(kk, rr[1, ], sim = list(v = diag(0.01, 3), nsim = 50,
                                      seed = 3, wdf = 20))$rate
  b <- glsmch(kk, rr[1, ], sim = list(v = diag(0.01, 3), nsim = 50,
                                      seed = 3, wdf = 20))$rate
  expect_identical(a, b)
})

test_that("glsmch refusals", {
  e <- function(m, ...) expect_error(glsmch(...), m, fixed = TRUE)
  e("glsmch: `k` must be a matrix with at least two replicates (rows).",
    kk[1, , drop = FALSE], rr)
  e("glsmch: `r` must have one column per element of `k` (3).", kk, 1:2)
  e("glsmch: `r` must hold at least two replicates for mthd = \"t2\".", kk,
    rr[1, ], mthd = "t2")
  e(paste("glsmch: Hotelling's T2 needs at least 5 replicates in all",
          "(elements + 2), not 4."),
    kk[1:2, ], rr[1:2, ], mthd = "t2")
  e("glsmch: the pooled covariance matrix is singular.",
    cbind(kk, kk[, 1]), cbind(rr, rr[, 1]), mthd = "t2")
  e("glsmch: concentrations must be positive with `log = TRUE`.", -kk, rr,
    log = TRUE)
  e("glsmch: `k` must be finite numbers with no missing values.",
    rbind(kk, NA), rr)
  e("glsmch: `sim$v` must be positive definite.", kk, rr,
    sim = list(v = matrix(1, 3, 3)))
  e("glsmch: `sim$v` must be a symmetric 3 by 3 numeric matrix.", kk, rr,
    sim = list(v = diag(2)))
  e("glsmch: `sim$tdf` must be above 2 (or Inf).", kk, rr,
    sim = list(v = diag(3), tdf = 2))
  e("glsmch: `sim$nrep` must be at least 3 for Hotelling's T2.", kk, rr,
    mthd = "t2", sim = list(v = diag(3), nrep = 2))
  e("glsmch: `mthd` must be one of", kk, rr, mthd = "x")
})
