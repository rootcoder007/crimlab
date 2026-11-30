# bbxerr(): the counts of Ulery et al. (2011) as the handbook gives them
# (Table 2.2: a = 3622, b = 6, c = 450, d = 3663; Table 13.1 for the
# inconclusives) and the MDPD denominators of section 13.5.2.

ul <- function() {
  list(t = rep(c(TRUE, FALSE), c(3663 + 1856 + 450, 6 + 455 + 3622)),
       c = rep(c("id", "inc", "excl", "id", "inc", "excl"),
               c(3663, 1856, 450, 6, 455, 3622)))
}

test_that("bbxerr reproduces the conclusive-only rates and ratios", {
  u <- ul()
  r <- bbxerr(u$t, u$c)
  expect_equal(r$rate$est, c(6 / 3628, 450 / 4113),
      tolerance = testthat_tolerance())
  expect_equal(round(r$rate$est[1] * 100, 2), 0.17) # p = 6/3628 = 0.17%
  # Table 2.3, Wilson is not used here; the exact upper bound of PCAST
  expect_equal(r$rate$up[1], stats::qbeta(0.95, 7, 3622), tolerance = 1e-12)
  expect_equal(round(r$rate$up[1], 5), 0.00326)
  bt <- stats::binom.test(6, 3628)$conf.int
  expect_equal(c(r$rate$lo[1], r$rate$hi[1]), as.numeric(bt),
               tolerance = 1e-10)
  lp <- (3663 / 4113) / (6 / 3628)
  se <- sqrt(1 / 3663 - 1 / 4113 + 1 / 6 - 1 / 3628)
  expect_equal(r$lr$est[1], lp, tolerance = 1e-12)
  expect_equal(c(r$lr$lo[1], r$lr$hi[1]),
               lp * exp(c(-1, 1) * stats::qnorm(0.975) * se),
               tolerance = 1e-12)
  expect_equal(round(c(r$lr$est[1], r$lr$lo[1], r$lr$hi[1]), 1),
               c(538.5, 242.1, 1198.0))
  expect_equal(round(c(r$lr$est[2], r$lr$lo[2], r$lr$hi[2]), 4),
               c(0.1096, 0.1004, 0.1196))
})

test_that("bbxerr counts inconclusives three ways", {
  u <- ul()
  expect_equal(bbxerr(u$t, u$c, inc = "include")$rate$est,
               c(6 / 4083, 450 / 5969), tolerance = testthat_tolerance())
  expect_equal(bbxerr(u$t, u$c, inc = "error")$rate$est,
               c(461 / 4083, 2306 / 5969), tolerance = testthat_tolerance())
  ct <- bbxerr(u$t, u$c)$cat
  expect_identical(ct$call, c("excl", "id", "inc"))
  expect_equal(ct$lr[3], (1856 / 5969) / (455 / 4083), tolerance = 1e-13)
})

test_that("bbxerr gives the MDPD rates 3.0%, 4.2% and 1 in 18", {
  t <- rep(FALSE, 1398)
  cl <- rep(c("id", "inc", "excl"), c(42, 403, 953))
  t <- c(t, TRUE)
  cl <- c(cl, "id")
  a <- bbxerr(t, cl, inc = "include")$rate
  b <- bbxerr(t, cl)$rate
  expect_equal(round(a$est[1] * 100, 1), 3.0)
  expect_equal(round(b$est[1] * 100, 1), 4.2)
  expect_equal(round(1 / b$up[1], 1), 18.4)
})

test_that("bbxerr bounds LR+ when there is no false positive", {
  t <- rep(c(TRUE, FALSE), c(20, 30))
  cl <- c(rep("id", 18), "excl", "inc", rep("excl", 30))
  r <- bbxerr(t, cl)
  expect_identical(r$lr$est[1], Inf)
  expect_equal(r$lr$lo[1], (18 / 19) / (1 - 0.05^(1 / 30)), tolerance = 1e-12)
  expect_identical(r$lr$meth, c("bound", "simel"))
})

test_that("bbxerr resamples examiners reproducibly", {
  set.seed(2)
  t <- rep(c(TRUE, FALSE), 60)
  cl <- ifelse(t, sample(c("id", "excl"), 120, TRUE, c(0.8, 0.2)),
               sample(c("id", "excl"), 120, TRUE, c(0.1, 0.9)))
  ex <- rep(sprintf("e%02d", 1:12), each = 10)
  a <- bbxerr(t, cl, ex, nboot = 200, seed = 4)
  b <- bbxerr(t, cl, ex, nboot = 200, seed = 4)
  expect_identical(a, b)
  expect_identical(a$seed, 4)
  # the first replicate by hand: twelve examiners drawn from cunif
  u <- cunif(200 * 12, 4)
  q <- matrix(NA, 200, 2)
  for (k in 1:200) {
    i <- unlist(split(1:120, ex)[floor(u[(k - 1) * 12 + 1:12] * 12) + 1])
    m <- cl[i][t[i]]
    v <- cl[i][!t[i]]
    q[k, ] <- c(mean(v == "id"), mean(m == "excl"))
  }
  expect_equal(a$rate$blo, apply(q, 2, stats::quantile, 0.025, names = FALSE),
      tolerance = testthat_tolerance())
  expect_equal(a$rate$bhi, apply(q, 2, stats::quantile, 0.975, names = FALSE),
      tolerance = testthat_tolerance())
})

test_that("bbxerr handles missing values and refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(bbxerr(c(TRUE, NA, FALSE), c("id", "id", "excl")),
    "bbxerr: missing values: drop them or set `narm = TRUE`.")
  r <- bbxerr(c(TRUE, NA, FALSE), c("id", "id", "excl"), narm = TRUE)
  expect_identical(r$rate$n, c(1L, 1L))
  e(bbxerr(c(TRUE, TRUE), c("id", "id")), "mated and non-mated")
  e(bbxerr(c(1, 2), c("id", "id")), "bbxerr: `truth` must be TRUE/FALSE")
  e(bbxerr(TRUE, c("id", "id")), "must have one length")
  e(bbxerr(c(TRUE, FALSE), c("id", "x"), nboot = 5), "needs `examiner`")
  e(bbxerr(c(TRUE, FALSE), c("id", "x"), pos = "x", neg = "x"),
    "two different labels")
})
