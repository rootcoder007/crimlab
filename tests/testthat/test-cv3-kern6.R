test_that("scests keeps labels with a backslash or a carriage return apart", {
  # joined without escapes, ("a\rb", "c") and ("a", "b\rc") share one key
  d <- data.frame(GEO = c("a\rb", "a", "b\\c"), D = c("c", "b\rc", "d"),
                  Statistics = "Percent", VALUE = c(10, 20, 30),
                  STATUS = "")
  r <- scests(d)
  expect_identical(nrow(r), 3L)
  expect_identical(r$GEO, d$GEO)
  expect_identical(r$D, d$D)
  expect_identical(r$estimate, c(10, 20, 30))
})

test_that("erlcyc mixes a step rate by its rising periods", {
  lam <- c(2, 4, 6, 8, 6, 4)
  e <- erlcyc(lam = lam, interp = "step", mu = 1,
              rules = c("smix", "smax", "savg"), cyc = 6, nrec = 24,
              nint = 6)
  # one step a period: no period rises, so the mix takes the level itself
  for (k in c("smix", "smax", "savg")) {
    expect_identical(e$stf$leff[e$stf$rule == k], lam)
  }
  expect_identical(e$tab$rule, c("smix", "smax", "savg"))
})

test_that("gmmpnl refuses a stack too large for its arrays", {
  set.seed(1)
  g <- expand.grid(time = seq_len(1500), unit = seq_len(20))
  g$y <- rnorm(nrow(g))
  g$x <- rnorm(nrow(g))
  # 1500 time dummies over 90000 stacked rows
  expect_error(gmmpnl(g$y, g["x"], g$unit, g$time, lagmax = 2,
                      collapse = TRUE),
               "the instruments or the arrays would be too large")
})

test_that("tpsreg and krrfit refuse a df at the floor of the fit", {
  set.seed(2)
  x <- cbind(runif(12), runif(12))
  y <- rnorm(12)
  expect_error(tpsreg(x, y, df = 3 + 1e-9),
               "`df` must be above 3 and below 12")
  expect_error(krrfit(matrix(runif(10)), rnorm(10), df = 1 + 1e-12),
               "`df` must be above 1 and below 10")
})

test_that("krrfit refuses a kernel that is zero off the intercept", {
  set.seed(2)
  expect_error(krrfit(matrix(0, 10, 1), rnorm(10), kern = "linear",
                      lambda = 1),
               "the kernel matrix is zero on the penalised space")
})

test_that("dstntst names a group of no label whose interval misses", {
  dv <- data.frame(division = c("North", NA, "South", "East"),
                   rate = c(4.1, 9.3, 4.4, 5),
                   lo = c(3.6, 4.7, 3.9, 4.5), hi = c(4.6, 5.9, 4.9, 5.5))
  expect_warning(r <- dstntst(dv, "division", "rate", "lo", "hi"),
                 "does not contain the estimate for: NA")
  expect_identical(nrow(r$groups), 3L)
  expect_identical(r$groups$group, c("North", "South", "East"))
})

test_that("gologt reports no standard errors for collinear columns", {
  set.seed(4)
  n <- 60
  d <- data.frame(x = rnorm(n))
  d$y <- cut(d$x + rnorm(n), c(-Inf, -0.5, 0.5, Inf), labels = FALSE)
  d$w <- 2 * d$x
  g2 <- gologt(d, "y", c("x", "w"), fam = "acat")
  g1 <- gologt(d, "y", "x", fam = "acat")
  expect_true(all(is.nan(g2$vcov)))
  expect_true(all(is.nan(g2$coef$se)))
  expect_true(all(is.nan(as.matrix(g2$wald[, -1L])[, 1L])))
  # w = 2 x spans the same model as x alone
  expect_equal(g2$fit[["loglik"]], g1$fit[["loglik"]], tolerance = 1e-6)
})

test_that("cartr sends rows by a factor surrogate or by the majority", {
  set.seed(6)
  n <- 200
  x1 <- rnorm(n)
  f <- factor(ifelse(x1 < -0.5, "a", ifelse(x1 < 0.5, "b", "c")))
  y <- factor(ifelse(x1 + rnorm(n, sd = 0.2) > 0, "hi", "lo"))
  x1[1:20] <- NA
  f[c(1:5, 30:40)] <- NA
  d <- data.frame(x1 = x1, f = f)
  r <- cartr(d, y, sur = 3, cp = 0.05)
  tr <- r$tree
  lf <- tr[tr$var == "<leaf>", , drop = FALSE]
  expect_identical(sum(lf$n), 200L)
  expect_identical(nrow(lf), 2L)
})

test_that("cfrst gives a constant score effect a variance of 0", {
  set.seed(8)
  n <- 80
  x <- matrix(rnorm(n * 2), n)
  r <- cfrst(x = x, fold = rep(1:2, length.out = n), score = rep(2, n),
             ntree = 10)
  expect_identical(r$tau, rep(2, n))
  expect_identical(r$var, rep(0, n))
  expect_identical(r$ate$se, 0)
})

test_that("abcbf refuses summaries that are not finite", {
  expect_error(abcbf(c(1, 2), function(m) matrix(NA_real_, m, 2),
                     function(m) matrix(1, m, 2), n = 100, seed = 1),
               "`sim0\\(n\\)` must return n finite summaries")
})

test_that("gtmp warns on an expression q as is.na() does, then refuses", {
  expect_error(
    expect_warning(gtmp(c(0.1, 0.2), q = expression(1, 2)),
                   "is.na\\(\\) applied to non-\\(list or vector\\)"),
    "`q` must be numbers, one per locus"
  )
})

test_that("patidx wants one mutation rate or one per locus", {
  ch <- rbind(c(12, 14), c(9, 10))
  fa <- rbind(c(15, 16), c(9, 11))
  mo <- rbind(c(12, 12), c(9, 9))
  fr <- rbind(c(0.1, 0.2), c(0.1, 0.2))
  expect_error(patidx(ch, fa, fr, mo, mu = c(0.1, 0.2, 0.3)),
               "`mu` and `mum` must have one value or one per locus")
})

test_that("dwnexp wedges touch places on the line of a ray only on it", {
  # half = 0: both rays run due north; the vertex (0, -5) is on their
  # line but behind the source, (0, 5) on them
  s <- dwnexp(0, 0, NULL, 0, c(0, 1, 1), c(-5, -5, -6), rid = c(1, 1, 1),
              rule = "wedge", half = 0, from = FALSE)
  n <- dwnexp(0, 0, NULL, 0, c(0, 1, 1), c(5, 5, 6), rid = c(1, 1, 1),
              rule = "wedge", half = 0, from = FALSE)
  expect_identical(s$n, 0)
  expect_identical(n$n, 1)
})
