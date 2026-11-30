# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

# lrperf(), ldasrc(), knnfit(), jdgbal(), gologt(), erlcmp(), cntrct(),
# cmpreg() and cfair(): checks, branches and print arms not reached
# elsewhere

test_that("lrperf() checks level; AUC and EER helpers at the edges", {
  expect_error(lrperf(c(5, 6), c(1, 2), level = 1),
               "`level` must be in (0, 1)", fixed = TRUE)
  # one score on a side: no variance from that side, AUC 1 either way
  expect_identical(.lpauc(5, c(1, 2), 1.96), c(1, 1, 1))
  expect_identical(.lpauc(c(4, 5), 1, 1.96), c(1, 1, 1))
  # the first hull point already has fnr <= fpr
  expect_identical(.lpeer(data.frame(fpr = c(0, 0.5, 1),
                                     fnr = c(0, 0.2, 0))), 0)
})

test_that("ldasrc() refuses empty inputs; the other disparities", {
  expect_error(ldasrc(matrix(numeric(0), 0, 1), numeric(0), character(0)),
               "`y` must have at least one value", fixed = TRUE)
  g <- rep(c("a", "b"), each = 4)
  y <- c(1, 1, 0, 0, 1, 0, 1, 0)
  expect_error(ldasrc(matrix(0, 8, 0), y, g),
               "`pred` must have at least one column", fixed = TRUE)
  lp <- cbind(c(1, 1, 1, 0, 1, 1, 1, 0), c(1, 1, 0, 0, 1, 1, 0, 0))
  r <- ldasrc(lp, y, g, eps = 0, disp = "di")
  expect_equal(r$tab$disp, c(1, 1))
  r <- ldasrc(lp, y, g, eps = 0, disp = "dtpr")
  expect_equal(r$tab$disp, c(0, -0.5))
})

test_that("knnfit() for numbers: length check, predict and print", {
  set.seed(1)
  kx <- matrix(runif(40), 20)
  ky <- rnorm(20)
  expect_error(knnfit(kx, ky[-1], k = 3),
               "`y` must have one value per row of `x`, 20", fixed = TRUE)
  f <- knnfit(kx, ky, k = 3)
  p <- predict(f, kx[1:2, ])
  expect_true(is.numeric(p) && length(p) == 2L)
  expect_output(print(f), "Leave-one-out mean squared error:", fixed = TRUE)
})

test_that("jdgbal() with no usable cell; Kolmogorov tail at 0", {
  r <- jdgbal(c(1, 2, 3, 4), len = c("a", "b", "c", "d"), seed = 1)
  expect_identical(nrow(r$cells), 0L)
  expect_named(r$cells, c("cell", "n", "groups", "f", "p", "exact", "nperm"))
  expect_identical(.j2pk(0), 1)
  expect_identical(.j2pk(-1), 1)
})

test_that("gologt() prints both families and a fit not converged", {
  set.seed(4)
  d <- data.frame(y = sample(1:3, 200, TRUE), x = rnorm(200),
                  z = rnorm(200))
  a <- gologt(d, "y", c("x", "z"), par = "x", fam = "acat")
  expect_output(print(a), "adjacent-category logit", fixed = TRUE)
  expect_output(print(a), "against parallel slopes", fixed = TRUE)
  b <- gologt(d, "y", "x", maxit = 1)
  expect_identical(b$fit[["conv"]], 0)
  expect_output(print(b), "(not converged)", fixed = TRUE)
  expect_output(print(b), "against proportional odds", fixed = TRUE)
  expect_error(gologt(d, "y", "x", lev = c(1, NA, 3)),
               "`lev` must be distinct levels with no missing values",
               fixed = TRUE)
})

test_that("print.erlcmp() shows the target and the table", {
  r <- erlcmp(6 + 4 * sin(2 * pi * (0:23) / 24), mu = 1, tgt = 0.2,
              rules = c("none", "mean"), nstep = 10)
  expect_output(expect_identical(print(r), r),
                "target P(delay) 0.2", fixed = TRUE)
})

kn2 <- function() {
  list(
    y = c(1, 1, 0, 1, 0, 0, 0, 0, NA, NA, 1, 1, 0, 0, 0, 0, NA, NA, NA, NA),
    rel = c(rep(TRUE, 8), FALSE, FALSE, rep(TRUE, 6), rep(FALSE, 4)),
    pri = c(0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.95, 0.7,
            0.9, 0.2, 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4),
    len = rep(c("a", "b"), each = 10)
  )
}

test_that("cntrct(): one outcome, one group, a followed group's caps", {
  k <- kn2()
  expect_error(cntrct(cbind(k$y, k$y), k$rel, k$pri, len = k$len),
               "`y` must be one outcome", fixed = TRUE)
  r <- cntrct(k$y, k$rel, k$pri, len = rep("a", 20))
  expect_identical(nrow(r$cmp), 0L)
  expect_true("xcrime" %in% names(r$cmp))
  gr <- rep("x", 20)
  gr[c(1, 17:20)] <- "y"
  # the followed group: 4 of 10 detained in b, none in a; the rule
  # detains at most 0.1 of it, never 0.4: the cap is the whole 0.2
  m <- cntrct(k$y, k$rel, k$pri, len = k$len, grp = gr)$cmp
  expect_equal(c(m$fjail, m$xcap), c(0.4, 0.2), tolerance = 1e-15)
  # b as reference: a releases more, no contraction to compare
  m <- cntrct(k$y, k$rel, k$pri, len = k$len, grp = gr, ref = "b")$cmp
  expect_equal(m$djail, -0.2, tolerance = 1e-15)
  expect_true(is.na(m$xcap) && is.na(m$frule))
})

test_that("cmpreg(): exposure, refusals and the convergence note", {
  set.seed(3)
  y <- rpois(40, 2)
  x <- rnorm(40)
  r <- cmpreg(y, x, expo = rep(2, 40))
  r0 <- cmpreg(y, x)
  # a constant exposure moves the intercept of mu only
  expect_equal(r$loglik, r0$loglik, tolerance = 1e-6)
  expect_output(print(cmpreg(y, x, maxit = 1)),
                "note: the optimiser did not converge", fixed = TRUE)
  expect_error(cmpreg(c(0, 0, 0, 1e6), maxit = 50),
               "the normalising sum needs more than 131072 terms",
               fixed = TRUE)
  expect_error(cmpreg(c(5, 5, 5, 5, 5)),
               "the information matrix is not positive definite at the fit",
               fixed = TRUE)
})

test_that("cfair(): one group, paths, a logical group and failed resamples", {
  cd <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
  f <- c("(const)" = -2, x = 1)
  expect_error(cfair(cd[1:3, ], list(x = "g"), "g", f),
               "`g` must hold at least two groups", fixed = TRUE)
  expect_error(cfair(cd, list(x = "g"), "g", f, paths = 1),
               "`paths` must be names", fixed = TRUE)
  cl <- cd
  cl$g <- cl$g == 1
  r <- cfair(cl, list(x = "g"), "g", f)
  expect_identical(r$rows$to, as.character(!cl$g))
  expect_equal(r$rows$diff, rep(c(-2, 2), each = 3), tolerance = 1e-12)
  # one row in group 1: a resample without it cannot be fitted and is
  # left out of the bootstrap
  c1 <- data.frame(g = c(rep(0, 10), 1), x = c(1:10 / 4, 3))
  d <- .cfin(c1, list(x = "g"), "g", f, NULL, NULL, "identity", FALSE, "f")
  expect_error(.cffit(d, c1[1:10, ], "f"), "is collinear with the others")
  b <- cfair(c1, list(x = "g"), "g", f, nboot = 30, seed = 1)$boot
  expect_true(all(is.finite(b$se)))
})
