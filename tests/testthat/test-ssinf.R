# ssinf(): the split, the forward selection by extractAIC() and the
# t intervals of lm() on the held-out rows, computed in plain R.

fwd <- function(x, y, k) {
  sel <- integer(0)
  cur <- extractAIC(lm(y ~ 1), k = k)[2]
  repeat {
    cand <- setdiff(seq_len(ncol(x)), sel)
    if (!length(cand)) break
    r <- vapply(cand, function(j) sum(resid(lm(y ~ x[, c(sel, j)]))^2),
        FUN.VALUE = 0)
    j <- cand[which.min(r)]
    c <- extractAIC(lm(y ~ x[, c(sel, j)]), k = k)[2]
    if (c >= cur) break
    cur <- c
    sel <- c(sel, j)
  }
  sel
}

test_that("selection on A, inference on B, naive on all rows", {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(11)
  x <- matrix(rnorm(300), 60)
  y <- 1 + 2 * x[, 2] - x[, 4] + rnorm(60)
  for (cr in c("aic", "bic")) {
    s <- ssinf(x, y, crit = cr, seed = 3, level = 0.9)
    set.seed(3)
    p <- sample.int(60)
    A <- p[1:30]
    B <- p[31:60]
    expect_equal(sort(s$rowsa), sort(A), tolerance = testthat_tolerance())
    sel <- fwd(x[A, ], y[A], if (cr == "aic") 2 else log(30))
    expect_equal(unname(s$sel), sel, tolerance = testthat_tolerance())
    m <- lm(y[B] ~ x[B, sel])
    expect_equal(s$split$est, unname(coef(m)), tolerance = 1e-9)
    expect_equal(s$split$lo, unname(confint(m, level = 0.9)[, 1]),
                 tolerance = 1e-9)
    expect_equal(s$split$p, unname(summary(m)$coef[, 4]), tolerance = 1e-8)
    expect_equal(attr(s$split, "df"), m$df.residual,
        tolerance = testthat_tolerance())
    g <- lm(y ~ x[, sel])
    expect_equal(s$naive$hi, unname(confint(g, level = 0.9)[, 2]),
                 tolerance = 1e-9)
  }
})

test_that("maxp, nothing chosen, refusals, print", {
  set.seed(1)
  x <- matrix(rnorm(200), 40, dimnames = list(NULL, letters[1:5]))
  y <- 3 * x[, 1] + 2 * x[, 3] + rnorm(40, sd = 0.1)
  s <- ssinf(x, y, maxp = 1)
  expect_output(print(s))
  expect_length(s$sel, 1L)
  expect_named(s$sel, "a")
  z <- ssinf(x, rep(c(1, 2), 20) + 0 * x[, 1], maxp = 0)
  expect_length(z$sel, 0L)
  expect_identical(rownames(z$split), "(Intercept)")
  expect_error(ssinf(x, y, frac = 0.05), "frac")
  expect_error(ssinf(x, y, crit = "cp"), "crit")
  expect_error(ssinf(x, y[-1]), "y")
  expect_output(print(s), "Naive")
})
