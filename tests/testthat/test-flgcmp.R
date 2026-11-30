test_that("flgcmp reproduces the hand example", {
  a <- c(10, 9, 8, 1, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
  b <- c(1, 9, 8, 10, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
  y <- c(1, 1, 0, 1, rep(0, 6))
  r <- flgcmp(a, b, y, top = 0.3)$tab
  expect_equal(r$ovl, 2 / 3, tolerance = 1e-14)
  expect_equal(c(r$both, r$aonly, r$bonly, r$a, r$b),
               c(0.5, 1, 1, 2 / 3, 2 / 3), tolerance = 1e-14)
  expect_equal(c(r$na, r$nb, r$nab), c(3, 3, 2),
      tolerance = testthat_tolerance())
  expect_equal(c(r$oboth, r$oaonly, r$obonly), c(2L, 1L, 1L),
      tolerance = testthat_tolerance())
})

test_that("flgcmp agrees with the definition, weights and unknowns", {
  set.seed(11)
  n <- 60
  a <- round(rnorm(n), 1)
  b <- round(a + rnorm(n), 1)
  y <- rbinom(n, 1, 0.4)
  y[sample(n, 15)] <- NA
  w <- sample(1:4, n, TRUE)
  for (q in c(0.07, 0.25, 1)) {
    r <- flgcmp(a, b, y, top = q, w = w)$tab
    cut <- function(s) {
      t <- sort(unique(s), decreasing = TRUE)
      t[which(vapply(t, function(v) sum(w[s >= v]), 0) >=
                q * sum(w) - 1e-7)[1]]
    }
    fa <- a >= cut(a)
    fb <- b >= cut(b)
    yb <- function(s) {
      s <- s & !is.na(y)
      sum(w[s] * y[s]) / sum(w[s])
    }
    expect_equal(r$ovl, sum(w[fa & fb]) / sum(w[fa]), tolerance = 1e-14)
    expect_equal(c(r$both, r$aonly, r$bonly, r$a, r$b),
                 c(yb(fa & fb), yb(fa & !fb), yb(fb & !fa), yb(fa), yb(fb)),
                 tolerance = 1e-14)
    expect_equal(r$na, sum(w[fa]), tolerance = testthat_tolerance())
  }
  # the whole population: every case flagged by both
  r <- flgcmp(a, b, y, top = 1, w = w)$tab
  expect_equal(r$ovl, 1, tolerance = testthat_tolerance())
  expect_true(is.nan(r$aonly))
  expect_true(is.nan(r$bonly))
})

test_that("flgcmp: ties, row order, constant scores, obs, narm", {
  a <- c(5, 5, 5, 1, 1, 0)
  b <- c(0, 1, 2, 3, 4, 5)
  y <- c(1, 0, 1, 0, 1, 1)
  r <- flgcmp(a, b, y, top = 1 / 6)
  # three cases tie at the top of a: all flagged
  expect_equal(r$tab$na, 3, tolerance = testthat_tolerance())
  expect_equal(r$tab$nb, 1, tolerance = testthat_tolerance())
  expect_equal(r$tab$ovl, 0, tolerance = testthat_tolerance())
  o <- c(4, 2, 6, 1, 5, 3)
  expect_equal(flgcmp(a[o], b[o], y[o], top = 0.5)$tab,
               flgcmp(a, b, y, top = 0.5)$tab, tolerance = testthat_tolerance())
  k <- flgcmp(rep(1, 6), b, y, top = 0.1)$tab
  expect_equal(k$na, 6, tolerance = testthat_tolerance())
  # obs marks the released; y elsewhere is ignored
  ob <- c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE)
  expect_equal(flgcmp(a, b, y, top = 0.5, obs = ob)$tab$a, 0.5)
  expect_equal(flgcmp(a, b, c(1, 0, NA, 0, 1, 1), top = 0.5)$tab$a, 0.5)
  expect_error(flgcmp(a, b, c(1, 0, NA, 0, 1, 1), obs = rep(TRUE, 6)),
               "flgcmp: `obs` must be TRUE or FALSE, and `y` known")
  expect_error(flgcmp(c(NA, a[-1]), b, y), "flgcmp: `a` has missing values")
  d <- flgcmp(c(NA, a[-1]), b, y, top = 0.5, narm = TRUE)
  expect_equal(d$ndrop, 1L, tolerance = testthat_tolerance())
  expect_equal(d$tab, flgcmp(a[-1], b[-1], y[-1], top = 0.5)$tab,
      tolerance = testthat_tolerance())
  # factor outcome and labels are refused in the caller's terms
  expect_error(flgcmp(a, b, factor(y)), "flgcmp: `y` must be 0 or 1")
  expect_error(flgcmp(a, b[-1], y), "flgcmp: `b` must be numbers, one per")
  expect_error(flgcmp(a, b, y, top = 0), "flgcmp: `top` must be positive")
  expect_error(flgcmp(a, b, y, top = 1.5), "flgcmp: `top` must be")
  expect_error(flgcmp(a, b, y, w = rep(-1, 6)), "flgcmp: `w` must be at")
  expect_error(flgcmp(numeric(0), numeric(0), numeric(0)),
               "flgcmp: `w` must have a positive total")
  expect_error(flgcmp(a, b, y, w = rep(0, 6)), "positive total")
  # one case
  expect_equal(flgcmp(1, 2, 1, top = 0.5)$tab$both, 1,
      tolerance = testthat_tolerance())
  expect_output(print(flgcmp(a, b, y)), "flgcmp: 6 cases")
})

test_that("flgcmp: systemic failure across three systems (worked example)", {
  m1 <- c(1, 1, 0, 0, 0, 1, 0, 0, 0, 0)
  m2 <- c(1, 0, 1, 0, 0, 1, 0, 0, 0, 0)
  m3 <- c(1, 1, 0, 1, 0, 0, 0, 0, 0, 0)
  r <- flgcmp(m1, m2, rep(0, 10), top = 0.3, more = m3)
  s <- r$sys
  expect_identical(s$grp, "all")
  expect_equal(s$k, 3, tolerance = testthat_tolerance())
  expect_equal(s$all, 0.1, tolerance = 1e-15)
  expect_equal(s$indep, 0.027, tolerance = 1e-15)
  expect_equal(s$ratio, 0.1 / 0.027, tolerance = 1e-14)
  expect_true(is.na(s$p))
  # by group, literally
  g <- rep(c("u", "v"), 5)
  s <- flgcmp(m1, m2, rep(0, 10), top = 0.3, more = m3, grp = g)$sys
  for (h in c("u", "v")) {
    i <- g == h
    expect_equal(s$all[s$grp == h], mean((m1 & m2 & m3)[i]),
        tolerance = testthat_tolerance())
    expect_equal(s$indep[s$grp == h],
                 mean(m1[i]) * mean(m2[i]) * mean(m3[i]),
                     tolerance = testthat_tolerance())
  }
})

test_that("flgcmp: the permutation test of sys, by hand", {
  set.seed(14)
  n <- 60
  z <- rnorm(n)
  a <- z + rnorm(n, sd = 0.3)
  b <- z + rnorm(n, sd = 0.3)
  st <- rep(c("s1", "s2"), each = 30)
  r <- flgcmp(a, b, rep(0, n), top = 0.2, strata = st, nperm = 50,
              seed = 3)
  fa <- a >= sort(a, decreasing = TRUE)[12]
  fb <- b >= sort(b, decreasing = TRUE)[12]
  al <- mean(fa & fb)
  sc <- match(st, sort(unique(st)))
  o0 <- order(sc)
  hit <- 0
  for (e in floor(cunif(50, 3) * 2^52)) {
    u <- cunif(2 * n, e)
    pa <- fa
    pb <- fb
    pa[order(sc, u[1:n])] <- fa[o0]
    pb[order(sc, u[n + 1:n])] <- fb[o0]
    hit <- hit + (mean(pa & pb) >= al - 1e-9)
  }
  expect_equal(r$sys$all, al, tolerance = testthat_tolerance())
  expect_equal(r$sys$p, (1 + hit) / 51, tolerance = 1e-15)
  expect_lt(r$sys$p, 0.05)
  expect_equal(r$seed, 3, tolerance = testthat_tolerance())
  expect_error(flgcmp(a, b, rep(0, n), more = cbind(a[-1])),
               "flgcmp: `more` must be numbers, one column per score")
  expect_error(flgcmp(a, b, rep(0, n), nperm = -1),
               "flgcmp: `nperm` must be")
})
