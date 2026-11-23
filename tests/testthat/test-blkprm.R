# Every arrangement of the treated within blocks, enumerated with combn():
# the values of the difference in means (or the block-weighted
# difference) over them.
bp_enum <- function(y, t, b, strat = FALSE) {
  idx <- split(seq_along(y), factor(b, unique(b)))
  cb <- lapply(idx, function(i) {
    k <- sum(t[i])
    if (k == 0L) return(matrix(integer(0), 0L, 1L))
    if (length(i) == 1L || k == length(i)) return(matrix(i, k, 1L))
    utils::combn(i, k)
  })
  g <- expand.grid(lapply(cb, function(m) seq_len(ncol(m))))
  apply(g, 1L, function(r) {
    tt <- integer(length(y))
    for (j in seq_along(cb)) tt[cb[[j]][, r[j]]] <- 1L
    if (!strat) return(mean(y[tt == 1L]) - mean(y[tt == 0L]))
    sum(vapply(idx, function(i) {
      u <- tt[i]
      length(i) / length(y) * (mean(y[i][u == 1L]) - mean(y[i][u == 0L]))
    }, 0))
  })
}

bp_dat <- data.frame(
  y = c(3.1, 0.4, 2.2, 5.0, 1.7, 2.9, 0.8, 4.4, 1.1, 3.6),
  t = c(1, 0, 0, 1, 1, 0, 1, 0, 0, 1),
  b = rep(c("a", "b", "c"), c(4, 4, 2))
)

test_that("blkprm() with exact gives the enumerated permutation p-value", {
  d <- bp_dat
  obs <- mean(d$y[d$t == 1]) - mean(d$y[d$t == 0])
  st <- bp_enum(d$y, d$t, d$b)
  tol <- 1e-9 * (abs(obs) + max(abs(d$y)))
  r <- blkprm(d, "y", "t", "b", exact = TRUE)
  expect_equal(r$est, obs, tolerance = 1e-14)
  expect_identical(r$nperm, 72)
  expect_equal(r$p, mean(abs(st) >= abs(obs) - tol),
               tolerance = 1e-15)
  expect_identical(r$nge, sum(abs(st) >= abs(obs) - tol) + 0)
  expect_equal(sort(r$dist), sort(st), tolerance = 1e-14)
  expect_identical(r$seed, NA_real_)
  g <- blkprm(d, "y", "t", "b", alt = "greater", exact = TRUE)
  expect_equal(g$p, mean(st >= obs - tol),
               tolerance = 1e-15)
  l <- blkprm(d, "y", "t", "b", alt = "less", exact = TRUE)
  expect_equal(l$p, mean(st <= obs + tol),
               tolerance = 1e-15)
})

test_that("blkprm() weights the blocks' differences for stat = 'strat'", {
  d <- bp_dat
  ib <- split(seq_len(10), d$b)
  obs <- sum(vapply(ib, function(i) {
    length(i) / 10 * (mean(d$y[i][d$t[i] == 1]) - mean(d$y[i][d$t[i] == 0]))
  }, 0))
  st <- bp_enum(d$y, d$t, d$b, strat = TRUE)
  tol <- 1e-9 * (abs(obs) + max(abs(d$y)))
  r <- blkprm(d, "y", "t", "b", stat = "strat", exact = TRUE)
  expect_equal(r$est, obs, tolerance = 1e-14)
  expect_equal(r$p, mean(abs(st) >= abs(obs) - tol),
               tolerance = 1e-15)
  expect_equal(sort(r$dist), sort(st), tolerance = 1e-14)
})

test_that("blkprm()'s drawn arrangements agree with the enumeration", {
  d <- bp_dat
  ex <- blkprm(d, "y", "t", "b", exact = TRUE)$p
  r <- blkprm(d, "y", "t", "b", nperm = 20000, seed = 9)
  expect_identical(r$nperm, 20000)
  expect_identical(r$p, (1 + r$nge) / 20001)
  expect_lt(abs(r$p - ex), 4 * sqrt(ex * (1 - ex) / 20000) + 1e-3)
  # a drawn arrangement keeps every block's treated count, so the
  # permuted values are among the enumerated ones
  st <- bp_enum(d$y, d$t, d$b)
  near <- vapply(r$dist[1:200], function(v) min(abs(st - v)), 0)
  expect_lt(max(near), 1e-12)
  expect_identical(blkprm(d, "y", "t", "b", nperm = 100, seed = 9)$dist,
                   r$dist[1:100])
  set.seed(3)
  a <- blkprm(d, "y", "t", "b", nperm = 50)
  expect_identical(blkprm(d, "y", "t", "b", nperm = 50, seed = a$seed), a)
  out <- utils::capture.output(v <- print(r))
  expect_match(out, "^blkprm: difference in means ")
  expect_match(out, "\\(two.sided, 20000 arrangements within 3 blocks\\)$")
  expect_identical(v, r)
})

test_that("blkprm() refuses what the test cannot use", {
  d <- bp_dat
  expect_error(blkprm(d, "y", "y", "b", exact = TRUE),
               "blkprm: column `y` must hold 0 or 1.", fixed = TRUE)
  d1 <- transform(d, t = 1)
  expect_error(blkprm(d1, "y", "t", "b", exact = TRUE),
               "blkprm: column `t` must hold treated and control units.",
               fixed = TRUE)
  d2 <- d
  d2$t[9:10] <- c(1, 1)
  expect_error(blkprm(d2, "y", "t", "b", stat = "strat", exact = TRUE),
               paste("blkprm: with `stat = \"strat\"` every block needs",
                     "treated and control units."), fixed = TRUE)
  big <- data.frame(y = seq_len(40), t = rep(0:1, 20), b = 1)
  expect_error(blkprm(big, "y", "t", "b", exact = TRUE),
               paste("blkprm: `exact` enumerates at most 1000000",
                     "arrangements; these blocks have 137846528820."),
               fixed = TRUE)
  expect_error(blkprm(d, "y", "t", "b", nperm = 0, seed = 1),
               "blkprm: `nperm` must be between 1 and 1e+07.", fixed = TRUE)
  expect_error(blkprm(d, "y", "t", "b", stat = "mean"),
               paste("blkprm: `stat` must be one of \"diff\", \"strat\",",
                     "\"rank\", not \"mean\"."), fixed = TRUE)
  expect_error(blkprm(d, "y", "t", "b", exact = NA),
               "blkprm: `exact` must be TRUE or FALSE.", fixed = TRUE)
})

# The interval of rndtst() written out for a linear statistic: the ends
# are order statistics of (A - T) / (B - 1) over the arrangements other
# than the observed one, A the statistic of y and B that of t.
bp_ci <- function(y, t, b, strat, alt, level) {
  a <- bp_enum(y, t, b, strat)
  bb <- bp_enum(t, t, b, strat)
  t0 <- if (strat) a[[which.max(bb)]] else mean(y[t == 1]) - mean(y[t == 0])
  same <- bb > 1 - 1e-12
  al <- if (alt == "two.sided") (1 - level) / 2 else 1 - level
  d <- sort((a[!same] - t0) / (bb[!same] - 1))
  j <- floor(al * length(a) - sum(same)) + 1
  c(if (alt == "less") -Inf else d[[j]],
    if (alt == "greater") Inf else d[[length(d) + 1L - j]])
}

bp_one <- data.frame(y = c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6),
                     t = rep(1:0, each = 5), b = 1)
bp_three <- data.frame(
  y = c(3.1, 0.4, 2.2, 5, 1.7, 2.9, 0.8, 4.4, 2.5, 3.3, 1.2, 0.6, 2.2),
  t = c(1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0),
  b = rep(c("a", "b", "c"), c(4, 4, 5))
)

test_that("blkprm() inverts the test into an interval", {
  for (alt in c("two.sided", "greater", "less")) {
    for (s in c("diff", "strat")) {
      d <- bp_three
      r <- blkprm(d, "y", "t", "b", stat = s, alt = alt, exact = TRUE,
                  ci = TRUE)
      expect_equal(unname(r$ci),
                   bp_ci(d$y, d$t, d$b, s == "strat", alt, 0.95),
                   tolerance = 1e-12)
    }
  }
  # ten units, five treated: the interval and p-values of rndtst()'s
  # example (its own R code gives hi 9.5 and p 0.031746)
  o <- blkprm(bp_one, "y", "t", "b", exact = TRUE, ci = TRUE)
  expect_equal(unname(o$ci), c(1, 9.5), tolerance = 1e-12)
  expect_equal(unname(o$pone), c(4, 250) / 252, tolerance = 1e-15)
  expect_identical(o$level, 0.95)
  expect_equal(min(1, 2 * min(o$pone)), 0.031746031746031744,
               tolerance = 1e-15)
  expect_output(print(o), "constant effect, 95% interval: 1 to 9.5")
})

test_that("blkprm() tests in aligned ranks", {
  # one block: the Wilcoxon rank-sum test
  y <- bp_one$y
  r <- blkprm(bp_one, "y", "t", "b", stat = "rank", exact = TRUE, ci = TRUE)
  rk <- rank(y)
  expect_equal(r$est, mean(rk[1:5]) - mean(rk[6:10]), tolerance = 1e-14)
  expect_equal(r$pone[["greater"]],
               stats::wilcox.test(y[1:5], y[6:10], alternative = "greater",
                                  exact = TRUE)$p.value, tolerance = 1e-14)
  # blocks: the ranks of y less its block's mean, the strat weighting
  d <- bp_three
  k <- blkprm(d, "y", "t", "b", stat = "rank", exact = TRUE, ci = TRUE)
  v <- rank(d$y - ave(d$y, d$b))
  expect_equal(k$est, sum(vapply(split(seq_along(v), d$b), function(i) {
    length(i) / 13 * (mean(v[i][d$t[i] == 1]) - mean(v[i][d$t[i] == 0]))
  }, 0)), tolerance = 1e-14)
  st <- bp_enum(v, d$t, d$b, TRUE)
  tol <- 1e-9 * (abs(k$est) + max(v))
  expect_equal(k$p, mean(abs(st) >= abs(k$est) - tol), tolerance = 1e-15)
  # the ends by bisection, as rndtst()'s R code finds them (wt-trl
  # .trlcir: agreement to 1.8e-15 in a standalone run of the kernel)
  expect_equal(unname(k$ci), c(-2.7000000000000002, 1.3000000000000003),
               tolerance = 1e-12)
  expect_equal(unname(k$pone), c(251, 111) / 360, tolerance = 1e-15)
  expect_output(print(k), "aligned-rank statistic")
})

test_that("blkprm() returns the arrangements behind dist", {
  d <- bp_three
  for (ex in c(TRUE, FALSE)) {
    r <- blkprm(d, "y", "t", "b", exact = ex, nperm = 200, seed = 5,
                ci = TRUE)
    expect_identical(dim(r$z), c(13L, as.integer(r$nperm)))
    expect_true(is.logical(r$z))
    a <- apply(r$z, 2L, function(z) mean(d$y[z]) - mean(d$y[!z]))
    expect_equal(r$dist, a, tolerance = 1e-12)
    # each block keeps its treated count
    expect_true(all(rowsum(r$z + 0, d$b) == rowsum(d$t, d$b)[, 1L]))
  }
  # the default result is as before
  n <- blkprm(d, "y", "t", "b", exact = TRUE)
  expect_named(n, c("est", "p", "nperm", "nge", "nblock", "stat", "alt",
                    "exact", "dist", "seed"))
  expect_identical(blkprm(d, "y", "t", "b", exact = TRUE, ci = FALSE), n)
  w <- blkprm(d, "y", "t", "b", exact = TRUE, ci = TRUE)
  expect_identical(unclass(w)[names(n)], unclass(n)[names(n)])
})

test_that("blkprm() agrees with rndtst() on an enumerated design", {
  skip_if_not(exists("rndtst", envir = asNamespace("crimlab")),
              "rndtst() is not in this build")
  d <- bp_three
  for (s in c("diff", "rank")) {
    a <- rndtst(d$y, d$t, d$b, stat = s, nperm = 1000)
    b <- blkprm(d, "y", "t", "b", stat = if (s == "diff") "strat" else s,
                exact = TRUE, ci = TRUE)
    expect_equal(c(a$tab$lo, a$tab$hi), unname(b$ci), tolerance = 1e-12)
    expect_equal(a$tab$p, min(1, 2 * min(b$pone)), tolerance = 1e-12)
  }
})

test_that("blkprm() refuses an interval it cannot keep", {
  d <- bp_three
  expect_error(blkprm(d[-c(1, 3), ], "y", "t", "b", stat = "rank"),
               paste("blkprm: with `stat = \"rank\"` every block needs",
                     "treated and control units."), fixed = TRUE)
  expect_error(blkprm(d, "y", "t", "b", nperm = 1e6, ci = TRUE),
               paste("blkprm: with `ci = TRUE` the units times the",
                     "arrangements must be at most 10000000."), fixed = TRUE)
  expect_error(blkprm(d, "y", "t", "b", ci = TRUE, level = 1),
               "blkprm: `level`", fixed = TRUE)
  expect_error(blkprm(d, "y", "t", "b", ci = NA), "blkprm: `ci`",
               fixed = TRUE)
})
