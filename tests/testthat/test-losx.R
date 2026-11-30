# lossim(), losjnt(): Rabinowitz (1976), Tables 2-4, Figures 5, 7-13;
# losgeo() label geometry (Figures 1-3).

sp <- function(a, b) cor(rank(a), rank(b))
lw <- function(M) M[lower.tri(M)]

test_that("lossim: the design's shape and the methods from the definitions", {
  s <- lossim(nind = 200, nobj = 8, seed = 3)
  expect_output(print(s))
  expect_s3_class(s, "lossim")
  expect_equal(dim(s$tab), c(12L, 7L), tolerance = testthat_tolerance())
  expect_identical(s$cond[c(1, 4, 7, 12)], c("Overlapping", "LN Overlapping",
                                         "Overlapping + E",
                                         "LN Stretched + E"))
  expect_true(all(abs(s$tab) <= 1))
  R <- s$R1
  expect_true(all(R %in% 1:9))
  Tr <- as.matrix(dist(s$O))
  # sums of squared differences and 1 - Pearson r, from their definitions
  S <- as.matrix(dist(t(R)))^2
  P <- 1 - cor(R)
  expect_equal(s$tab[1, "ssd_rho"], sp(lw(S), lw(Tr)), tolerance = 1e-12)
  expect_equal(s$tab[1, "cor_rho"], sp(lw(P), lw(Tr)), tolerance = 1e-12)
  l <- losord(R, rev = FALSE)
  expect_equal(s$tab[1, "los_rho"], sp(lw(l$diss), lw(Tr)), tolerance = 1e-12)
  expect_equal(s$tab[1, "dsrho"], l$rho, tolerance = 1e-12)
  m <- nmdsf(l$diss)
  expect_equal(s$tab[1, "los_det"],
               cor(lw(as.matrix(dist(m$coords))), lw(Tr))^2, tolerance = 1e-10)
})

test_that("lossim: coding to nine points at the paper's cut points", {
  s <- lossim(nind = 300, nobj = 6, seed = 5)
  expect_equal(sort(unique(as.vector(s$R1))), 1:9,
      tolerance = testthat_tolerance())
})

test_that("lossim: line of sight orders error-free pairs best (Table 2)", {
  s <- lossim(nind = 400, nobj = 10, seed = 11)
  # his error-free rows: line of sight above the Pearson ordering
  expect_true(all(s$tab[1:6, "los_rho"] > s$tab[1:6, "cor_rho"]))
  expect_gt(mean(s$tab[1:6, "los_rho"]), mean(s$tab[1:6, "ssd_rho"]))
})

test_that("lossim: Figure 5 ellipses hold probability one half", {
  s <- lossim(nind = 30, nobj = 4)
  e <- s$ell
  i <- e$panel == 3 & e$who == 0
  expect_equal(unique(round((e$x[i] / 2)^2 + e$y[i]^2, 12)),
               round(2 * log(2), 12), tolerance = testthat_tolerance())
  expect_equal(pchisq(2 * log(2), 2), 0.5)
  expect_equal(range(e$x[e$panel == 2 & e$who == 1]),
               1.5 + c(-1, 1) * sqrt(2 * log(2)), tolerance = 1e-3)
  expect_silent(plot(s))
  expect_error(lossim(nobj = 2), "nobj")
})

jdat <- function(n = 120, seed = 7) {
  set.seed(seed)
  C <- cbind(cos(1:6), sin(1:6)) * 2
  V <- matrix(rnorm(2 * n), n)
  D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
  R <- round(100 - 25 * D + matrix(rnorm(6 * n, 0, 5), n))
  vote <- apply(D[, 1:3] + matrix(rnorm(3 * n, 0, 0.3), n), 1, which.min)
  list(C = C, V = V, R = R, vote = vote, grp = 1 + (V[, 1] > 0))
}

test_that("losjnt: the chain is losord, nmdsf and the external unfolding", {
  d <- jdat()
  j <- losjnt(d$R)
  expect_silent(print(j))
  l <- losord(d$R, rev = TRUE)
  C <- nmdsf(l$diss)$coords
  expect_equal(j$C, C, tolerance = 1e-10)
  expect_equal(j$rho, l$rho, tolerance = testthat_tolerance())
  u <- smunf(max(d$R) - d$R, xs = C, type = "ordinal", cond = "row")
  expect_equal(j$X, u$xr, tolerance = 1e-10)
})

test_that("losjnt: regions are the power-diagram rule, beating bisectors", {
  d <- jdat()
  j <- losjnt(d$R, C = d$C, X = d$V, vote = d$vote)
  K <- j$cand
  expect_equal(K, 1:3, tolerance = testthat_tolerance())
  f <- vapply(seq_along(K), function(h) {
    rowSums((d$V - matrix(d$C[K[h], ], nrow(d$V), 2, byrow = TRUE))^2) -
      j$off[h]
  }, FUN.VALUE = numeric(nrow(d$V)))
  pr <- K[apply(f, 1, which.min)]
  expect_equal(j$pred, pr, tolerance = testthat_tolerance())
  expect_equal(j$pcor, mean(pr == d$vote), tolerance = testthat_tolerance())
  f0 <- vapply(K, function(k) {
    rowSums((d$V - matrix(d$C[k, ], nrow(d$V), 2, byrow = TRUE))^2)
  }, FUN.VALUE = numeric(nrow(d$V)))
  expect_gte(j$pcor, mean(K[apply(f0, 1, which.min)] == d$vote))
  expect_equal(j$off[1], 0, tolerance = testthat_tolerance())
  # each boundary point has equal power for its two objects
  s <- j$seg
  for (r in seq_len(nrow(s))) {
    for (e in list(s[r, 1:2], s[r, 3:4])) {
      pw <- colSums((t(d$C[s[r, 5:6], ]) - e)^2) - j$off[match(s[r, 5:6], K)]
      expect_equal(pw[1], pw[2], tolerance = 1e-8)
    }
  }
})

test_that("losjnt: group means and correlations (Table 4) by hand", {
  d <- jdat()
  j <- losjnt(d$R, C = d$C, X = d$V, grp = c("left", "right")[d$grp])
  g <- j$groups
  expect_identical(g$label, c("Population", "left", "right"))
  expect_equal(g$n, c(120, sum(d$grp == 1), sum(d$grp == 2)),
      tolerance = testthat_tolerance())
  for (k in 1:3) {
    i <- if (k == 1) TRUE else d$grp == k - 1
    xm <- colMeans(d$V[i, , drop = FALSE])
    r <- cor(colMeans(d$R[i, , drop = FALSE]),
             -sqrt(colSums((t(d$C) - xm)^2)))
    expect_equal(g$x[k, ], xm, tolerance = 1e-12)
    expect_equal(g$r[k], r, tolerance = 1e-12)
    expect_equal(g$r2[k], r^2, tolerance = 1e-12)
  }
  expect_equal(g$pct[1], 100, tolerance = testthat_tolerance())
  expect_gt(g$r[1], 0.9)
  expect_output(print(j), "Population")
})

test_that("losjnt: plots and refusals", {
  d <- jdat(60)
  j <- losjnt(d$R, C = d$C, X = d$V, vote = d$vote, grp = d$grp)
  expect_silent(plot(j, which = "config"))
  expect_silent(plot(j, which = "joint", sub = 2))
  expect_silent(plot(j, which = "groups"))
  expect_error(losjnt(d$R, vote = rep(9, 60)), "vote")
  expect_error(losjnt(d$R, vote = rep(1, 60)), "two objects")
  expect_error(losjnt(d$R[, 1:2]), "3 columns")
})

