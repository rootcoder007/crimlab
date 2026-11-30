# The formulas of the ncpost() and ncntst() help pages, computed by brute
# force: P_x(U) as the probability that 2x alleles drawn from the
# population are all in E and cover U.

pxbf <- function(e, f, u, x) {
  if (x == 0) return(as.numeric(length(u) == 0))
  g <- as.matrix(expand.grid(rep(list(seq_along(e)), 2 * x)))
  pr <- apply(g, 1, function(r) prod(f[r]))
  cov <- apply(g, 1, function(r) all(u %in% e[r]))
  sum(pr[cov])
}

mx <- data.frame(locus = rep(c("A", "B"), c(3, 3)),
                 allele = c("a", "b", "c", "p", "q", "r"))
fq <- data.frame(locus = rep(c("A", "B"), c(4, 4)),
                 allele = c("a", "b", "c", "d", "p", "q", "r", "s"),
                 freq = c(0.2, 0.3, 0.1, 0.4, 0.25, 0.15, 0.3, 0.3))
rf <- data.frame(id = rep(c("V", "S"), each = 2), locus = c("A", "B"),
                 a1 = c("a", "p", "b", "q"), a2 = c("a", "q", "c", "r"))

test_that("ncpost() is the normalised product of P_x(U_l)", {
  r <- ncpost(mx, fq, rf, known = "V", xmax = 3)
  fa <- c(a = 0.2, b = 0.3, c = 0.1)
  fb <- c(p = 0.25, q = 0.15, r = 0.3)
  lik <- vapply(0:3, function(x) {
    pxbf(names(fa), fa, c("b", "c"), x) * pxbf(names(fb), fb, "r", x)
  }, FUN.VALUE = 0)
  expect_equal(r$log10lik, log10(lik), tolerance = 1e-12)
  expect_equal(r$post, lik / sum(lik), tolerance = 1e-12)
  pr <- c(1, 2, 3, 4)
  r2 <- ncpost(mx, fq, rf, known = "V", xmax = 3, prior = pr)
  expect_equal(r2$post, pr * lik / sum(pr * lik), tolerance = 1e-12)
})

test_that("ncntst() exact tail is the sum over genotypes of its help", {
  fa <- c(a = 0.2, b = 0.3, c = 0.1)
  fb <- c(p = 0.25, q = 0.15, r = 0.3)
  ka <- list("a", c("p", "q"))
  fs <- list(fa, fb)
  lrl <- function(l, g, xp, xd) {
    e <- names(fs[[l]])
    if (!all(c(ka[[l]], g) %in% e)) return(0)
    pxbf(e, fs[[l]], setdiff(e, c(ka[[l]], g)), xp) /
      pxbf(e, fs[[l]], setdiff(e, ka[[l]]), xd)
  }
  gl <- function(l) {
    e <- names(fs[[l]])
    gg <- expand.grid(i = 1:3, j = 1:3)
    gg <- gg[gg$i <= gg$j, ]
    data.frame(v = mapply(function(i, j) lrl(l, e[c(i, j)], 1, 2),
                          gg$i, gg$j),
               p = ifelse(gg$i == gg$j, fs[[l]][gg$i]^2,
                          2 * fs[[l]][gg$i] * fs[[l]][gg$j]))
  }
  g1 <- gl(1)
  g2 <- gl(2)
  lpoi <- lrl(1, c("b", "c"), 1, 2) * lrl(2, c("q", "r"), 1, 2)
  v <- outer(g1$v, g2$v)
  p <- outer(g1$p, g2$p)
  r <- ncntst(mx, fq, rf, poi = "S", known = "V", xp = 1, xd = 2)
  expect_equal(r$lr, lpoi, tolerance = 1e-12)
  expect_equal(r$p, sum(p[v >= lpoi * (1 - 1e-9)]), tolerance = 1e-12)
  expect_equal(r$mean, sum(g1$v * g1$p) * sum(g2$v * g2$p),
               tolerance = 1e-12)
  expect_equal(r$bound, min(1, 1 / lpoi), tolerance = testthat_tolerance())
  # simulation: share of draws and the Clopper-Pearson interval
  s <- ncntst(mx, fq, rf, poi = "S", known = "V", xp = 1, xd = 2,
              nsim = 500, seed = 3, emax = 1)
  k <- round(s$p * 500)
  expect_equal(s$lo, qbeta(0.025, k, 500 - k + 1), tolerance = 1e-12)
  expect_equal(s$hi, qbeta(0.975, k + 1, 500 - k), tolerance = 1e-12)
})
