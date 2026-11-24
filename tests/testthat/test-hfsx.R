# Extensions of the forensic functions after the Handbook of Forensic
# Statistics (Banks, Kafadar, Kaye and Tackett 2021): expected values
# from the formulas written out here, not from the functions.

# the sampling formula (Weir 2021, eq. 12.3): the chance of an ordered
# sequence of alleles, freq the allele frequencies by label
sfp <- function(seq, freq, th) {
  pr <- 1
  for (i in seq_along(seq)) {
    nu <- sum(seq[seq_len(i - 1L)] == seq[i])
    pr <- pr * (nu * th + (1 - th) * freq[[seq[i]]]) / (1 + (i - 2) * th)
  }
  pr
}

test_that("gtmp(rel =) is the match probability with a relative", {
  fr <- c(u = 0.1, v = 0.2)
  for (th in c(0, 0.01, 0.03)) {
    for (k in list(c(0.25, 0.5, 0.25), c(0.5, 0.5, 0), c(0, 1, 0),
                   c(0.375, 0.5, 0.125))) {
      # Weir (2021, sec. 12.2.2.1): Pr(uu, uu) and Pr(uv, uv) over the
      # genotype of the person
      hh <- (k[1] * sfp(c("u", "u", "u", "u"), fr, th) +
               k[2] * sfp(c("u", "u", "u"), fr, th) +
               k[3] * sfp(c("u", "u"), fr, th)) / sfp(c("u", "u"), fr, th)
      he <- (4 * k[1] * sfp(c("u", "u", "v", "v"), fr, th) +
               k[2] * (sfp(c("u", "u", "v"), fr, th) +
                         sfp(c("u", "v", "v"), fr, th)) +
               2 * k[3] * sfp(c("u", "v"), fr, th)) /
        (2 * sfp(c("u", "v"), fr, th))
      r <- gtmp(p = c(0.1, 0.1), q = c(0.2, NA), hom = c(FALSE, TRUE),
                theta = th, rel = k)
      expect_equal(r$locus$mp, c(he, hh), tolerance = 1e-13)
      expect_equal(r$log10mp, log10(he) + log10(hh), tolerance = 1e-13)
      expect_equal(r$log10lr, -r$log10mp)
    }
  }
  # worked values: p = 0.1 homozygote, full sibling (Weir 2021, 12.2.2:
  # LR 4 / (1 + p)^2 at theta 0)
  expect_equal(gtmp(0.1, hom = TRUE, rel = "sibling")$locus$mp, 0.3025,
               tolerance = 1e-15)
  expect_equal(10^gtmp(0.1, hom = TRUE, rel = "sibling")$log10lr,
               4 / 1.1^2, tolerance = 1e-14)
  # theta 0.03 by hand, the three terms of k0, k1 and k2
  expect_equal(gtmp(0.1, hom = TRUE, theta = 0.03, rel = "sibling")$locus$mp,
               0.25 * 0.157 * 0.187 / (1.03 * 1.06) + 0.5 * 0.157 / 1.03 +
                 0.25, tolerance = 1e-14)
  # unrelated: the plain values
  a <- gtmp(c(L1 = 0.1, L2 = 0.3), c(0.2, 0.4), theta = 0.02)
  expect_identical(gtmp(c(L1 = 0.1, L2 = 0.3), c(0.2, 0.4), theta = 0.02,
                        rel = c(1, 0, 0)), a)
  # identical twins: a match is certain
  expect_equal(gtmp(0.1, 0.2, theta = 0.02, rel = c(0, 0, 1))$locus$mp, 1)
  # the relationship of kinidx(): 1 / KI of a match against the relative
  ki <- kinidx(c(12, 14), c(12, 14), c(0.1, 0.2), rel = "half")$locus$idx
  m0 <- gtmp(0.1, 0.2)$locus$mp
  expect_equal(gtmp(0.1, 0.2, rel = "half")$locus$mp, ki * m0,
               tolerance = 1e-14)
  expect_error(gtmp(0.1, 0.2, rel = "aunt"), "`rel` must be one of")
  expect_error(gtmp(0.1, 0.2, rel = c(0.5, 0.6, 0)), "`rel` must be one of")
})

test_that("gtmp(f =) is the genotype probability with inbreeding", {
  r <- gtmp(c(a = 0.1, b = 0.2), c(0.3, NA), hom = c(FALSE, TRUE), f = 0.05)
  # Weir (2021, eq. 12.1)
  expect_equal(r$locus$mp, c(2 * 0.1 * 0.3 * 0.95, 0.04 + 0.05 * 0.2 * 0.8),
               tolerance = 1e-15)
  expect_equal(r$log10mp, log10(0.057) + log10(0.048), tolerance = 1e-14)
  expect_identical(gtmp(0.1, 0.3, f = 0), gtmp(0.1, 0.3))
  expect_equal(gtmp(0.2, hom = TRUE, f = 1)$locus$mp, 0.2)
  expect_equal(gtmp(0.2, 0.3, f = 1)$locus$mp, 0)
  expect_error(gtmp(0.1, 0.3, f = 0.1, theta = 0.01),
               "`f` applies only with `theta = 0` and no `rel`")
  expect_error(gtmp(0.1, 0.3, f = 0.1, rel = "sibling"),
               "`f` applies only with")
  expect_error(gtmp(0.1, 0.3, f = 1.5), "`f` must be one number from 0 to 1")
  expect_error(gtmp(0.1, 0.3, f = NA), "`f` must be one number from 0 to 1")
})

test_that("gtmp(w =) mixes subpopulations over the whole profile", {
  p <- cbind(c(0.1, 0.2, 0.05), c(0.3, 0.1, 0.2))
  q <- cbind(c(0.2, NA, 0.1), c(0.1, NA, 0.3))
  hom <- c(FALSE, TRUE, FALSE)
  w <- c(x = 0.7, y = 0.3)
  # Dawid and Mortera (2021, sec. 8.7.2): one subpopulation for all loci
  ps <- c(2 * 0.1 * 0.2 * 0.2^2 * 2 * 0.05 * 0.1,
          2 * 0.3 * 0.1 * 0.1^2 * 2 * 0.2 * 0.3)
  r <- gtmp(p, q, hom = hom, w = w)
  expect_equal(r$log10mp, log10(sum(w * ps)), tolerance = 1e-14)
  expect_equal(r$log10lr, -log10(sum(w * ps)), tolerance = 1e-14)
  expect_equal(r$sub$log10mp, log10(ps), tolerance = 1e-14)
  expect_equal(r$sub$post, w * ps / sum(w * ps), tolerance = 1e-14,
               ignore_attr = TRUE)
  expect_identical(r$sub$sub, c("x", "y"))
  expect_equal(r$locus$mp, c(0.7 * 0.04 + 0.3 * 0.06, 0.7 * 0.04 +
                               0.3 * 0.01, 0.7 * 0.01 + 0.3 * 0.12),
               tolerance = 1e-14)
  # not the product rule on averaged frequencies
  pa <- drop(p %*% w)
  qa <- drop(q %*% w)
  expect_gt(abs(r$log10mp - gtmp(pa, qa, hom = hom)$log10mp), 0.01)
  # one subpopulation: the plain value; with f, per subpopulation
  r1 <- gtmp(p[, 1, drop = FALSE], q[, 1, drop = FALSE], hom = hom, w = 1)
  expect_equal(r1$log10mp, gtmp(p[, 1], q[, 1], hom = hom)$log10mp)
  rf <- gtmp(p, q, hom = hom, w = w, f = 0.1)
  pf <- c(gtmp(p[, 1], q[, 1], hom = hom, f = 0.1)$log10mp,
          gtmp(p[, 2], q[, 2], hom = hom, f = 0.1)$log10mp)
  expect_equal(rf$log10mp, log10(sum(w * 10^pf)), tolerance = 1e-14)
  # row names name the loci; row order does not matter
  rownames(p) <- rownames(q) <- c("D3", "vWA", "FGA")
  ro <- c(3, 1, 2)
  a <- gtmp(p, q, hom = hom, w = w)
  b <- gtmp(p[ro, ], q[ro, ], hom = hom[ro], w = w)
  expect_identical(a$locus$locus, c("D3", "vWA", "FGA"))
  expect_equal(b$log10mp, a$log10mp, tolerance = 1e-14)
  expect_error(gtmp(p, q, hom = hom, w = c(0.5, 0.4)),
               "`w` must be positive weights that sum to 1")
  expect_error(gtmp(p, q, hom = hom, w = c(1.5, -0.5)), "`w` must be")
  expect_error(gtmp(p, q, hom = hom, w = w, theta = 0.01),
               "`w` applies only with `theta = 0` and no `rel`")
  expect_error(gtmp(p, q, hom = hom, w = w, rel = "sibling"),
               "`w` applies only with")
  expect_error(gtmp(p, q, hom = hom, w = c(0.2, 0.3, 0.5)),
               "`p` must be a numeric matrix with one column per")
  expect_error(gtmp(p, q[1:2, ], hom = hom, w = w),
               "`q` must be NULL or a matrix of the shape of `p`")
})
