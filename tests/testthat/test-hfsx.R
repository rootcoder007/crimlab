# Extensions of the forensic functions after the Handbook of Forensic
# Statistics (Banks, Kafadar, Kaye and Tackett 2020): expected values
# from the formulas written out here, not from the functions.

# the sampling formula (Weir 2020, eq. 12.3): the chance of an ordered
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
      # Weir (2020, sec. 12.2.2.1): Pr(uu, uu) and Pr(uv, uv) over the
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
      expect_equal(r$log10lr, -r$log10mp, tolerance = testthat_tolerance())
    }
  }
  # worked values: p = 0.1 homozygote, full sibling (Weir 2020, 12.2.2:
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
  expect_equal(gtmp(0.1, 0.2, theta = 0.02, rel = c(0, 0, 1))$locus$mp, 1,
      tolerance = testthat_tolerance())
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
  # Weir (2020, eq. 12.1)
  expect_equal(r$locus$mp, c(2 * 0.1 * 0.3 * 0.95, 0.04 + 0.05 * 0.2 * 0.8),
               tolerance = 1e-15)
  expect_equal(r$log10mp, log10(0.057) + log10(0.048), tolerance = 1e-14)
  expect_identical(gtmp(0.1, 0.3, f = 0), gtmp(0.1, 0.3))
  expect_equal(gtmp(0.2, hom = TRUE, f = 1)$locus$mp, 0.2)
  expect_equal(gtmp(0.2, 0.3, f = 1)$locus$mp, 0,
      tolerance = testthat_tolerance())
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
  # Dawid and Mortera (2020, sec. 8.7.2): one subpopulation for all loci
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
  expect_equal(r1$log10mp, gtmp(p[, 1], q[, 1], hom = hom)$log10mp,
      tolerance = testthat_tolerance())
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

# the joint chance of two unordered genotypes under IBD probabilities k
# by enumeration of ordered genotypes and the sampling formula
kjoint <- function(g1, g2, k, freq, th) {
  ord <- function(g) unique(list(g, rev(g)))
  tot <- 0
  for (x in ord(g1)) {
    for (y in ord(g2)) {
      p0 <- sfp(c(x, y), freq, th)
      p1 <- 0
      for (i in 1:2) {
        for (j in 1:2) {
          if (y[j] == x[i]) p1 <- p1 + 0.25 * sfp(c(x, y[3 - j]), freq, th)
        }
      }
      p2 <- (0.5 * all(y == x) + 0.5 * all(y == rev(x))) * sfp(x, freq, th)
      tot <- tot + k[1] * p0 + k[2] * p1 + k[3] * p2
    }
  }
  tot
}

test_that("kinidx(theta =) follows the sampling formula", {
  fr <- c("10" = 0.15, "12" = 0.1, "14" = 0.2, "15" = 0.25, "16" = 0.05)
  gs <- list(c("12", "14"), c("12", "12"), c("14", "12"), c("12", "15"),
             c("15", "16"), c("14", "14"), c("16", "16"), c("10", "12"))
  ks <- list(parent = c(0, 1, 0), sibling = c(0.25, 0.5, 0.25),
             half = c(0.5, 0.5, 0), cousin = c(0.75, 0.25, 0))
  for (th in c(0.01, 0.05)) {
    for (g1 in gs[1:3]) {
      for (g2 in gs) {
        for (rl in names(ks)) {
          ki <- kjoint(g1, g2, ks[[rl]], fr, th) /
            kjoint(g1, g2, c(1, 0, 0), fr, th)
          r <- kinidx(as.numeric(g1), as.numeric(g2), unname(fr[g1]),
                      rel = rl, theta = th)
          expect_equal(r$locus$idx, ki, tolerance = 1e-12,
                       label = paste(g1, g2, rl, th, collapse = " "))
        }
      }
    }
  }
  # worked value: half siblings uv, uw, p_u 0.1, theta 0.03, by hand
  r <- kinidx(c(12, 14), c(12, 15), c(0.1, 0.2), rel = "half", theta = 0.03)
  expect_equal(r$locus$idx, 0.5 + 0.5 * 1.06 / (4 * 0.127),
               tolerance = 1e-14)
  expect_equal(r$locus$idx, 1.5433, tolerance = 1e-4)
  expect_equal(r$log10idx, log10(r$locus$idx), tolerance = testthat_tolerance())
  expect_equal(r$post, r$locus$idx / (1 + r$locus$idx), tolerance = 1e-14)
  # theta 0 is the index without coancestry; names of loci kept
  g1 <- rbind(L1 = c(12, 14), L2 = c(8, 8))
  g2 <- rbind(L2 = c(8, 9), L1 = c(14, 15))
  fq <- rbind(L1 = c(0.1, 0.2), L2 = c(0.3, 0.3))
  expect_identical(kinidx(g1, g2, fq, "sibling", theta = 0),
                   kinidx(g1, g2, fq, "sibling"))
  a <- kinidx(g1, g2, fq, "sibling", theta = 0.02)
  expect_identical(a$locus$locus, c("L1", "L2"))
  expect_equal(a$log10idx, sum(log10(a$locus$idx)),
      tolerance = testthat_tolerance())
  # a larger theta moves the index of a shared rare allele towards 1
  i <- vapply(c(0, 0.01, 0.05, 0.2), function(t) {
    kinidx(c(12, 14), c(12, 15), c(0.1, 0.2), rel = "half", theta = t)$
      locus$idx
  }, 0)
  expect_true(all(diff(i) < 0))
  expect_error(kinidx(c(12, 14), c(12, 14), c(0.1, 0.2), theta = 1),
               "`theta` must be one number from 0 up to, not including, 1")
  expect_error(kinidx(c(12, 14), c(12, 14), c(0.1, 0.2), theta = -0.1),
               "`theta` must be one number")
  expect_error(kinidx(c(12, 14), c(12, 14), c(0.1, 0.2), theta = c(0, 0)),
               "`theta` must be one number")
})

test_that("patidx(theta =) reproduces Table 12.4 of Weir (2020)", {
  pu <- 0.1
  pv <- 0.2
  pw <- 0.3
  fr <- c(u = pu, v = pv, w = pw, x = 0.05)
  th <- 0.03
  # the denominator by the sampling formula, conditional on the four
  # alleles of the mother and the alleged father
  pi2 <- function(m, ch, af) {
    s <- c(m, af)
    den <- 0
    for (g in m) {
      if (g %in% ch) {
        y <- if (ch[1] == g) ch[2] else ch[1]
        den <- den + 0.5 * sfp(c(s, y), fr, th) / sfp(s, fr, th)
      }
    }
    num <- 0
    for (g in m) {
      for (h in af) num <- num + 0.25 * identical(sort(c(g, h)), sort(ch))
    }
    num / den
  }
  tab <- list(
    list(c("u", "u"), c("u", "u"), c("u", "u"),
         (1 + 3 * th) / (4 * th + (1 - th) * pu)),
    list(c("u", "u"), c("u", "u"), c("u", "v"),
         (1 + 3 * th) / (2 * (3 * th + (1 - th) * pu))),
    list(c("u", "u"), c("u", "v"), c("v", "v"),
         (1 + 3 * th) / (2 * th + (1 - th) * pv)),
    list(c("u", "u"), c("u", "v"), c("u", "v"),
         (1 + 3 * th) / (2 * (th + (1 - th) * pv))),
    list(c("u", "u"), c("u", "v"), c("v", "w"),
         (1 + 3 * th) / (2 * (th + (1 - th) * pv))),
    list(c("u", "v"), c("u", "u"), c("u", "u"),
         (1 + 3 * th) / (3 * th + (1 - th) * pu)),
    # printed with pi_v; pi_u by the derivation (1 / (2 p_u) at theta 0)
    list(c("u", "v"), c("u", "u"), c("u", "v"),
         (1 + 3 * th) / (2 * (2 * th + (1 - th) * pu))),
    list(c("u", "v"), c("u", "w"), c("w", "w"),
         (1 + 3 * th) / (2 * th + (1 - th) * pw)),
    list(c("u", "v"), c("u", "w"), c("u", "w"),
         (1 + 3 * th) / (2 * (th + (1 - th) * pw))),
    list(c("u", "v"), c("u", "w"), c("w", "x"),
         (1 + 3 * th) / (2 * (th + (1 - th) * pw))))
  for (r in tab) {
    m <- r[[1]]
    ch <- r[[2]]
    af <- r[[3]]
    got <- patidx(ch, af, unname(fr[ch]), mother = m, theta = th)$locus$idx
    expect_equal(got, r[[4]], tolerance = 1e-13,
                 label = paste(c(m, ch, af), collapse = ""))
    expect_equal(got, pi2(m, ch, af), tolerance = 1e-13)
  }
  # worked value: M uu, C uu, AF uu, p_u 0.1, theta 0.03: 1.09 / 0.217
  expect_equal(patidx(c(1, 1), c(1, 1), c(0.1, 0.1), mother = c(1, 1),
                      theta = 0.03)$locus$idx, 1.09 / 0.217,
               tolerance = 1e-14)
  expect_identical(patidx(c(12, 14), c(14, 15), c(0.1, 0.2), c(12, 12), 0),
                   patidx(c(12, 14), c(14, 15), c(0.1, 0.2), c(12, 12)))
  # a mother who cannot be the mother: NaN, as without theta
  expect_true(is.nan(patidx(c(12, 14), c(14, 15), c(0.1, 0.2), c(9, 9),
                            theta = 0.01)$locus$idx))
  # without the mother: kinidx() of a parent with theta
  expect_identical(patidx(c(12, 14), c(14, 15), c(0.1, 0.2), theta = 0.02),
                   kinidx(c(12, 14), c(14, 15), c(0.1, 0.2), "parent", 0.02))
  expect_error(patidx(c(12, 14), c(14, 15), c(0.1, 0.2), c(12, 12),
                      theta = NA), "`theta` must be one number")
})

test_that("dbsrch() gives both pairs of hypotheses and Dawid's factor", {
  m <- 1e-6
  n <- 1e4
  r <- dbsrch(m, n, prior = 1e-5, delta = 0.2)
  # Sjerps (2020, sec. 14.2-14.3)
  expect_equal(r[["lrs"]], (1 - 1e-5) / (0.8 * m), tolerance = 1e-14)
  expect_equal(r[["lrd"]], 1e-5 / (0.2 * m), tolerance = 1e-14)
  expect_equal(r[["fac"]], (1e-5 / (1 - 1e-5)) / (0.2 / 0.8),
               tolerance = 1e-14)
  expect_equal(r[["post"]], 1 / (1 + 0.8 * m / 1e-5), tolerance = 1e-14)
  expect_equal(r[["lrd"]], r[["fac"]] * r[["lrs"]], tolerance = 1e-14)
  # the same posterior odds from either pair
  po <- r[["post"]] / (1 - r[["post"]])
  expect_equal(po, 1e-5 / (1 - 1e-5) * r[["lrs"]], tolerance = 1e-12)
  expect_equal(po, 0.2 / 0.8 * r[["lrd"]], tolerance = 1e-12)
  expect_named(r, c("np", "any", "post", "lrs", "lrd", "fac", "pair"))
  # uniform priors from pop: (N - 1) / ((N - n) p), 1 / (n p)
  u <- dbsrch(m, n, pop = 1e6)
  expect_equal(u[["lrs"]], (1e6 - 1) / ((1e6 - n) * m), tolerance = 1e-12)
  expect_equal(u[["lrd"]], 1 / (n * m), tolerance = 1e-12)
  expect_equal(u[["fac"]], (1e6 - n) / ((1e6 - 1) * n), tolerance = 1e-12)
  expect_equal(u[["post"]], 1 / (1 + (1e6 - n) * m), tolerance = 1e-14)
  expect_equal(u[["post"]],
               dbsrch(m, n, prior = 1e-6, delta = n / 1e6)[["post"]],
               tolerance = 1e-12)
  expect_named(dbsrch(m, n), c("np", "any", "pair"))
  expect_error(dbsrch(m, n, pop = 1e6, prior = 0.1, delta = 0.2),
               "give `pop`, or `prior` and `delta`, not both")
  expect_error(dbsrch(m, n, prior = 0.1), "`prior` and `delta` must be")
  expect_error(dbsrch(m, n, prior = 0.3, delta = 0.2), "`prior` and `delta`")
  expect_error(dbsrch(m, n, prior = 0.1, delta = 1), "`prior` and `delta`")
  expect_error(dbsrch(m, n, prior = 0, delta = 0.5), "`prior` and `delta`")
})

test_that("dbsrch()$pair is the birthday chance of a matching pair", {
  bp <- function(m, n) {
    s <- 0
    k <- 1
    while (k <= n - 1) {
      e <- min(n - 1, k + 999999)
      s <- s + sum(log1p(-m * seq(k, e)))
      k <- e + 1
    }
    -expm1(s)
  }
  expect_equal(dbsrch(0.01, 50)[["pair"]], 1 - prod(1 - (1:49) * 0.01),
               tolerance = 1e-14)
  # Sjerps (2020, sec. 14.4): n = 100000 and p = 1e-9 give 99 percent;
  # n = 1 / sqrt(p) gives 1 - exp(-1/2), 40 percent
  p1 <- dbsrch(1e-9, 1e5)[["pair"]]
  expect_equal(p1, bp(1e-9, 1e5), tolerance = 1e-13)
  expect_equal(p1, 1 - exp(-1e10 * 1e-9 / 2), tolerance = 1e-4)
  expect_equal(round(p1, 2), 0.99)
  expect_equal(dbsrch(1e-8, 1e4)[["pair"]], 1 - exp(-0.5), tolerance = 1e-4)
  # above 1e7 profiles: the series, to double precision
  expect_equal(dbsrch(1e-16, 2e7)[["pair"]], bp(1e-16, 2e7),
               tolerance = 1e-12)
  expect_equal(dbsrch(1e-17, 3e7)[["pair"]], bp(1e-17, 3e7),
               tolerance = 1e-12)
  expect_identical(dbsrch(1e-3, 1)[["pair"]], 0)
  expect_identical(dbsrch(0.2, 6)[["pair"]], 1)
  expect_identical(dbsrch(1e-3, 10.5)[["pair"]], NA_real_)
})

lnd <- function() {
  set.seed(7)
  n <- 300
  tp <- rep(0:1, each = n / 2)
  proc <- rep(c("sim", "seq"), n / 2)
  ch <- c("suspect", "filler", "none")
  pick <- ifelse(tp == 1, sample(ch, n, TRUE, c(0.5, 0.15, 0.35)),
                 sample(ch, n, TRUE, c(0.1, 0.3, 0.6)))
  conf <- ifelse(pick == "none", NA, sample(1:4, n, TRUE))
  list(tp = tp, pick = pick, conf = conf, proc = proc)
}

test_that("lnroc() adds d', DPP and the predictive values", {
  d <- lnd()
  r <- lnroc(d$tp, d$pick, d$conf, proc = d$proc, prev = 0.25)
  ro <- r$roc
  # Liu, Kafadar, Garrett and Yaffe (2020): eq. 21.2, 21.6, 21.20-21.23
  expect_equal(ro$dprime, qnorm(ro$hr) - qnorm(ro$far), tolerance = 1e-15)
  expect_equal(ro$dpp, (1 - ro$hr) + ro$far, tolerance = 1e-15)
  o <- 0.25 / 0.75
  expect_equal(ro$ppv, 1 / (1 + 1 / (o * ro$hr / ro$far)), tolerance = 1e-13)
  expect_equal(ro$npv, 1 / (1 + o * (1 - ro$hr) / (1 - ro$far)),
               tolerance = 1e-13)
  for (p in unique(d$proc)) {
    expect_equal(r$pauc$dpp[r$pauc$proc == p], mean(ro$dpp[ro$proc == p]),
                 tolerance = 1e-15)
  }
  # the other columns as before; no predictive values without prev
  r0 <- lnroc(d$tp, d$pick, d$conf, proc = d$proc)
  expect_identical(r0$roc[, 1:5], ro[, 1:5])
  expect_null(r0$roc$ppv)
  expect_named(r0$roc,
               c("proc", "conf", "hr", "far", "dr", "dprime", "dpp"))
  s <- lnroc(d$tp, d$pick, d$conf)
  expect_equal(s$pauc$dpp, mean(s$roc$dpp), tolerance = 1e-15)
  expect_error(lnroc(d$tp, d$pick, d$conf, prev = 1),
               "`prev` must be one number strictly between 0 and 1")
  expect_error(lnroc(d$tp, d$pick, d$conf, prev = c(0.2, 0.3)), "`prev`")
})

# d-separation by the moralised ancestral graph (Lauritzen et al. 1990):
# an algorithm independent of the path search of dagcol()
dsep <- function(fr, to, x, y, z) {
  an <- unique(c(x, y, z))
  repeat {
    a2 <- unique(c(an, fr[to %in% an]))
    if (length(a2) == length(an)) break
    an <- a2
  }
  k <- fr %in% an & to %in% an
  e <- cbind(fr[k], to[k])
  for (v in an) {
    p <- unique(fr[k & to == v])
    if (length(p) > 1) e <- rbind(e, t(utils::combn(p, 2)))
  }
  e <- e[!(e[, 1] %in% z) & !(e[, 2] %in% z), , drop = FALSE]
  seen <- x
  q <- x
  while (length(q)) {
    v <- q[1]
    q <- q[-1]
    nb <- unique(c(e[e[, 1] == v, 2], e[e[, 2] == v, 1]))
    nb <- setdiff(nb, seen)
    seen <- c(seen, nb)
    q <- c(q, nb)
  }
  !(y %in% seen)
}
bdok <- function(fr, to, x, y, z) {
  de <- x
  repeat {
    d2 <- unique(c(de, to[fr %in% de]))
    if (length(d2) == length(de)) break
    de <- d2
  }
  k <- fr != x
  !any(z %in% setdiff(de, x)) && dsep(fr[k], to[k], x, y, z)
}

test_that("dagcol(adj =) applies the back-door criterion", {
  # Barocas, Hardt and Narayanan (2023, ch. 5): A -> Z, A -> Y, Z -> Y,
  # R -> Z, R -> Y; the effect of Z on Y
  fr <- c("A", "A", "Z", "R", "R")
  to <- c("Z", "Y", "Y", "Z", "Y")
  a <- dagcol(fr, to, x = "Z", y = "Y", adj = "A")
  expect_false(a$valid)
  expect_identical(a$open, "Z <- R -> Y")
  expect_identical(a$desc, character(0))
  b <- dagcol(fr, to, x = "Z", y = "Y", adj = "R")
  expect_identical(b$open, "Z <- A -> Y")
  ab <- dagcol(fr, to, x = "Z", y = "Y", adj = c("R", "A"), find = TRUE)
  expect_true(ab$valid)
  expect_identical(ab$open, character(0))
  expect_identical(ab$sets, list(c("A", "R")))
  e0 <- dagcol(fr, to, x = "Z", y = "Y", adj = character(0))
  expect_identical(e0$open, c("Z <- A -> Y", "Z <- R -> Y"))
  # a mediator is a descendant of x
  m <- dagcol(c("X", "M", "U", "U"), c("M", "Y", "X", "Y"), x = "X", y = "Y",
              adj = c("M", "U"))
  expect_false(m$valid)
  expect_identical(m$desc, "M")
  expect_identical(m$open, character(0))
  # conditioning on a descendant of a collider opens the path
  fr2 <- c("A", "A", "B", "B", "C", "X")
  to2 <- c("X", "C", "C", "Y", "D", "Y")
  d1 <- dagcol(fr2, to2, x = "X", y = "Y", adj = "D", find = TRUE)
  expect_identical(d1$open, "X <- A -> C <- B -> Y")
  expect_identical(d1$sets, list(character(0)))
  expect_true(dagcol(fr2, to2, x = "X", y = "Y", adj = c("D", "A"))$valid)
  # no back-door path: the empty set
  expect_identical(dagcol(c("X", "Y"), c("Y", "Z"), x = "X", y = "Y",
                          find = TRUE)$sets, list(character(0)))
  # y -> x: no set blocks it
  yx <- dagcol(c("Y", "U", "U"), c("X", "X", "Y"), x = "X", y = "Y",
               adj = "U", find = TRUE)
  expect_identical(yx$open, "X <- Y")
  expect_identical(yx$sets, list())
  expect_error(dagcol(fr, to, x = "Z", y = "Z", adj = "A"),
               "`x` and `y` must be two different labels")
  expect_error(dagcol(fr, to, x = "Z", y = "Q", adj = "A"), "`x` and `y`")
  expect_error(dagcol(fr, to, x = "Z", y = "Y", adj = "Y"),
               "`adj` must be labels of nodes of the graph other than")
  expect_error(dagcol(fr, to, x = "Z", y = "Y"),
               "`x` and `y` need `adj` or `find = TRUE`")
  expect_error(dagcol(fr, to, adj = "A"), "`x` and `y` must be")
  expect_error(dagcol(fr, to, x = "Z", y = "Y", find = NA), "`find` must be")
  expect_error(dagcol(fr, to, x = "Z", y = "Y", find = TRUE, maxk = 11),
               "`maxk` must be a whole number from 0 to 10")
})

test_that("dagcol() agrees with d-separation on random graphs", {
  set.seed(11)
  lb <- c("a", "b", "c", "d", "e", "f")
  for (it in 1:60) {
    o <- sample(lb)
    pr <- t(utils::combn(6, 2))
    pr <- pr[stats::runif(nrow(pr)) < 0.45, , drop = FALSE]
    if (nrow(pr) < 2) next
    fr <- o[pr[, 1]]
    to <- o[pr[, 2]]
    nd <- unique(c(fr, to))
    xy <- sample(nd, 2)
    rest <- setdiff(nd, xy)
    z <- rest[stats::runif(length(rest)) < 0.4]
    g <- dagcol(fr, to, x = xy[1], y = xy[2], adj = z, find = TRUE)
    expect_identical(g$valid, bdok(fr, to, xy[1], xy[2], z))
    # every set listed is valid and minimal; every valid set holds one
    for (s in g$sets) {
      expect_true(bdok(fr, to, xy[1], xy[2], s))
      for (v in s) expect_false(bdok(fr, to, xy[1], xy[2], setdiff(s, v)))
    }
    if (bdok(fr, to, xy[1], xy[2], z) && length(z) <= 4) {
      expect_true(any(vapply(g$sets, function(s) all(s %in% z), NA)))
    }
  }
  # row order of the edges does not change the verdict or the sets
  fr <- c("A", "A", "Z", "R", "R")
  to <- c("Z", "Y", "Y", "Z", "Y")
  ro <- c(5, 3, 1, 4, 2)
  a <- dagcol(fr, to, x = "Z", y = "Y", find = TRUE)
  b <- dagcol(fr[ro], to[ro], x = "Z", y = "Y", find = TRUE)
  expect_identical(lapply(a$sets, sort), lapply(b$sets, sort))
})

test_that("rndtst(stat = \"ratio\") is the exact McNemar test", {
  # 10 pairs both called back, 20 only the treated, 8 only the control,
  # 2 neither
  y <- c(rep(c(1, 1), 10), rep(c(1, 0), 20), rep(c(0, 1), 8),
         rep(c(0, 0), 2))
  tr <- rep(c(1, 0), 40)
  bl <- rep(1:40, each = 2)
  r <- rndtst(y, tr, block = bl, stat = "ratio")
  expect_equal(r$tab$est, 30 / 18, tolerance = 1e-15)
  expect_equal(r$tab$stat, 20 / 8, tolerance = testthat_tolerance())
  expect_equal(r$tab$p,
               2 * stats::pbinom(19, 28, 0.5, lower.tail = FALSE),
               tolerance = 1e-14)
  expect_equal(round(r$tab$p, 4), 0.0357)
  # Clopper and Pearson, as binom.test() gives it, mapped to the odds
  ci <- stats::binom.test(20, 28)$conf.int
  expect_equal(c(r$tab$lo, r$tab$hi), ci / (1 - ci), tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_equal(r$tab$p, stats::binom.test(20, 28)$p.value, tolerance = 1e-12)
  expect_equal(r$dist, stats::dbinom(0:28, 28, 0.5),
      tolerance = testthat_tolerance())
  expect_identical(r$design, "paired")
  expect_true(r$exact)
  g <- rndtst(y, tr, block = bl, stat = "ratio", alt = "greater", level = 0.9)
  expect_equal(g$tab$p, stats::pbinom(19, 28, 0.5, lower.tail = FALSE),
               tolerance = 1e-14)
  expect_equal(g$tab$lo, stats::qbeta(0.1, 20, 9) / (1 - stats::qbeta(0.1, 20,
                                                                       9)),
               tolerance = 1e-12)
  expect_identical(g$tab$hi, Inf)
  l <- rndtst(y, tr, block = bl, stat = "ratio", alt = "less")
  expect_equal(l$tab$p, stats::pbinom(20, 28, 0.5), tolerance = 1e-14)
  expect_identical(l$tab$lo, 0)
  # the same p as the randomisation test of the difference, enumerated
  y8 <- c(1, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1, 0)
  t8 <- c(1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1)
  b8 <- rep(1:8, each = 2)
  for (al in c("two.sided", "greater", "less")) {
    expect_equal(rndtst(y8, t8, b8, stat = "ratio", alt = al)$tab$p,
                 rndtst(y8, t8, b8, stat = "diff", alt = al)$tab$p,
                 tolerance = 1e-14)
  }
  # pairs given in another order
  o <- sample(40)
  ix <- as.vector(rbind(2 * o - 1, 2 * o))
  expect_equal(rndtst(y[ix], tr[ix], bl[ix], stat = "ratio")$tab, r$tab,
      tolerance = testthat_tolerance())
  # no discordant pairs: nothing to test
  z <- rndtst(rep(1, 6), rep(c(1, 0), 3), rep(1:3, each = 2), stat = "ratio")
  expect_identical(z$tab$p, 1)
  expect_identical(c(z$tab$lo, z$tab$hi), c(0, Inf))
  expect_error(rndtst(c(0.5, 1, 0, 1), c(1, 0, 1, 0), c(1, 1, 2, 2),
                      stat = "ratio"), "`y` must be 0 or 1")
  expect_error(rndtst(c(1, 0, 1, 0), c(1, 0, 1, 0), stat = "ratio"),
               "`block` must make pairs")
  expect_error(rndtst(c(1, 0, 1, 0, 1, 1), c(1, 0, 0, 1, 0, 1),
                      c(1, 1, 1, 2, 2, 2), stat = "ratio"),
               "`block` must make pairs")
})
