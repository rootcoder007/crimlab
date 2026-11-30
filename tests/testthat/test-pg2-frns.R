# The formulas of the help pages of R/frns.R and R/frns2.R, computed from
# their definitions in plain R and compared with the functions.

test_that("gtmp() Balding-Nichols, sibling and inbreeding formulas", {
  th <- 0.03
  g <- gtmp(p = c(0.1, 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
            theta = th)
  het <- 2 * (th + (1 - th) * 0.1) * (th + (1 - th) * 0.3) /
    ((1 + th) * (1 + 2 * th))
  hom <- (2 * th + (1 - th) * 0.2) * (3 * th + (1 - th) * 0.2) /
    ((1 + th) * (1 + 2 * th))
  expect_equal(g$locus$mp, c(het, hom), tolerance = 1e-14)
  expect_equal(g$log10mp, log10(het * hom), tolerance = 1e-13)
  s <- gtmp(p = 0.1, hom = TRUE, rel = "sibling")
  expect_equal(s$locus$mp, (1 + 0.1)^2 / 4, tolerance = 1e-14)
  i <- gtmp(p = c(0.1, 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE), f = 0.1)
  expect_equal(i$locus$mp, c(2 * 0.1 * 0.3 * 0.9, 0.04 + 0.1 * 0.2 * 0.8),
               tolerance = 1e-14)
})

test_that("cllr(), lrpost() and dbsrch() are the stated closed forms", {
  s <- c(50, 200, 8)
  d <- c(0.01, 0.2, 1.5)
  expect_equal(cllr(s, d), 0.5 * (mean(log2(1 + 1 / s)) +
                                    mean(log2(1 + d))), tolerance = 1e-14)
  expect_equal(lrpost(1e6, 1 / 5e6), 1 / (1 + (1 - 2e-7) / (2e-7 * 1e6)),
               tolerance = 1e-14)
  r <- dbsrch(mp = 1e-6, n = 1000, pop = 1e5)
  expect_equal(r[["np"]], 1e-3, tolerance = 1e-14)
  expect_equal(r[["any"]], -expm1(1000 * log1p(-1e-6)), tolerance = 1e-12)
  expect_equal(r[["post"]], 1 / (1 + (1e5 - 1000) * 1e-6), tolerance = 1e-12)
  expect_equal(r[["pair"]], 1 - prod(1 - (1:999) * 1e-6), tolerance = 1e-12)
})

test_that("kinidx(), patidx() and mixlr() at theta = 0", {
  # full siblings, both 12/14: k0 + k1 (1/(4 pa) + 1/(4 pb)) + k2 / (2 pa pb)
  k <- kinidx(g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2),
              rel = "sibling")
  ki <- 0.25 + 0.5 * (1 / 0.4 + 1 / 0.8) + 0.25 / (2 * 0.1 * 0.2)
  expect_equal(k$locus$idx, ki, tolerance = 1e-13)
  expect_equal(k$post, ki / (1 + ki), tolerance = 1e-13)
  # mother 12/13, child 12/14, father 14/15: X = 1/4, Y = p14 / 2
  pi <- patidx(child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2),
               mother = c(12, 13))
  expect_equal(pi$locus$idx, 0.25 / (0.2 / 2), tolerance = 1e-13)
  p <- c(a = 0.1, b = 0.2, c = 0.15)
  px <- function(u, x) {
    tot <- 0
    for (k in 0:length(u)) for (t in utils::combn(u, k, simplify = FALSE))
      tot <- tot + (-1)^k * (sum(p) - sum(p[t]))^(2 * x)
    tot
  }
  m <- mixlr(p, c("b", "c"), 1, c("a", "b", "c"), 2)
  expect_equal(m[["num"]], px(c("b", "c"), 1), tolerance = 1e-14)
  expect_equal(m[["den"]], px(c("a", "b", "c"), 2), tolerance = 1e-14)
})

test_that("lrcal(), cllrmin(), tipplt() and eceplt() follow their pages", {
  s <- c(50, 200, 8, 0.5)
  d <- c(0.01, 0.2, 1.5, 0.001, 3)
  r <- lrcal(s, d)
  # PAV of the labels sorted by ratio
  x <- c(s, d)
  y <- c(rep(1, 4), rep(0, 5))
  o <- order(x)
  q <- stats::isoreg(x[o], y[o])$yf
  cal <- numeric(9)
  cal[o] <- q / (1 - q) * 5 / 4
  expect_equal(c(r$same, r$diff), cal, tolerance = 1e-12)
  cm <- cllrmin(s, d)
  cst <- function(a, b) {
    0.5 * (mean(log2(1 + 1 / a)) + mean(log2(1 + b)))
  }
  expect_equal(cm[["min"]], cst(cal[1:4], cal[5:9]), tolerance = 1e-12)
  expect_equal(cm[["cal"]], cllr(s, d) - cm[["min"]], tolerance = 1e-12)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  t <- tipplt(s, d)
  e <- eceplt(s, d, lo = c(-1, 0, 1))
  grDevices::dev.off()
  unlink(f)
  expect_equal(t$same$share,
               vapply(t$same$log10lr, function(v) mean(log10(s) >= v), 0),
                   tolerance = testthat_tolerance())
  pr <- 10 / 11
  ece <- pr * mean(log2(1 + 1 / (s * 10))) + (1 - pr) * mean(log2(1 + d * 10))
  expect_equal(e$ece[3], ece, tolerance = 1e-12)
  expect_equal(e$ece[2], cllr(s, d), tolerance = 1e-12)
})
