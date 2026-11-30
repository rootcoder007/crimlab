# The formulas of the crcap, dkfig, crossk, qdrtst, morsta, dissix, crsev,
# zcomp and cramerv pages, from their definitions.

test_that("crcap: Lincoln-Petersen, Chapman, Seber and the bounds", {
  r <- crcap(c(120, 80, 30), kappa = 2)
  e <- r$est
  expect_equal(unname(e["petersen"]), 120 * 80 / 30,
      tolerance = testthat_tolerance())
  expect_equal(unname(e[c("lower", "upper")]), c(320 / 2, 320 * 2),
      tolerance = testthat_tolerance())
  expect_equal(unname(e["chapman"]), 121 * 81 / 31 - 1, tolerance = 1e-14)
  expect_equal(unname(e["se"]), sqrt(121 * 81 * 90 * 50 / (31^2 * 32)),
               tolerance = 1e-14)
})

test_that("dkfig: the rate bounds and the hierarchy arithmetic", {
  r <- dkfig(v = c(0.2, 0.3), r = c(0.05, 0.1), amax = 0.02, bmax = 0.3,
             thr = 0.5, k = c(1, 2, 1, 3))
  lo <- pmax(c(0.05, 0.1), (c(0.2, 0.3) - 0.02) / 0.98)
  hi <- pmin(1, c(0.2, 0.3) / 0.7)
  expect_equal(r$bnd$lo, lo, tolerance = 1e-15)
  expect_equal(r$bnd$hi, hi, tolerance = 1e-15)
  expect_equal(r$bnd$dhi, hi - c(0.05, 0.1), tolerance = 1e-15)
  expect_equal(r$bnd$brk, 1 - c(0.2, 0.3) / 0.5, tolerance = 1e-15)
  h <- r$hier
  expect_equal(unname(unlist(h[c("offen", "lower", "upper")])), c(7, 4, 12),
      tolerance = testthat_tolerance())
})

test_that("crossk: K_ij without edge effects far from the edges", {
  x <- c(50, 51, 50, 52)
  y <- c(50, 50, 52, 51)
  mk <- c("a", "b", "b", "a")
  r <- crossk(x, y, marks = mk, i = "a", j = "b", win = c(0, 100, 0, 100),
              r = c(1.5, 3))
  d <- as.matrix(dist(cbind(x, y)))
  ia <- which(mk == "a")
  ib <- which(mk == "b")
  k <- vapply(c(1.5, 3), function(rr) {
    1e4 / (2 * 2) * sum(d[ia, ib] <= rr)
  }, 0)
  expect_equal(r$k$k, k, tolerance = 1e-12)
  expect_equal(r$k$l, sqrt(k / pi), tolerance = 1e-12)
})

test_that("qdrtst and morsta: X2 and Morisita's index", {
  set.seed(17)
  x <- runif(60)
  y <- runif(60)
  q <- qdrtst(x, y, win = c(0, 1, 0, 1), nx = 3)
  n <- as.vector(q$counts)
  e <- 60 / 9
  x2 <- sum((n - e)^2 / e)
  expect_equal(unname(q$stat["x2"]), x2, tolerance = 1e-12)
  expect_equal(unname(q$stat["p"]), pchisq(x2, 8, lower.tail = FALSE),
               tolerance = 1e-12)
  cn <- c(0, 3, 1, 7, 2, 0)
  m <- morsta(cn)
  S <- sum(cn)
  im <- 6 * (sum(cn^2) - S) / (S^2 - S)
  expect_equal(unname(m["imor"]), im, tolerance = 1e-14)
  expect_equal(unname(m["muni"]), (qchisq(0.025, 5) - 6 + S) / (S - 1),
               tolerance = 1e-12)
  expect_equal(unname(m["chi"]), im * (S - 1) + 6 - S, tolerance = 1e-12)
})

test_that("dissix: Duncan's D and the indices against the rest", {
  x <- cbind(a = c(10, 5, 0, 5), b = c(0, 5, 10, 5))
  r <- dissix(x)
  dab <- sum(abs(x[, 1] / 20 - x[, 2] / 20)) / 2
  expect_equal(unname(r$d[1, 2]), dab, tolerance = 1e-15)
  ti <- rowSums(x)
  p <- x[, 1] / ti
  P <- 0.5
  g <- sum(outer(ti, ti) * abs(outer(p, p, "-"))) / (2 * 40^2 * P * (1 - P))
  expect_equal(r$grp$gini[1], g, tolerance = 1e-14)
})

test_that("crsev and zcomp: weighted sums, rates, index; z scores", {
  r <- crsev(c(10, 2, 8, 3), c("t", "r", "t", "r"), c(t = 1, r = 50),
             unit = c("A", "A", "B", "B"), pop = rep(1000, 4), base = 1)
  sev <- c(10 + 100, 8 + 150)
  expect_equal(r$tab$sev, sev, tolerance = testthat_tolerance())
  expect_equal(r$tab$srate, 1e5 * sev / 1000, tolerance = testthat_tolerance())
  expect_equal(r$tab$idx, 100 * sev / sev[1], tolerance = testthat_tolerance())
  z <- zcomp(c(5, 9, 1, 30, 22, 41), rep(c("a", "b", "c"), 2),
             rep(c("as", "th"), each = 3))
  za <- (c(5, 9, 1) - 5) / sd(c(5, 9, 1))
  zt <- (c(30, 22, 41) - mean(c(30, 22, 41))) / sd(c(30, 22, 41))
  expect_equal(z$tab$comp, za + zt, tolerance = 1e-14)
})

test_that("cramerv: V, Bergsma's correction and the interval", {
  t <- matrix(c(20, 10, 5, 8, 15, 12), 2)
  r <- cramerv(t, level = 0.9)
  cs <- suppressWarnings(chisq.test(t, correct = FALSE))
  x2 <- unname(cs$statistic)
  n <- sum(t)
  expect_equal(unname(r["vraw"]), sqrt(x2 / n), tolerance = 1e-14)
  p2 <- max(0, x2 / n - 2 / (n - 1))
  rr <- 2 - 1 / (n - 1)
  cc <- 3 - 4 / (n - 1)
  expect_equal(unname(r["v"]), sqrt(p2 / (min(rr, cc) - 1)),
               tolerance = 1e-14)
  lu <- uniroot(function(l) pchisq(x2, 2, ncp = l) - 0.05, c(0, 200),
                tol = 1e-12)$root
  expect_equal(unname(r["hi"]), min(1, sqrt(lu / n)), tolerance = 1e-6)
})
