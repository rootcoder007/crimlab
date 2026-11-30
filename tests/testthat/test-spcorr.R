# spcorr(): band statistics from their definitions, z from the global
# kernels on the band weights, the envelope from R's own permutations.

sc_pts <- function() {
  set.seed(3)
  p <- cbind(runif(25), runif(25))
  list(p = p, v = round(p[, 1] * 4 + rnorm(25), 3))
}

sc_band <- function(p, lo, hi, first) {
  d <- as.matrix(dist(p))
  w <- (d > lo & d <= hi) | (first & d == lo)
  diag(w) <- FALSE
  w * 1
}

# a weight matrix as the list spwt() returns (gearc() takes no matrix)
sc_wl <- function(w) {
  k <- which(t(w) != 0, arr.ind = TRUE)
  list(n = nrow(w), i = k[, 2], j = k[, 1], d = rep(NA_real_, nrow(k)),
       w = t(w)[k])
}

test_that("spcorr: Moran, Geary, G by band equal their definitions", {
  s <- sc_pts()
  br <- c(0, 0.2, 0.45, 0.9, 1.5)
  n <- 25
  z <- s$v - mean(s$v)
  for (st in c("moran", "geary", "getis")) {
    v <- if (st == "getis") s$v - min(s$v) + 0.5 else s$v
    zz <- v - mean(v)
    r <- spcorr(s$p, v = v, breaks = br, stat = st, nsim = 0)
    expect_s3_class(r, "spcorr")
    for (k in 1:4) {
      w <- sc_band(s$p, br[k], br[k + 1], k == 1)
      s0 <- sum(w)
      ex <- switch(st,
        moran = n / s0 * sum(w * outer(zz, zz)) / sum(zz^2),
        geary = (n - 1) * sum(w * outer(v, v, "-")^2) / (2 * s0 * sum(zz^2)),
        getis = sum(w * outer(v, v)) / (sum(v)^2 - sum(v^2)))
      expect_equal(r$tab$stat[k], ex, tolerance = 1e-12)
      expect_equal(r$tab$npair[k], s0 / 2, tolerance = testthat_tolerance())
      ee <- switch(st, moran = -1 / 24, geary = 1, getis = s0 / (n * 24))
      expect_equal(r$tab$e[k], ee, tolerance = 1e-12)
      zr <- switch(st,
        moran = gmoran(v, w)$zr,
        geary = gearc(v, sc_wl(w))[["zr"]],
        getis = gorg(v, sc_wl(w))[["z"]])
      expect_equal(r$tab$z[k], zr, tolerance = 1e-10)
    }
    expect_true(all(is.na(r$tab$pperm)))
  }
})

test_that("spcorr: inverse weights with dmin and cumulative bands", {
  s <- sc_pts()
  br <- c(0, 0.3, 0.7, 1.5)
  r <- spcorr(s$p, v = s$v, breaks = br, wt = "inverse", dmin = 0.1,
              cum = TRUE, nsim = 0)
  d <- as.matrix(dist(s$p))
  zz <- s$v - mean(s$v)
  for (k in 1:3) {
    w <- (d <= br[k + 1]) / pmax(d, 0.1)
    diag(w) <- 0
    ex <- 25 / sum(w) * sum(w * outer(zz, zz)) / sum(zz^2)
    expect_equal(r$tab$stat[k], ex, tolerance = 1e-12)
    expect_equal(r$tab$lo[k], 0, tolerance = testthat_tolerance())
  }
})

test_that("spcorr: envelope and p-value from the same permutations as R", {
  s <- sc_pts()
  br <- c(0, 0.25, 0.6, 1.5)
  r <- spcorr(s$p, v = s$v, breaks = br, nsim = 39, seed = 7, level = 0.9)
  ws <- lapply(1:3, function(k) sc_band(s$p, br[k], br[k + 1], k == 1))
  mi <- function(v, w) {
    z <- v - mean(v)
    25 / sum(w) * sum(w * outer(z, z)) / sum(z^2)
  }
  set.seed(7)
  sim <- t(replicate(39, {
    vp <- s$v[sample.int(25)]
    vapply(ws, function(w) mi(vp, w), 0)
  }))
  for (k in 1:3) {
    q <- unname(quantile(sim[, k], c(0.05, 0.95)))
    expect_equal(c(r$tab$envlo[k], r$tab$envhi[k]), q, tolerance = 1e-12)
    expect_equal(r$tab$min[k], min(sim[, k]), tolerance = 1e-12)
    o <- r$tab$stat[k]
    pk <- (1 + min(sum(sim[, k] >= o), sum(sim[, k] <= o))) / 40
    expect_equal(r$tab$pperm[k], pk, tolerance = testthat_tolerance())
  }
})

test_that("spcorr: default bands, matrix or vectors, row order", {
  s <- sc_pts()
  a <- spcorr(s$p, v = s$v, nb = 5, nsim = 0)
  b <- spcorr(s$p[, 1], s$p[, 2], v = s$v, nb = 5, nsim = 0)
  expect_equal(a$tab, b$tab, tolerance = testthat_tolerance())
  expect_equal(nrow(a$tab), 5L, tolerance = testthat_tolerance())
  expect_equal(max(a$tab$hi), max(dist(s$p)), tolerance = 1e-12)
  o <- 25:1
  c2 <- spcorr(s$p[o, ], v = s$v[o], nb = 5, nsim = 0)
  expect_equal(c2$tab$stat, a$tab$stat, tolerance = 1e-12)
  expect_equal(sum(a$tab$npair), 25 * 24 / 2, tolerance = testthat_tolerance())
})

test_that("spcorr: an empty band is NA, refusals in words", {
  s <- sc_pts()
  r <- spcorr(s$p, v = s$v, breaks = c(0, 1e-9, 2), nsim = 9, seed = 1)
  expect_true(is.na(r$tab$stat[1]))
  expect_equal(r$tab$npair[1], 0, tolerance = testthat_tolerance())
  expect_error(spcorr(s$p, v = rep(1, 25)), "constant")
  expect_error(spcorr(s$p, v = s$v - 10, stat = "getis"), "from 0")
  expect_error(spcorr(s$p, v = s$v[-1]), "one value per point")
  expect_error(spcorr(s$p, v = s$v, breaks = c(0.5, 0.2)), "increasing")
  expect_error(spcorr(s$p, v = s$v, stat = "lisa"), "one of")
  expect_error(spcorr(s$p[1:3, ], v = 1:3), "at least 4")
  expect_error(spcorr(s$p, v = c(NA, s$v[-1])), "missing")
  q <- rbind(s$p, s$p[1, ])
  expect_error(spcorr(q, v = c(s$v, 1), wt = "inverse"), "dmin")
  expect_error(spcorr(s$p[, 1], v = s$v), "two-column")
})

test_that("spcorr: plot draws observed, expected and the envelope", {
  s <- sc_pts()
  r <- spcorr(s$p, v = s$v, nb = 4, nsim = 19, seed = 2)
  pdf(NULL)
  on.exit(dev.off())
  d <- plot(r)
  expect_s3_class(d, "data.frame")
  expect_true(all(c("lo", "hi") %in% names(d)))
})
