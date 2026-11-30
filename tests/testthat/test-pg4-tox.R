# The toxicology and taphonomy pages of R/tox.R and R/tph.R recomputed in R.

test_that("txcal() line and limits are those of its help", {
  x <- c(1, 2, 5, 10, 20, 50)
  y <- c(0.11, 0.19, 0.52, 1.05, 1.98, 5.10)
  r <- txcal(x, y, w = "1/x^2", unk = c(0.3, 2.5), k = c(3.3, 10))
  w <- 1 / x^2
  f <- lm(y ~ x, weights = w)
  s <- summary(f)$sigma
  b <- coef(f)[[2]]
  s0 <- s / sqrt(w[1])
  expect_equal(r$fit[["slope"]], b, tolerance = 1e-10)
  expect_equal(r$fit[["sigma"]], s, tolerance = 1e-10)
  expect_equal(r$fit[["lod"]], 3.3 * s0 / abs(b), tolerance = 1e-10)
  expect_equal(r$fit[["loq"]], 10 * s0 / abs(b), tolerance = 1e-10)
  expect_equal(r$unk$conc, (c(0.3, 2.5) - coef(f)[[1]]) / b,
               tolerance = 1e-10)
  # the limits scale with the unit of conc
  r2 <- txcal(1000 * x, y, w = "1/x^2")
  expect_equal(r2$fit[["lod"]], 1000 * r$fit[["lod"]], tolerance = 1e-10)
})

test_that("lodimp(), pmrrat(), etohlr() and mtxrel() follow their rules", {
  l <- lodimp(c(0.2, 1.5, NA, 0.9), lod = 1, mthd = "sqrt2")
  expect_equal(l$tab$imp, c(1 / sqrt(2), 1.5, NA, 1 / sqrt(2)))
  expect_equal(l$frac, 2 / 3, tolerance = testthat_tolerance())
  p <- pmrrat(c(1, 3, 5), c(1.2, 2, 2))
  expect_equal(p$ratio, c(1, 3, 5) / c(1.2, 2, 2),
      tolerance = testthat_tolerance())
  e <- etohlr(c(0.5, 0.5, 0.5), prop = c(0, 0.02, 0), etg = c(0.1, 0, NA))
  expect_identical(as.character(e$verdict),
                   c("antemortem", "postmortem", "indeterminate"))
  m <- mtxrel(c(vit = 0.9, liver = 0.7, blood = 0.8),
              c(FALSE, FALSE, TRUE), days = 10, stage = 3)
  rel <- c(0.9, 0.7, 0.8) * (1 - min(3 / 10, 0.6)) *
    (1 - c(0, 0, 1) * min(10 / 30, 0.8))
  expect_equal(m$rel, sort(rel, decreasing = TRUE), tolerance = 1e-14)
})

test_that("clrilr(), preslr(), tpdmc(), tpbhm() and dirsim()", {
  x <- rbind(c(0.2, 0.3, 0.5), c(0.1, 0.6, 0.3))
  cl <- clrilr(x, ps = 0)
  expect_equal(unname(cl), unname(log(x) - rowMeans(log(x))),
               tolerance = 1e-12)
  il <- clrilr(x, "ilr", ps = 0)
  expect_equal(unname(il[, 2]), sqrt(2 / 3) * log(sqrt(x[, 1] * x[, 2]) /
                                                     x[, 3]),
               tolerance = 1e-12)
  pr <- preslr(c(1.1, 0.9), 1, 0.2, 2, 0.5)
  ll1 <- sum(dnorm(c(1.1, 0.9), 1, 0.2, log = TRUE))
  ll2 <- sum(dnorm(c(1.1, 0.9), 2, 0.5, log = TRUE))
  expect_equal(pr$llr, ll1 - ll2, tolerance = 1e-12)
  tp <- tpdmc(pres = 0.3, decay = 0.4, mum = 0.5)
  q <- tp$P[1:4, 1:4]
  nn <- solve(diag(4) - q)
  expect_equal(unname(tp$N), unname(nn), tolerance = 1e-12)
  expect_equal(unname(tp$absorb), unname(nn %*% tp$P[1:4, 5:6]),
               tolerance = 1e-12)
  expect_equal(unname(drop(tp$time)), unname(rowSums(nn)), tolerance = 1e-12)
  set.seed(3)
  xx <- matrix(rnorm(40), 20)
  y <- 1 + xx[, 1] + rnorm(20)
  bh <- tpbhm(y, xx, pm = 0, psd = 10)
  X <- cbind(1, xx)
  s2 <- sum(lm.fit(X, y)$residuals^2) / 17
  sg <- solve(crossprod(X) / s2 + diag(1 / 100, 3))
  mu <- sg %*% (crossprod(X, y) / s2)
  expect_equal(bh$coef$mean, drop(mu), tolerance = 1e-10)
  expect_equal(bh$coef$sd, sqrt(diag(sg)), tolerance = 1e-10)
  set.seed(4)
  g <- matrix(rgamma(5 * 3, rep(c(1, 2, 3), each = 5)), 5)
  expect_equal(dirsim(5, c(1, 2, 3), total = 10, seed = 4),
               g / rowSums(g) * 10, tolerance = 1e-14)
})
