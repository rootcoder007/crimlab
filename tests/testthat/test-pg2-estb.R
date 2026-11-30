# The formulas of the help pages of R/estb.R, computed from their
# definitions in plain R and compared with the functions.

test_that("strsmp() allocation, weights and draw follow the page", {
  st <- rep(c("a", "b", "c"), c(50, 30, 20))
  s <- strsmp(st, 20, seed = 4)
  big <- c(50, 30, 20)
  x <- 20 * big / sum(big)
  expect_equal(s$alloc$x, x, tolerance = 1e-14)
  expect_identical(as.numeric(s$alloc$n), c(10, 6, 4))
  expect_equal(s$alloc$w, big / c(10, 6, 4), tolerance = 1e-14)
  u <- cunif(100, 4)
  code <- match(st, c("a", "b", "c"))
  rows <- sort(unlist(lapply(1:3, function(h) {
    i <- which(code == h)
    i[order(u[i])][seq_len(c(10, 6, 4)[h])]
  })))
  expect_identical(as.integer(s$draw$row), as.integer(rows))
  # Neyman: a_h = N_h S_h, a stratum that would pass N_h taken whole
  ny <- strsmp(st, 40, "neyman", sd = c(0.1, 0.1, 5), seed = 4)
  a <- big * c(0.1, 0.1, 5)
  expect_gt(40 * a[3] / sum(a), 20)
  r <- (40 - 20) * a[1:2] / sum(a[1:2])
  expect_equal(ny$alloc$x, c(r, 20), tolerance = 1e-14)
})

test_that("clssmp() first stage, weights and design effect", {
  cl <- rep(sprintf("c%02d", 1:10), 3:12)
  s <- clssmp(cl, 4, m = 2, rho = 0.1, seed = 9)
  u <- cunif(10 + length(cl), 9)
  sel <- sort(order(u[1:10])[1:4])
  expect_identical(s$clus$psu, sprintf("c%02d", sel))
  expect_equal(s$clus$pi1, rep(0.4, 4), tolerance = testthat_tolerance())
  expect_equal(s$clus$pi2, 2 / (3:12)[sel], tolerance = 1e-14)
  expect_equal(s$draw$w, 1 / (s$draw$pi1 * s$draw$pi2), tolerance = 1e-14)
  expect_equal(s$des$deff, 1 + (8 / 4 - 1) * 0.1, tolerance = 1e-14)
  expect_equal(s$des$neff, 8 / s$des$deff, tolerance = 1e-14)
  expect_identical(s$des$df, 3)
  # pps: systematic points r + (j - 1) k on the cumulated sizes
  p <- clssmp(cl, 3, size = "pps", seed = 9)
  ms <- 3:12
  k <- sum(ms) / 3
  pts <- u[[1]] * k + (0:2) * k
  pick <- vapply(pts, function(z) which(cumsum(ms) > z)[1], 1L)
  expect_identical(p$clus$psu, sprintf("c%02d", pick))
  expect_equal(p$clus$pi1, 3 * ms[pick] / sum(ms), tolerance = 1e-14)
})

test_that("kalfl() exact diffuse local level is the textbook filter", {
  y <- c(5, 7, 6, 9, 8, 11, 10, 12)
  se <- 2
  sh <- 0.5
  k <- kalfl(y, var = c(se, sh), h = 2)
  n <- length(y)
  a <- y[1] # the filtered level at t = 1 is y_1, variance sigma2_eps
  p <- se + sh
  ll <- -n / 2 * log(2 * pi)
  filt <- c(y[1], numeric(n - 1))
  fv <- c(se, numeric(n - 1))
  for (t in 2:n) {
    v <- y[t] - a
    f <- p + se
    kg <- p / f
    filt[t] <- a + kg * v
    fv[t] <- p * (1 - kg)
    ll <- ll - 0.5 * (log(f) + v^2 / f)
    a <- filt[t]
    p <- fv[t] + sh
  }
  expect_equal(k$states$filt, filt, tolerance = 1e-12)
  expect_equal(k$states$fse, sqrt(fv), tolerance = 1e-12)
  expect_equal(k$loglik, ll, tolerance = 1e-12)
  expect_equal(k$fc$fc, rep(filt[n], 2), tolerance = 1e-12)
  expect_equal(k$fc$se, sqrt(fv[n] + sh * (1:2) + se), tolerance = 1e-12)
  # the last smoothed state is the last filtered one
  expect_equal(k$states$smo[n], filt[n], tolerance = 1e-12)
})

test_that("splfit() fits are the least squares and penalised formulas", {
  set.seed(2)
  x <- sort(runif(60, 0, 10))
  y <- sin(x) + rnorm(60, 0, 0.2)
  s <- splfit(y, x, k = 4)
  kn <- s$knots
  f <- stats::lm(y ~ nsb(x, kn[2:3], kn[c(1, 4)]))
  expect_equal(s$fit$fit, unname(fitted(f)), tolerance = 1e-9)
  expect_equal(s$edf, 4, tolerance = testthat_tolerance())
  p <- splfit(y, x, "ps", nseg = 8, lambda = 3)
  dx <- diff(range(x)) / 8
  knots <- min(x) + dx * (-3:11)
  b <- bsd(knots, x, 4)
  d <- diff(diag(11), differences = 2)
  a <- crossprod(b) + 3 * crossprod(d)
  beta <- solve(a, crossprod(b, y))
  h <- b %*% solve(a, t(b))
  expect_equal(p$fit$fit, drop(b %*% beta), tolerance = 1e-9)
  expect_equal(p$edf, sum(diag(h)), tolerance = 1e-9)
  sig <- sqrt(sum((y - b %*% beta)^2) / (60 - sum(diag(h))))
  expect_equal(p$sigma, sig, tolerance = 1e-9)
  expect_equal(p$fit$se, sig * sqrt(rowSums((b %*% solve(a)) * b)),
               tolerance = 1e-9)
})

test_that("jdgdsp() effects, CMH test, spread and gap test", {
  set.seed(3)
  n <- 400
  s <- sample(c("s1", "s2", "s3"), n, TRUE)
  j <- sample(c("a", "b", "c", "e"), n, TRUE)
  g <- sample(c("x", "y"), n, TRUE)
  d <- rbinom(n, 1, 0.3 + 0.1 * (j == "a"))
  r <- jdgdsp(j, d, strata = s, grp = g)
  jl <- sort(unique(j))
  ps <- tapply(d, s, mean)
  e <- vapply(jl, function(k) sum(ps[s[j == k]]), 0)
  nj <- as.vector(table(j)[jl])
  o <- as.vector(tapply(d, j, sum)[jl])
  eff <- (o - e) / nj
  v <- vapply(jl, function(k) sum(ps[s[j == k]] * (1 - ps[s[j == k]])),
              0) / nj^2
  expect_equal(r$judges$eff, unname(eff), tolerance = 1e-12)
  expect_equal(r$judges$se, unname(sqrt(v)), tolerance = 1e-12)
  tau2 <- max(0, mean(eff^2) - mean(v))
  expect_equal(r$spread$tau2, tau2, tolerance = 1e-12)
  b <- v / (v + tau2)
  expect_equal(r$judges$shr, unname(e / nj + (1 - b) * eff),
               tolerance = 1e-12)
  mh <- stats::mantelhaen.test(table(j, d, s))
  expect_equal(r$test$q, unname(mh$statistic), tolerance = 1e-8)
  expect_equal(r$test$df, unname(mh$parameter),
      tolerance = testthat_tolerance())
  r1 <- tapply(d[g == "x"], j[g == "x"], mean)[jl]
  r2 <- tapply(d[g == "y"], j[g == "y"], mean)[jl]
  n1 <- as.vector(table(j[g == "x"])[jl])
  n2 <- as.vector(table(j[g == "y"])[jl])
  vv <- r1 * (1 - r1) / n1 + r2 * (1 - r2) / n2
  w <- 1 / vv
  gb <- sum(w * (r2 - r1)) / sum(w)
  q <- sum(w * (r2 - r1 - gb)^2)
  expect_equal(r$gaptest$pooled, unname(gb), tolerance = 1e-12)
  expect_equal(r$gaptest$q, unname(q), tolerance = 1e-12)
  expect_equal(r$gaptest$tau2,
               max(0, (q - 3) / (sum(w) - sum(w^2) / sum(w))),
               tolerance = 1e-12)
})
