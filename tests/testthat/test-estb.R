# strsmp(), clssmp(), kalfl(), splfit() and jdgdsp() (R/estb.R). The
# expected values are the published formulas written out by hand, the
# functions of base R's 'stats' (KalmanRun(), KalmanSmooth(), StructTS(),
# mantelhaen.test()), or constants printed with sprintf("%.15g") from
# 'splines' 4.6.1 under R 4.6.1, as each test says.

fr <- rep(c("east", "north", "west"), c(500, 300, 100))

test_that("strsmp() shares n in proportion, and by Neyman's rule", {
  s <- strsmp(fr, 90, seed = 11)
  expect_named(s, c("alloc", "draw", "seed"))
  expect_identical(s$alloc$stratum, c("east", "north", "west"))
  expect_identical(s$alloc$n, c(50, 30, 10))
  expect_identical(s$alloc$w, c(10, 10, 10))
  # a_h = N_h S_h: 150, 120, 49 of 319
  ny <- strsmp(fr, 90, "neyman", sd = c(0.3, 0.4, 0.49), seed = 11)
  expect_equal(ny$alloc$x, 90 * c(150, 120, 49) / 319, tolerance = 1e-12)
  expect_identical(ny$alloc$n, c(42, 34, 14))
  # named sd in another order, cost 4 in west: a_h = N_h S_h / sqrt(c_h)
  op <- strsmp(fr, 90, "optimal", sd = c(west = 0.49, east = 0.3,
                                         north = 0.4),
               cost = c(1, 1, 4), seed = 11)
  a <- c(150, 120, 49 / 2)
  expect_equal(op$alloc$x, 90 * a / sum(a), tolerance = 1e-12)
  expect_identical(op$alloc$n, c(46, 37, 7))
  # optimal without cost is Neyman's
  expect_identical(
    strsmp(fr, 90, "optimal", sd = c(0.3, 0.4, 0.49), seed = 11)$alloc,
    ny$alloc
  )
  expect_identical(strsmp(fr, 30, "equal", seed = 1)$alloc$n, c(10, 10, 10))
})

test_that("strsmp() keeps every stratum between its minimum and its size", {
  # equal shares of 899 pass north and west: they are taken whole
  e <- strsmp(fr, 899, "equal", seed = 1)
  expect_identical(e$alloc$x, c(499, 300, 100))
  expect_identical(e$alloc$n, c(499, 300, 100))
  # a stratum of sd 0 still gets nmin
  z <- strsmp(fr, 60, "neyman", sd = c(0, 0.4, 0.5), nmin = 5, seed = 1)
  expect_identical(z$alloc$n[[1L]], 5)
  expect_identical(sum(z$alloc$n), 60)
  # every sd 0: shared in proportion to N_h
  p0 <- strsmp(fr, 90, "neyman", sd = c(0, 0, 0), seed = 1)
  expect_identical(p0$alloc$n, c(50, 30, 10))
  # a stratum smaller than nmin is taken whole
  t <- strsmp(c(rep("a", 50), "b"), 10, seed = 1)
  expect_identical(t$alloc$n, c(9, 1))
  expect_equal(strsmp(fr, 900, seed = 2)$alloc$f, c(1, 1, 1), tolerance = 1e-12)
})

test_that("strsmp() rounds by the largest remainders", {
  # 10 over 3, 3, 3: 3.33 each, the extra unit to the first stratum
  s <- strsmp(rep(c("a", "b", "c"), each = 30), 10, seed = 1)
  expect_identical(s$alloc$n, c(4, 3, 3))
})

test_that("strsmp() draws the units with the smallest uniforms", {
  s <- strsmp(fr, 90, seed = 11)
  u <- cunif(900, 11)
  want <- sort(unlist(lapply(c("east", "north", "west"), function(h) {
    i <- which(fr == h)
    i[order(u[i])][seq_len(s$alloc$n[s$alloc$stratum == h])]
  })))
  expect_identical(s$draw$row, want)
  expect_identical(s$draw$stratum, fr[want])
  expect_identical(s$draw$fpc,
                   c(500L, 300L, 100L)[match(fr[want], s$alloc$stratum)])
  expect_identical(strsmp(fr, 90, seed = 11), s)
  expect_false(identical(strsmp(fr, 90, seed = 12)$draw$row, s$draw$row))
  set.seed(1)
  a <- strsmp(fr, 9)
  set.seed(1)
  expect_identical(strsmp(fr, 9), a)
})

test_that("strsmp() gives the weights and fpc that svymx() takes", {
  set.seed(3)
  y <- rbinom(900, 1, rep(c(0.1, 0.2, 0.4), c(500, 300, 100)))
  d <- strsmp(fr, 90, seed = 11)$draw
  m <- svymx(y[d$row], d$w, d$stratum, fpc = d$fpc, stat = "prop")
  # the stratified mean sum_h W_h ybar_h by hand
  yb <- tapply(y[d$row], d$stratum, mean)
  expect_equal(m$est$est, sum(c(500, 300, 100) / 900 * yb), tolerance = 1e-12)
  expect_identical(m$des$df, 87)
})

test_that("strsmp() refuses what it cannot draw", {
  expect_error(strsmp(fr, 2000), "`n` must be at most 900")
  expect_error(strsmp(fr, 4), "`n` must be at least 6")
  expect_error(strsmp(c("a", NA), 1), "`strata` must be labels")
  expect_error(strsmp(list(1), 1), "`strata` must be labels")
  expect_error(strsmp(fr, 1.5), "`n` must be a whole number")
  expect_error(strsmp(fr, 9, nmin = 0), "`nmin` must be at least 1")
  expect_error(strsmp(fr, 9, "neyman"), "`sd` is needed")
  expect_error(strsmp(fr, 9, "neyman", sd = 1:2), "one value per label, 3")
  expect_error(strsmp(fr, 9, "neyman", sd = c(-1, 1, 1)),
               "`sd` must be at least 0")
  expect_error(strsmp(fr, 9, "neyman", sd = c(1, NA, 1)), "finite numbers")
  tw <- stats::setNames(c(1, 1, 1), c("east", "east", "west"))
  expect_error(strsmp(fr, 9, "neyman", sd = tw), "names east twice")
  expect_error(strsmp(fr, 9, "neyman", sd = c(east = 1, west = 1)),
               "has no value for north")
  expect_error(strsmp(fr, 9, "optimal", sd = c(1, 1, 1), cost = c(1, 0, 1)),
               "`cost` must be positive")
  expect_error(strsmp(fr, 9, "best"), "`alloc` must be one of")
  expect_error(strsmp(fr, 9, seed = -1), "`seed` must be between")
})

blk <- rep(sprintf("b%02d", 1:12), c(10, 20, 30, 40, 10, 20, 30, 40, 10, 20,
                                     30, 40))

test_that("clssmp() draws clusters with equal chance, then m units", {
  s <- clssmp(blk, 4, m = 5, seed = 3)
  u <- cunif(12 + length(blk), 3)
  sel <- sort(order(u[seq_len(12)])[seq_len(4)])
  expect_identical(s$clus$psu, sprintf("b%02d", sel))
  expect_equal(s$clus$pi1, rep(4 / 12, 4), tolerance = 1e-12)
  expect_identical(s$clus$m, rep(5, 4))
  expect_equal(s$clus$pi2, 5 / s$clus$M, tolerance = 1e-12)
  expect_equal(s$draw$w, 1 / (s$draw$pi1 * s$draw$pi2), tolerance = 1e-12)
  expect_identical(unique(s$draw$fpc), 12L)
  # within a drawn cluster, the units with the smallest uniforms
  i <- which(blk == s$clus$psu[[1L]])
  want <- sort(i[order(u[12 + i])][seq_len(5)])
  expect_identical(s$draw$row[s$draw$psu == s$clus$psu[[1L]]], want)
  expect_identical(clssmp(blk, 4, m = 5, seed = 3), s)
  # every unit, and a fraction rounded up
  expect_equal(clssmp(blk, 3, seed = 1)$clus$pi2, c(1, 1, 1), tolerance = 1e-12)
  f <- clssmp(blk, 12, frac = 0.25, seed = 1)
  expect_identical(f$clus$m, ceiling(0.25 * f$clus$M))
})

test_that("clssmp() draws by systematic PPS", {
  s <- clssmp(blk, 3, m = 2, size = "pps", seed = 4)
  # sizes total 300, interval 100, start u * 100
  r <- cunif(1, 4) * 100
  cs <- cumsum(c(10, 20, 30, 40, 10, 20, 30, 40, 10, 20, 30, 40))
  sel <- findInterval(r + c(0, 100, 200), cs) + 1L
  expect_identical(s$clus$psu, sprintf("b%02d", sel))
  expect_equal(s$clus$pi1, 3 * s$clus$M / 300, tolerance = 1e-12)
  expect_true(all(is.na(s$draw$fpc)))
  # a measure of size of its own
  ms <- stats::setNames(rep(1, 12), sprintf("b%02d", 12:1))
  e <- clssmp(blk, 6, size = "pps", msize = ms, seed = 4)
  expect_equal(e$clus$pi1, rep(0.5, 6), tolerance = 1e-12)
})

test_that("clssmp() gives Kish's design effect", {
  s <- clssmp(blk, 4, m = 5, rho = 0.05, seed = 3)
  # deff = 1 + (5 - 1) 0.05
  expect_equal(s$des$deff, 1.2)
  expect_equal(s$des$neff, 20 / 1.2, tolerance = 1e-12)
  expect_identical(s$des$df, 3)
  n <- clssmp(blk, 4, m = 5, seed = 3)$des
  expect_true(is.na(n$deff))
  expect_true(is.na(n$rho))
  expect_true(is.na(n$neff))
})

test_that("clssmp() refuses what it cannot draw", {
  expect_error(clssmp(blk, 13), "`nclus` must be at most 12")
  expect_error(clssmp(blk, 0), "`nclus` must be at least 1")
  expect_error(clssmp(blk, 2, m = 2, frac = 0.5), "not both")
  expect_error(clssmp(blk, 2, m = 0), "`m` must be at least 1")
  expect_error(clssmp(blk, 2, frac = 0), "`frac` must be positive")
  expect_error(clssmp(blk, 2, frac = 2), "`frac` must be between 0 and 1")
  expect_error(clssmp(blk, 2, msize = 1:12), "only for size")
  expect_error(clssmp(blk, 2, size = "pps", msize = 0:11),
               "`msize` must be positive")
  expect_error(clssmp(blk, 12, size = "pps"), "larger than the sampling")
  expect_error(clssmp(blk, 2, size = "x"), "`size` must be one of")
  expect_error(clssmp(blk, 2, rho = 2), "`rho` must be between 0 and 1")
  expect_error(clssmp(c(blk, NA), 2), "`cluster` must be labels")
})

yk <- c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80)

test_that("kalfl() matches KalmanRun() and KalmanSmooth() of stats", {
  ok <- yk[!is.na(yk)]
  p0 <- 1e6 * stats::var(ok)
  mod <- list(T = matrix(1), Z = 1, h = 9, V = matrix(2), a = ok[[1L]],
              P = matrix(p0), Pn = matrix(p0))
  kr <- stats::KalmanRun(yk, mod, nit = 0)
  ks <- stats::KalmanSmooth(yk, mod, nit = 0)
  k <- kalfl(yk, var = c(9, 2), h = 0)
  # the start is nearly diffuse: 1e6 var(y) cancels to about 1e-10
  expect_equal(k$states$filt, kr$states[, 1L], tolerance = 1e-9)
  expect_equal(k$states$smo, ks$smooth[, 1L], tolerance = 1e-9)
  expect_equal(k$states$sse^2, ks$var[, 1L, 1L], tolerance = 1e-8)
  expect_identical(nrow(k$fc), 0L)
  expect_false(k$ml)
})

test_that("kalfl() matches the hand computation of three points", {
  # y = 1, 3, 2; eps = eta = 1; a1 = 1, P1 = 1e6 var(y) = 1e6
  k <- kalfl(c(1, 3, 2), var = c(1, 1), h = 1)
  p <- 1e6
  q1 <- p / (p + 1)
  p2 <- q1 + 1
  a2 <- 1
  a3 <- a2 + p2 / (p2 + 1) * (3 - a2)
  q2 <- p2 / (p2 + 1)
  p3 <- q2 + 1
  f3 <- a3 + p3 / (p3 + 1) * (2 - a3)
  expect_equal(k$states$pred, c(1, a2, a3), tolerance = 1e-12)
  expect_equal(k$states$filt[[3L]], f3, tolerance = 1e-12)
  # the last smoothed state is the last filtered one of the exact diffuse
  # start: 1 with variance 1 after y1, then 7 / 3 and 51 / 24; the start
  # of 1e6 is 1e-6 away
  expect_equal(k$states$smo[[3L]], 51 / 24, tolerance = 1e-12)
  expect_equal(k$states$smo[[3L]], f3, tolerance = 1e-5)
  ll <- -0.5 * (2 * log(2 * pi) + log(p2 + 1) + (3 - a2)^2 / (p2 + 1) +
                  log(p3 + 1) + (2 - a3)^2 / (p3 + 1))
  expect_equal(k$loglik, ll, tolerance = 1e-12)
  expect_equal(k$aic, -2 * ll + 4, tolerance = 1e-12)
  expect_equal(k$fc$fc, f3, tolerance = 1e-12)
  expect_equal(k$fc$se^2, p3 / (p3 + 1) + 1 + 1, tolerance = 1e-12)
})

test_that("kalfl() estimates the variances as StructTS() does", {
  k <- kalfl(yk)
  s <- stats::StructTS(yk, "level")
  expect_true(k$ml)
  expect_equal(unname(k$par), unname(s$coef[c(2L, 1L)]), tolerance = 1e-4)
  expect_named(k$par, c("eps", "eta"))
  t <- kalfl(yk, "trend", h = 2)
  expect_named(t$par, c("eps", "eta", "zeta"))
  expect_true(all(c("slope", "slse", "sslope", "ssse") %in% names(t$states)))
  expect_identical(nrow(t$fc), 2L)
})

test_that("kalfl() predicts through missing values", {
  k <- kalfl(yk, var = c(9, 2), h = 3)
  i <- which(is.na(yk))
  expect_true(all(is.na(k$states$resid[i])))
  expect_identical(k$states$filt[i], k$states$pred[i])
  expect_true(all(k$states$fse[i] > k$states$fse[i - 1L]))
  # the forecast variance grows by eta a step
  expect_equal(diff(k$fc$se^2), c(2, 2), tolerance = 1e-12)
  z <- stats::qnorm(0.975)
  expect_equal(k$fc$hi - k$fc$fc, z * k$fc$se, tolerance = 1e-12)
  tr <- kalfl(yk, "trend", var = c(9, 1, 0.1), h = 3)
  expect_equal(diff(tr$fc$fc), rep(tr$states$sslope[[14L]], 2),
               tolerance = 1e-8)
  # a constant series has a variance of 0; the start takes 1e6
  expect_equal(kalfl(rep(5, 6), var = c(1, 1))$states$smo, rep(5, 6),
               tolerance = 1e-12)
})

# The exact smoothed means and variances of a diffuse start: the joint
# posterior of all states, its precision D' W D + Z' Z / eps inverted (D
# the differences of the states, W the inverse variances of the steps, no
# prior on the first state).
kpost <- function(y, v, tr) {
  n <- length(y)
  ob <- which(!is.na(y))
  s <- if (tr) 2L else 1L
  tm <- if (tr) matrix(c(1, 0, 1, 1), 2L) else matrix(1)
  D <- diag(s * n)
  for (t in 2:n) {
    D[s * (t - 1L) + seq_len(s), s * (t - 2L) + seq_len(s)] <- -tm
  }
  W <- diag(c(rep(0, s), rep(1 / v[1L + seq_len(s)], n - 1L)))
  Z <- matrix(0, length(ob), s * n)
  Z[cbind(seq_along(ob), s * (ob - 1L) + 1L)] <- 1
  pv <- solve(t(D) %*% W %*% D + crossprod(Z) / v[[1L]])
  m <- pv %*% crossprod(Z, y[ob]) / v[[1L]]
  i <- s * (seq_len(n) - 1L)
  list(smo = m[i + 1L], sse = sqrt(diag(pv)[i + 1L]),
       sslope = if (tr) m[i + 2L], ssse = if (tr) sqrt(diag(pv)[i + 2L]))
}

test_that("kalfl() smooths as the exact posterior of a diffuse start", {
  # 1e6 var(y) as the start variance cancelled in P - P N P: ssse at the
  # first two times was 0.76470 and 0.70675
  for (y in list(yk, c(NA, 48, NA, NA, 61, NA, 58, 63, NA, 66))) {
    k <- kalfl(y, "trend", var = c(9, 1, 0.1), h = 0)$states
    e <- kpost(y, c(9, 1, 0.1), TRUE)
    for (v in names(e)) expect_equal(k[[v]], e[[v]], tolerance = 1e-8)
    k <- kalfl(y, var = c(9, 2), h = 0)$states
    e <- kpost(y, c(9, 2), FALSE)
    expect_equal(k$smo, e$smo, tolerance = 1e-8)
    expect_equal(k$sse, e$sse, tolerance = 1e-8)
  }
  e <- kpost(yk, c(9, 1, 0.1), TRUE)
  expect_equal(e$ssse[1:2], c(0.67100, 0.60455), tolerance = 1e-5)
})

test_that("kalfl() refuses to estimate the variances of a constant series", {
  # every innovation is 0: the likelihood grows without bound in eps
  expect_error(kalfl(c(1, 1, 1, 1)),
               "`y` must not be constant when `var` is estimated")
  expect_error(kalfl(c(5, NA, 5, 5, 5, 5), "trend"),
               "`y` must not be constant when `var` is estimated")
})

test_that("kalfl() refuses what it cannot filter", {
  expect_error(kalfl("a"), "`y` must be numeric")
  expect_error(kalfl(c(1, Inf, 2)), "no infinite value")
  expect_error(kalfl(c(1, 2)), "at least 3 values")
  expect_error(kalfl(c(1, NA, NA, 3)), "at least 3 values that are not")
  expect_error(kalfl(c(1, 2, 3), "trend"), "at least 4 values")
  expect_error(kalfl(yk, var = c(0, 1)), "the first above 0")
  expect_error(kalfl(yk, var = c(1, 1, 1)), "`var` must be 2 numbers")
  expect_error(kalfl(yk, h = -1), "`h` must be between 0 and 1e+05",
               fixed = TRUE)
  expect_error(kalfl(yk, level = 1), "`level` must be one number in")
  expect_error(kalfl(yk, model = "arima"), "`model` must be one of")
})

xs <- c(1:20, 22, 25, 30)
ys <- sin(xs / 4) + ((xs * 7) %% 5) / 10

test_that("splfit() gives the fit of lm() on splines::ns()", {
  s <- splfit(ys, xs, newx = c(0, 17.5, 40))
  # splines 4.6.1, R 4.6.1: the knots, then fitted values 1, 5, 12, 23
  expect_equal(s$knots, c(2.1, 7.05, 12, 16.95, 24.7), tolerance = 1e-12)
  expect_equal(s$fit$fit[c(1, 5, 12, 23)],
               c(0.55341506786147, 1.12277493528333, 0.343062820277142,
                 0.928162585621024), tolerance = 1e-8)
  expect_equal(s$pred$fit, c(0.395086831406026, -0.748218109913929,
                             2.73533846414783), tolerance = 1e-8)
  expect_equal(s$pred$se, c(0.139779565379462, 0.0627226964658916,
                            0.299794100780904), tolerance = 1e-8)
  expect_equal(s$sigma, 0.157616940939975, tolerance = 1e-8)
  expect_equal(s$edf, 5, tolerance = 1e-12)
  expect_true(is.na(s$lambda))
  expect_null(s$gcv)
  tq <- stats::qt(0.975, 23 - 5)
  expect_equal(s$fit$hi - s$fit$fit, tq * s$fit$se, tolerance = 1e-12)
  expect_length(splfit(ys, xs, k = 3)$coef, 3L)
})

test_that("splfit() P-spline is the penalised algebra written out", {
  p <- splfit(ys, xs, "ps", nseg = 4, lambda = 2)
  # splines 4.6.1 splineDesign(), knots 1 + (-3:7) 29 / 4, at x = 8.3
  b <- splfit(ys, xs, "ps", nseg = 4, lambda = 2, newx = 8.3)
  bx <- c(0, 0.163242117347985, 0.666619268249347, 0.170138559733213,
          5.46694548088643e-08, 0, 0)
  expect_equal(b$pred$fit, sum(bx * p$coef), tolerance = 1e-10)
  # beta = (B'B + 2 D'D)^-1 B'y, B from the same recursion at the data
  bb <- .ebbsp(xs, 1, 30, 4)
  dd <- diff(diag(7), differences = 2)
  a <- crossprod(bb) + 2 * crossprod(dd)
  beta <- solve(a, crossprod(bb, ys))
  expect_equal(p$coef, drop(beta), tolerance = 1e-10)
  expect_equal(p$edf, sum(diag(bb %*% solve(a, t(bb)))), tolerance = 1e-10)
  # the basis sums to 1 inside the range
  expect_equal(rowSums(bb), rep(1, 23), tolerance = 1e-12)
  expect_equal(p$knots, 1 + (0:4) * 29 / 4, tolerance = 1e-12)
})

test_that("splfit() chooses lambda by GCV on the grid", {
  p <- splfit(ys, xs, "ps", nseg = 6)
  expect_identical(nrow(p$gcv), 49L)
  expect_equal(p$gcv$lambda, 10^seq(-4, 8, by = 0.25), tolerance = 1e-12)
  i <- which.min(p$gcv$gcv)
  expect_identical(p$lambda, p$gcv$lambda[[i]])
  expect_equal(p$gcv$gcv[[i]], 23 * sum((ys - p$fit$fit)^2) / (23 - p$edf)^2,
               tolerance = 1e-10)
  # a large lambda leaves a straight line: 2 degrees of freedom
  l <- splfit(ys, xs, "ps", nseg = 6, lambda = 1e10)
  expect_equal(l$edf, 2, tolerance = 1e-4)
  expect_equal(l$fit$fit, stats::fitted(stats::lm(ys ~ xs)),
               tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("splfit() refuses what it cannot fit", {
  expect_error(splfit(ys, xs[-1]), "one length")
  expect_error(splfit("a", xs), "`y` must be numeric")
  expect_error(splfit(ys, c(xs[-1], NA)), "`x` must be finite")
  expect_error(splfit(ys, xs, k = 8), "`k` must be between 3 and 7")
  expect_error(splfit(1:5, 1:5, k = 5), "more than 5 points")
  expect_error(splfit(1:10, rep(1:2, 5), k = 5), "too few distinct values")
  expect_error(splfit(ys, xs, "ps"), "more than 23 points")
  expect_error(splfit(ys, rep(1, 23), "ps", nseg = 4), "must not be constant")
  expect_error(splfit(ys, xs, "ps", nseg = 0), "`nseg` must be between")
  expect_error(splfit(ys, xs, "ps", nseg = 4, lambda = -1),
               "`lambda` must be at least 0")
  expect_error(splfit(ys, xs, "ps", nseg = 4, newx = 31), "within the range")
  expect_error(splfit(ys, c(1:4, 30:48), "ps", nseg = 10, lambda = 0),
               "the basis is singular")
  expect_error(splfit(ys, xs, newx = NA), "`newx` must be finite")
  expect_error(splfit(ys, xs, level = 0), "`level` must be one number in")
  expect_error(splfit(ys, xs, type = "gam"), "`type` must be one of")
})

set.seed(2)
nj <- 600
cell <- sample(c("a", "b", "c", "d"), nj, TRUE)
judge <- sample(paste0("J", 1:5), nj, TRUE)
dj <- rbinom(nj, 1, 0.3 + 0.1 * (judge == "J1") + 0.1 * (cell == "a"))

test_that("jdgdsp() test is the generalised CMH of mantelhaen.test()", {
  r <- jdgdsp(judge, dj, strata = cell)
  m <- stats::mantelhaen.test(table(judge, dj, cell))
  expect_equal(r$test$q, unname(m$statistic), tolerance = 1e-10)
  expect_identical(r$test$df, as.integer(m$parameter))
  expect_equal(r$test$p, m$p.value, tolerance = 1e-10)
  expect_true(is.na(r$test$pperm))
  expect_null(r$seed)
  # one stratum: (n - 1) / n times Pearson's chi-square of jmono()
  r0 <- jdgdsp(judge, dj)
  h <- jmono(judge, dj)$homog
  expect_equal(r0$test$q, h[["chisq"]] * (nj - 1) / nj, tolerance = 1e-10)
  expect_identical(r0$test$df, as.integer(h[["df"]]))
})

test_that("jdgdsp() gives the rates, effects and shrinkage by formula", {
  r <- jdgdsp(judge, dj, strata = cell)
  j <- r$judges
  ps <- tapply(dj, cell, mean)
  nn <- table(judge, cell)
  e <- unname(drop(nn %*% ps))
  v <- unname(drop(nn %*% (ps * (1 - ps)))) / j$n^2
  expect_identical(j$n, as.numeric(table(judge)))
  expect_equal(j$exp, e / j$n, tolerance = 1e-12)
  expect_equal(j$eff, (j$d - e) / j$n, tolerance = 1e-12)
  expect_equal(j$se, sqrt(v), tolerance = 1e-12)
  z <- stats::qnorm(0.975)
  p <- j$rate
  w <- (p + z^2 / (2 * j$n) - z * sqrt(p * (1 - p) / j$n +
                                         z^2 / (4 * j$n^2))) / (1 + z^2 / j$n)
  expect_equal(j$lo, w, tolerance = 1e-12)
  t2 <- max(0, mean(j$eff^2) - mean(v))
  expect_equal(r$spread$tau2, t2, tolerance = 1e-12)
  expect_equal(j$b, v / (v + t2), tolerance = 1e-12)
  expect_equal(j$shr, j$exp + (1 - j$b) * j$eff, tolerance = 1e-12)
  expect_equal(r$spread$range, diff(range(j$eff)), tolerance = 1e-12)
  expect_equal(r$spread$sdraw, sqrt(mean(j$eff^2)), tolerance = 1e-12)
})

test_that("jdgdsp() shrinks all the way when the judges do not differ", {
  d0 <- rep(c(0, 1), 300)
  jj <- rep(paste0("J", 1:3), each = 2, length.out = 600)
  r <- jdgdsp(jj, d0)
  expect_equal(r$test$q, 0, tolerance = 1e-12)
  expect_equal(r$spread$tau2, 0, tolerance = 1e-12)
  expect_equal(r$judges$b, rep(1, 3), tolerance = 1e-12)
  expect_equal(r$spread$rangeshr, 0, tolerance = 1e-12)
})

test_that("jdgdsp() permutes within strata from the seed", {
  a <- jdgdsp(judge, dj, strata = cell, nperm = 99, seed = 3)
  expect_identical(jdgdsp(judge, dj, strata = cell, nperm = 99, seed = 3), a)
  expect_identical(a$seed, 3)
  expect_gte(a$test$pperm, 0.01)
  expect_lte(a$test$pperm, 1)
  expect_equal(a$test$pperm * 100, round(a$test$pperm * 100), tolerance = 1e-12)
  # every decision alike in each stratum: no information, no test
  dd <- as.integer(cell == "a")
  n0 <- jdgdsp(judge, dd, strata = cell, nperm = 9, seed = 1)
  expect_identical(n0$test$df, 0)
  expect_true(is.na(n0$test$q))
  expect_true(is.na(n0$test$p))
  expect_true(is.na(n0$test$pperm))
})

test_that("jdgdsp() tests the gap between groups across judges", {
  g <- rep(c("x", "y"), 300)
  r <- jdgdsp(judge, dj, grp = g)
  gp <- r$gap
  expect_equal(gp$gap, gp$r2 - gp$r1, tolerance = 1e-12)
  vv <- gp$r1 * (1 - gp$r1) / gp$n1 + gp$r2 * (1 - gp$r2) / gp$n2
  w <- 1 / vv
  gb <- sum(w * gp$gap) / sum(w)
  q <- sum(w * (gp$gap - gb)^2)
  expect_equal(r$gaptest$q, q, tolerance = 1e-12)
  expect_identical(r$gaptest$df, 4)
  expect_equal(r$gaptest$pooled, gb, tolerance = 1e-12)
  expect_equal(r$gaptest$tau2,
               max(0, (q - 4) / (sum(w) - sum(w^2) / sum(w))),
               tolerance = 1e-12)
  # a judge with one group only has no gap; with one judge left, no test
  g1 <- ifelse(judge == "J1", rep(c("x", "y"), 300), "x")
  r1 <- jdgdsp(judge, dj, grp = g1)
  expect_true(all(is.na(r1$gap$gap[-1L])))
  expect_true(is.na(r1$gaptest$q))
  expect_identical(r1$gaptest$df, 0)
  g2 <- ifelse(judge %in% c("J1", "J2"), "x", "y")
  r2 <- jdgdsp(judge, dj, grp = g2)
  expect_true(all(is.na(r2$gap$gap)))
  expect_true(is.na(r2$gaptest$pooled))
})

test_that("jdgdsp() refuses what it cannot compare", {
  expect_error(jdgdsp(judge, dj, grp = rep("a", nj)), "exactly two groups")
  expect_error(jdgdsp(judge, dj + 1), "`d` must be 0 or 1")
  expect_error(jdgdsp(judge, dj[-1]), "`d` must be 0 or 1")
  expect_error(jdgdsp(judge, dj, strata = cell[-1]),
               "`strata` must have one label per value, 600")
  expect_error(jdgdsp(c(NA, judge[-1]), dj), "`judge` must be labels")
  expect_error(jdgdsp(judge, dj, nperm = -1), "`nperm` must be between")
  expect_error(jdgdsp(judge, dj, nperm = 9, seed = 2^31),
               "`seed` must be between")
  expect_error(jdgdsp(judge, dj, level = 2), "`level` must be one number in")
})
