# The formulas of the point-pattern and journey-to-crime pages (R/sp.R).

test_that("hvdist(), eqproj(), cgstat(), cgmedn() follow their help", {
  f <- cbind(lon = c(-79.4, 0), lat = c(43.7, 51.5))
  t <- cbind(lon = c(-73.6, 2.35), lat = c(45.5, 48.9))
  rd <- pi / 180
  hv <- function(a, b) {
    dp <- (b[2] - a[2]) * rd
    dl <- (b[1] - a[1]) * rd
    h <- sin(dp / 2)^2 + cos(a[2] * rd) * cos(b[2] * rd) * sin(dl / 2)^2
    2 * 6371008.8 * asin(sqrt(h))
  }
  expect_equal(hvdist(f, t), unname(c(hv(f[1, ], t[1, ]), hv(f[2, ], t[2, ]))),
               tolerance = 1e-10)
  p <- eqproj(-79.3, 43.7, lon0 = -79.4, lat0 = 43.6)
  l0 <- 43.6 * rd
  l <- 43.7 * rd
  dl <- 0.1 * rd
  k <- sqrt(2 / (1 + sin(l0) * sin(l) + cos(l0) * cos(l) * cos(dl)))
  expect_equal(c(p$x, p$y), 6371008.8 * k *
                 c(cos(l) * sin(dl), cos(l0) * sin(l) - sin(l0) * cos(l) *
                     cos(dl)), tolerance = 1e-10)
  x <- c(1, 3, 4, 8, 2)
  y <- c(2, 2, 5, 1, 7)
  w <- c(1, 2, 1, 1, 3)
  g <- cgstat(cbind(x, y), w = w, k = 1)
  mx <- sum(w * x) / sum(w)
  expect_equal(unname(g["mx"]), mx, tolerance = testthat_tolerance())
  expect_equal(unname(g["sx"]), sqrt(sum(w * (x - mx)^2) / (sum(w) - 1)),
      tolerance = testthat_tolerance())
  expect_equal(unname(cgmedn(cbind(x, y))), c(median(x), median(y)),
      tolerance = testthat_tolerance())
})

test_that("webpt(), sdell(), cvhull(), nnidx() follow their help", {
  x <- c(1, 3, 4, 8, 2)
  y <- c(2, 2, 5, 1, 7)
  wp <- webpt(cbind(x, y))
  obj <- function(c) sum(sqrt((x - c[1])^2 + (y - c[2])^2))
  expect_equal(unname(wp["obj"]), obj(wp[c("x", "y")]), tolerance = 1e-12)
  o <- optim(c(mean(x), mean(y)), obj, control = list(reltol = 1e-14))
  expect_lte(wp[["obj"]], o$value + 1e-8)
  e <- sdell(cbind(x, y), k = 1)
  S <- cov(cbind(x, y))
  ev <- eigen(S, symmetric = TRUE)$values
  expect_equal(unname(e[c("a", "b")]), sqrt(ev), tolerance = 1e-12)
  h <- cvhull(cbind(c(0, 2, 2, 0, 1), c(0, 0, 3, 3, 1)))
  expect_equal(h$area, 6, tolerance = testthat_tolerance())
  expect_equal(h$perim, 10, tolerance = testthat_tolerance())
  set.seed(2)
  px <- runif(50)
  py <- runif(50)
  r <- nnidx(px, py, win = c(0, 1, 0, 1))
  d <- as.matrix(dist(cbind(px, py)))
  diag(d) <- Inf
  rbar <- mean(apply(d, 1, min))
  expect_equal(r$order$ratio[1], rbar / (0.5 / sqrt(50)), tolerance = 1e-12)
})

test_that("ripk(), fzmode(), kmpart(), stacel() follow their help", {
  set.seed(3)
  x <- runif(30)
  y <- runif(30)
  d <- as.matrix(dist(cbind(x, y)))
  r <- ripk(x, y, win = c(0, 1, 0, 1), r = c(0.1, 0.2), corr = "none")
  kk <- vapply(c(0.1, 0.2), function(s) sum(d[row(d) != col(d)] <= s),
      FUN.VALUE = 0) /
    (30 * 29)
  expect_equal(r$k, kk, tolerance = 1e-12)
  expect_equal(r$l, sqrt(kk / pi), tolerance = 1e-12)
  expect_equal(fzmode(x, y, r = 0.15), as.integer(rowSums(d <= 0.15)),
      tolerance = testthat_tolerance())
  km <- kmpart(x, y, k = 3, seed = 2)
  cen <- as.matrix(km$cen[c("x", "y")])
  near <- apply(cbind(x, y), 1, function(p) {
    which.min(colSums((t(cen) - p)^2))
  })
  if (km$fit[["conv"]] == 1) expect_equal(km$cl, near,
      tolerance = testthat_tolerance())
  sc <- stacel(x, y, win = c(0, 1, 0, 1), nx = 3, ny = 3, r = 0.3,
               top = 2, minpts = 2)
  expect_true(all(is.na(sc$cl) | sc$cl >= 1))
})

test_that("mantst(), stmavg(), jtdecay(), jtsurf() follow their help", {
  set.seed(4)
  x <- runif(20)
  y <- runif(20)
  tt <- runif(20, 0, 30)
  m <- mantst(x, y, t = tt, nsim = 0)
  a <- as.vector(dist(cbind(x, y)))
  b <- as.vector(dist(tt))
  expect_equal(unname(m["r"]), cor(a, b), tolerance = 1e-12)
  s <- stmavg(x, y, t = tt, span = 5)
  o <- order(tt)
  q <- match(1, o)
  win <- o[max(1, q - 2):min(20, q + 2)]
  expect_equal(s$mx[1], mean(x[win]), tolerance = 1e-14)
  dd <- c(0, 1, 2.5)
  expect_equal(jtdecay(dd, "negexp", c(2, 0.5)), 2 * exp(-0.5 * dd),
      tolerance = testthat_tolerance())
  su <- jtsurf(c(2, 3, 4), c(2, 4, 3), win = c(0, 6, 0, 6), nx = 6, ny = 6,
               type = "negexp", par = c(1, 0.5))
  cx <- seq(0.5, 5.5, 1)
  S <- outer(cx, cx, Vectorize(function(u, v) {
    sum(exp(-0.5 * sqrt((u - c(2, 3, 4))^2 + (v - c(2, 4, 3))^2)))
  }))
  expect_equal(su$raw, S, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(su$prob, S / sum(S), tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("jtcal(), jtacc(), bjtc() follow their help", {
  d <- c(0.5, 1, 2, 4)
  f <- jtcal(d, t = 1.5, h = 0.8, refl = FALSE)
  expect_equal(f, mean(dnorm((1.5 - d) / 0.8)) / 0.8, tolerance = 1e-12)
  pr <- matrix(c(0.1, 0.3, 0.3, 0.05, 0.2, 0.05), 3)
  a <- jtacc(pr, win = c(0, 3, 0, 2), base = c(1.5, 0.5))
  ph <- pr[2, 1]
  expect_equal(unname(a[c("hitbest", "hitworst")]),
               c((1 + sum(pr > ph)) / 6, sum(pr >= ph) / 6),
                   tolerance = testthat_tolerance())
  od <- matrix(c(5, 1, 0, 2, 4, 1, 0, 1, 6), 3)
  b <- bjtc(c(0.5, 0.3, 0.2), od, dest = 2)
  expect_equal(b$po, rowSums(od) / sum(od), tolerance = 1e-14)
})
