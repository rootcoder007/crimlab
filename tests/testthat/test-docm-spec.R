# Formulas of the forensic and reporting helpers recomputed from their
# definitions.

test_that("rptc() flags units with a qualifying record every year", {
  u <- c("a", "a", "b", "b", "b", "c", "c", "c")
  yr <- c(2020, 2021, 2020, 2021, 2021, 2020, 2021, 2019)
  rp <- c(12, 12, 12, 6, 12, 12, 11, 12)
  r <- rptc(u, yr, rp, 2020, 2021)
  ref <- vapply(sort(unique(u)), function(k) {
    all(vapply(2020:2021, function(t) any(u == k & yr == t & rp >= 12),
               TRUE))
  }, TRUE)
  expect_identical(r$const, unname(ref))
})

test_that("tfrp() is the Poisson mixture of its help", {
  p0 <- c(80, 0, 0.5, 0.05, 0.4, 0.4, 0.1, 0.1, 0.3, 0.3, 0.05, 0.05,
          0.6, 0.6, 3, 3, 0.5)
  s <- 0.6 * ((1 - 0.05) * 0.6 * 0.7 * 0.7 + 0.05 * 0.9 * 0.95 * 0.95)
  q <- tfrp(p0, deffect = FALSE, ymax = 8, nsim = 1)
  expect_equal(q$prob$p, dpois(0:8, 80 * s), tolerance = 1e-10)
  expect_identical(q$prob$se, rep(0, 9))
  p1 <- p0
  p1[2] <- 30
  q1 <- tfrp(p1, deffect = FALSE, ymax = 4, nsim = 1)
  ref <- vapply(0:4, function(y) {
    integrate(function(x) dpois(y, abs(x) * s) * dnorm(x, 80, 30),
              -Inf, Inf, rel.tol = 1e-10)$value
  }, 0)
  expect_equal(q1$prob$p, ref, tolerance = 1e-7)
})

test_that("lwss() reproduces stats::lowess() in input order", {
  set.seed(16)
  x <- runif(40)
  y <- sin(5 * x) + rnorm(40, sd = 0.2)
  o <- order(x)
  l <- stats::lowess(x, y, f = 0.4, iter = 2)
  r <- lwss(x, y, f = 0.4, iter = 2)
  expect_equal(r[o], l$y, tolerance = 1e-12)
})

test_that("chmb() statistic is the standardised rank sum of its help", {
  rs <- function(sv, dv) {
    rk <- rank(c(sv, dv))
    n <- length(sv)
    m <- length(dv)
    nt <- n + m
    v <- n * m / (nt * (nt - 1)) * sum(rk^2) -
      n * m * (nt + 1)^2 / (4 * (nt - 1))
    (sum(rk[seq_len(n)]) - n * (nt + 1) / 2) / sqrt(v)
  }
  set.seed(17)
  m <- cumsum(rnorm(400))
  a <- m[1:300] + rnorm(300, sd = 0.2)
  b <- m[31:330] + rnorm(300, sd = 0.2)
  det <- function(v) {
    n <- length(v)
    y <- v[max(round(0.01 * n), 1):round(0.99 * n)]
    k <- length(y)
    y - stats::lowess(seq_len(k), y, f = 0.25, iter = 3,
                      delta = 0.01 * (k - 1))$y
  }
  y1 <- det(a)
  y2 <- det(b)
  wo <- 60
  wv <- 15
  win <- function(y, w) {
    z <- vapply(seq_len(length(y) - w + 1), function(i) {
      u <- y[i:(i + w - 1)]
      (u - mean(u)) / sqrt(sum((u - mean(u))^2))
    }, numeric(w))
    z
  }
  cr <- crossprod(win(y1, wo), win(y2, wo))
  bi <- min(which(apply(cr, 1, max) == max(cr)))
  bj <- min(which(cr[bi, ] == max(cr)))
  wc <- function(r, c) cor(y2[r:(r + wv - 1)], y1[c:(c + wv - 1)])
  nr <- length(y2) - wv + 1
  nc <- length(y1) - wv + 1
  sv <- dv <- numeric(0)
  r <- bj + wo - wv
  c <- bi + wo - wv
  while (r + wv < nr && c + wv < nc) {
    r <- r + wv
    c <- c + wv
    sv <- c(sv, wc(r, c))
  }
  r <- bj
  c <- bi
  while (r - wv > 0 && c - wv > 0) {
    r <- r - wv
    c <- c - wv
    sv <- c(sv, wc(r, c))
  }
  r <- bj + wo - wv
  c <- bi
  while (r + wv < nr && c - wv > 0) {
    r <- r + wv
    c <- c - wv
    dv <- c(dv, wc(r, c))
  }
  r <- bj
  c <- bi + wo - wv
  while (r - wv > 0 && c + wv < nc) {
    r <- r - wv
    c <- c + wv
    dv <- c(dv, wc(r, c))
  }
  r <- chmb(a, b, wopt = wo, wval = wv)
  expect_equal(unname(r[c("nsame", "ndiff")]), c(length(sv), length(dv)),
      tolerance = testthat_tolerance())
  expect_equal(unname(r["u"]), rs(sv, dv), tolerance = 1e-10)
  expect_equal(unname(r["p"]), pnorm(unname(r["u"]), lower.tail = FALSE),
               tolerance = 1e-12)
  # the standardisation on given correlations, with ties
  sv <- c(0.9, 0.8, 0.8, 0.7)
  dv <- c(0.1, 0.8, -0.2)
  z <- rs(sv, dv)
  w <- wilcox.test(sv, dv, exact = FALSE, correct = FALSE)
  expect_equal(2 * pnorm(-abs(z)), w$p.value, tolerance = 1e-12)
})
