# The formulas of the esta pages, from their definitions.

test_that("smlci: Wilson, Clopper-Pearson, AC, Jeffreys, Garwood, Byar", {
  x <- 3
  n <- 20
  z <- qnorm(0.975)
  p <- x / n
  w <- (p + z^2 / (2 * n) + c(-1, 1) * z *
          sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)
  r <- smlci(x, n)
  expect_equal(c(r$lo, r$hi), w, tolerance = 1e-12)
  r <- smlci(x, n, method = "cp")
  expect_equal(c(r$lo, r$hi), c(qbeta(0.025, x, n - x + 1),
                                qbeta(0.975, x + 1, n - x)),
               tolerance = 1e-10)
  nt <- n + z^2
  pt <- (x + z^2 / 2) / nt
  r <- smlci(x, n, method = "ac")
  expect_equal(c(r$lo, r$hi), pt + c(-1, 1) * z * sqrt(pt * (1 - pt) / nt),
               tolerance = 1e-12)
  r <- smlci(x, n, method = "jeffreys")
  expect_equal(c(r$lo, r$hi), qbeta(c(0.025, 0.975), x + 0.5, n - x + 0.5),
               tolerance = 1e-12)
  r <- smlci(x, n, method = "midp")
  expect_equal(0.5 * dbinom(x, n, r$lo) + pbinom(x, n, r$lo,
                                                  lower.tail = FALSE),
               0.025, tolerance = 1e-10)
  expect_equal(pbinom(x - 1, n, r$hi) + 0.5 * dbinom(x, n, r$hi), 0.025,
               tolerance = 1e-10)
  r <- smlci(4, expo = 2e4, per = 1e5)
  expect_equal(r$est, 4 / 2e4 * 1e5, tolerance = testthat_tolerance())
  expect_equal(c(r$lo, r$hi), qchisq(c(0.025, 0.975), c(8, 10)) / 2 /
                 2e4 * 1e5, tolerance = 1e-10)
  r <- smlci(4, method = "byar")
  expect_equal(c(r$lo, r$hi),
               c(4 * (1 - 1 / 36 - z / 6)^3,
                 5 * (1 - 1 / 45 + z / (3 * sqrt(5)))^3),
               tolerance = 1e-12)
})

test_that("mnarsn: mu(delta), its variance, tipping points, bounds", {
  y1 <- c(1, 0, 1, 1, NA, 0, 1, NA, 1, 0)
  y0 <- c(0, 0, 1, NA, 0, 1, 0, 0, NA, NA)
  y <- c(y1, y0)
  d <- rep(1:0, each = 10)
  dl <- c(-0.5, 0, 0.3)
  r <- mnarsn(y, d, delta = dl, lim = c(0, 1))
  o1 <- y1[!is.na(y1)]
  o0 <- y0[!is.na(y0)]
  p1 <- 8 / 10
  p0 <- 7 / 10
  e <- mean(o1) - mean(o0)
  v <- var(o1) / 8 + var(o0) / 7
  q <- p1 * (1 - p1) / 10
  cc <- 1 - p1
  expect_equal(r$tab$est, e + cc * dl, tolerance = 1e-14)
  expect_equal(r$tab$se, sqrt(v + q * dl^2), tolerance = 1e-14)
  z <- qnorm(0.975)
  qa <- cc^2 - z^2 * q
  qb <- 2 * cc * e
  qc <- e^2 - z^2 * v
  rt <- (-qb + c(-1, 1) * sqrt(qb^2 - 4 * qa * qc)) / (2 * qa)
  nn <- function(u, f) if (length(u)) f(u) else NA_real_
  expect_equal(unname(r$tip[["down"]]), nn(rt[rt < 0], max),
               tolerance = 1e-8)
  expect_equal(unname(r$tip[["up"]]), nn(rt[rt > 0], min), tolerance = 1e-8)
  b <- c(p1 * mean(o1) - (p0 * mean(o0) + (1 - p0)),
         p1 * mean(o1) + (1 - p1) - p0 * mean(o0))
  expect_equal(unname(r$bounds), b, tolerance = 1e-12)
  r2 <- mnarsn(y1, delta = 1)
  expect_equal(r2$tab$est, mean(o1) + (1 - p1), tolerance = 1e-14)
  expect_equal(r2$tab$se^2, var(o1) / 8 + p1 * (1 - p1) / 10,
               tolerance = 1e-14)
})

test_that("hjkipw: HT and Hajek means, effects and influence SEs", {
  set.seed(31)
  n <- 40
  e <- c(0.005, runif(n - 1, 0.2, 0.8))
  d <- c(0, rbinom(n - 1, 1, e[-1]))
  d[1:4] <- c(0, 1, 0, 1)
  y <- 1 + d + rnorm(n)
  r <- hjkipw(y, d, ps = e, trim = 0.01)
  ec <- pmin(pmax(e, 0.01), 0.99)
  w <- ifelse(d == 1, 1 / ec, 1 / (1 - ec))
  a1 <- d * w
  a0 <- (1 - d) * w
  h1 <- sum(a1 * y) / n
  h0 <- sum(a0 * y) / n
  j1 <- sum(a1 * y) / sum(a1)
  j0 <- sum(a0 * y) / sum(a0)
  ph <- (a1 * y - h1) - (a0 * y - h0)
  pj <- a1 * (y - j1) - a0 * (y - j0)
  expect_equal(r$est, c(h1, h0, h1 - h0, j1, j0, j1 - j0),
               tolerance = 1e-12)
  expect_equal(r$se[c(3, 6)], sqrt(c(sum(ph^2), sum(pj^2))) / n,
               tolerance = 1e-12)
  r <- hjkipw(y, d, ps = e, tgt = "att", trim = 0.01)
  n1 <- sum(d)
  b0 <- (1 - d) * ec / (1 - ec)
  t1 <- sum(d * y) / n1
  expect_equal(r$est[c(2, 5)], c(sum(b0 * y) / n1, sum(b0 * y) / sum(b0)),
               tolerance = 1e-12)
  pj <- d * (y - t1) - b0 * (y - sum(b0 * y) / sum(b0))
  expect_equal(r$se[6], sqrt(sum((pj / (n1 / n))^2)) / n, tolerance = 1e-12)
})

test_that("aipwx: the AIPW score with given nuisances, and fitted ones", {
  set.seed(32)
  n <- 50
  x <- rnorm(n)
  e <- plogis(0.4 * x)
  d <- rbinom(n, 1, e)
  y <- 2 + x + d + rnorm(n)
  m1 <- 3 + x
  m0 <- 2 + x
  r <- aipwx(y, d, ps = e, m1 = m1, m0 = m0, trim = 0.025)
  ec <- pmin(pmax(e, 0.025), 0.975)
  w <- ifelse(d == 1, 1 / ec, 1 / (1 - ec))
  p1 <- m1 + d * w * (y - m1)
  p0 <- m0 + (1 - d) * w * (y - m0)
  expect_equal(r$tab$est, c(mean(p1), mean(p0), mean(p1 - p0)),
               tolerance = 1e-12)
  expect_equal(r$tab$se, c(sd(p1), sd(p0), sd(p1 - p0)) / sqrt(n),
               tolerance = 1e-12)
  f <- aipwx(y, d, x = x)
  g1 <- lm(y ~ x, subset = d == 1)
  expect_equal(f$m1, unname(predict(g1, data.frame(x = x))),
               tolerance = 1e-8)
  gp <- glm(d ~ x, family = binomial)
  expect_equal(f$ps, unname(fitted(gp)), tolerance = 1e-7)
})

test_that("psmtch: k nearest on the logit and the Abadie-Imbens SE", {
  set.seed(33)
  n <- 30
  e <- runif(n, 0.15, 0.85)
  d <- rep(0:1, length.out = n)
  y <- 1 + 2 * e + d + rnorm(n)
  r <- psmtch(d, e, y, k = 2)
  l <- qlogis(e)
  tr <- which(d == 1)
  co <- which(d == 0)
  kw <- k2 <- numeric(n)
  dif <- numeric(length(tr))
  for (q in seq_along(tr)) {
    i <- tr[[q]]
    m <- co[order(abs(l[co] - l[i]))[1:2]]
    dif[q] <- y[i] - mean(y[m])
    kw[m] <- kw[m] + 1 / 2
    k2[m] <- k2[m] + 1 / 4
  }
  tau <- mean(dif)
  v <- sum((dif - tau)^2)
  for (j in co) {
    dd <- abs(l[co] - l[j])
    dd[co == j] <- Inf
    s2 <- (y[j] - y[co[which.min(dd)]])^2 / 2
    v <- v + (kw[j]^2 - k2[j]) * s2
  }
  expect_equal(r$res$est, tau, tolerance = 1e-12)
  expect_equal(r$res$se, sqrt(v) / length(tr), tolerance = 1e-12)
  expect_equal(r$w[co], kw[co], tolerance = testthat_tolerance())
  rc <- psmtch(d, e, y, k = 1, calip = 0.01)
  expect_equal(rc$width, 0.01 * sd(l), tolerance = testthat_tolerance())
  expect_true(all(rc$pairs$dist <= rc$width))
})

test_that("nbreg: the NB2 maximum, its expected-information SEs, LR", {
  y <- c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3)
  s <- rep(c(0, 1), 10)
  r <- nbreg(y, data.frame(s = s))
  b <- r$coef$est
  th <- r$theta
  mu <- exp(b[1] + b[2] * s)
  ll <- sum(lgamma(y + th) - lgamma(th) - lgamma(y + 1) +
              th * log(th / (th + mu)) + y * log(mu / (th + mu)))
  expect_equal(r$loglik, ll, tolerance = 1e-10)
  nll <- function(p) {
    m <- exp(p[1] + p[2] * s)
    -sum(dnbinom(y, size = exp(-p[3]), mu = m, log = TRUE))
  }
  o <- optim(c(b, log(r$alpha)), nll, method = "BFGS",
             control = list(reltol = 1e-14))
  expect_equal(-o$value, r$loglik, tolerance = 1e-8)
  X <- cbind(1, s)
  se <- sqrt(diag(solve(crossprod(X * (mu / (1 + r$alpha * mu)), X))))
  expect_equal(r$coef$se, unname(se), tolerance = 1e-8)
  expect_equal(r$coef$irr, exp(b), tolerance = testthat_tolerance())
  lp <- sum(dpois(y, exp(log(tapply(y, s, mean))[s + 1]), log = TRUE))
  expect_equal(r$llpois, lp, tolerance = 1e-8)
  expect_equal(r$plr, 0.5 * pchisq(2 * (ll - lp), 1, lower.tail = FALSE),
               tolerance = 1e-8)
})
