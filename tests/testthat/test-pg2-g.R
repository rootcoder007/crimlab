# The formulas of the help pages of R/gensw.R, R/glsmch.R, R/gmmubm.R,
# R/gol.R, R/hapmp.R, R/hsacc.R, R/hsper.R and R/hwex.R, computed from
# their definitions in plain R and compared with the functions.

test_that("gensw() scores, weights, ess, smd and Tipton's index", {
  set.seed(4)
  n <- 300
  d <- data.frame(a = rnorm(n), b = runif(n))
  d$s <- rbinom(n, 1, plogis(-0.5 + 0.8 * d$a - d$b))
  r <- gensw(d, "s", c("a", "b"), target = "transport", trim = 0.01,
             bins = 5)
  f <- stats::glm(s ~ a + b, binomial, d)
  e <- pmin(0.99, pmax(0.01, fitted(f)))
  expect_equal(unname(r$ps), unname(e), tolerance = 1e-8)
  w <- ifelse(d$s == 1, (1 - e) / e, 0)
  expect_equal(unname(r$w), unname(w), tolerance = 1e-8)
  w1 <- w[d$s == 1]
  expect_equal(r$diag[["ess"]], sum(w1)^2 / sum(w1^2), tolerance = 1e-8)
  l <- stats::qlogis(e)
  tg <- d$s == 0
  expect_equal(r$diag[["smd"]],
               (mean(l[!tg]) - mean(l[tg])) / stats::sd(l[tg]),
               tolerance = 1e-8)
  b <- pmin(floor((e - min(e)) / (max(e) - min(e)) * 5) + 1, 5)
  f1 <- tabulate(b[!tg], 5) / sum(!tg)
  ft <- tabulate(b[tg], 5) / sum(tg)
  expect_equal(r$diag[["gindex"]], sum(sqrt(f1 * ft)), tolerance = 1e-8)
})

test_that("glsmch() ASTM interval and Hotelling's T2", {
  k <- cbind(a = c(10, 10.4, 9.8, 10.1), b = c(5, 5.2, 4.9, 5.1))
  r <- rbind(c(10.3, 5.0), c(10.6, 5.3), c(10.2, 5.1))
  a <- glsmch(k, colMeans(r), log = FALSE)
  s <- pmax(0.03 * colMeans(k), apply(k, 2, stats::sd))
  expect_equal(a$tab$lo, unname(colMeans(k) - 4 * s), tolerance = 1e-12)
  expect_equal(a$tab$hi, unname(colMeans(k) + 4 * s), tolerance = 1e-12)
  t <- glsmch(k, r, mthd = "t2", log = FALSE)
  m <- 4
  n <- 3
  sp <- ((m - 1) * stats::cov(k) + (n - 1) * stats::cov(r)) / (m + n - 2)
  dd <- colMeans(k) - colMeans(r)
  t2 <- m * n / (m + n) * drop(t(dd) %*% solve(sp, dd))
  f <- (m + n - 2 - 1) / ((m + n - 2) * 2) * t2
  expect_equal(t$t2[["stat"]], t2, tolerance = 1e-10)
  expect_equal(t$t2[["p"]], stats::pf(f, 2, m + n - 3, lower.tail = FALSE),
               tolerance = 1e-10)
})

test_that("gmmubm() adaptation and score from the returned UBM", {
  set.seed(1)
  bg <- matrix(rnorm(600), 300, 2)
  kn <- matrix(rnorm(80, 0.5), 40, 2)
  q <- matrix(rnorm(40, 0.5), 20, 2)
  # 200 EM steps on this small sample stop short of the tolerance (warned)
  r <- suppressWarnings(gmmubm(bg, kn, q, g = 2, seed = 3))
  u <- r$ubm
  dens <- function(x, mu) {
    vapply(1:2, function(g) {
      u$w[g] * stats::dnorm(x[, 1], mu[g, 1], sqrt(u$var[g, 1])) *
        stats::dnorm(x[, 2], mu[g, 2], sqrt(u$var[g, 2]))
    }, numeric(nrow(x)))
  }
  pk <- dens(kn, u$mu)
  gam <- pk / rowSums(pk)
  ng <- colSums(gam)
  al <- ng / (ng + 16)
  mk <- al * (t(gam) %*% kn) / ng + (1 - al) * u$mu
  expect_equal(r$alpha, al, tolerance = 1e-8)
  expect_equal(unname(r$mu), unname(mk), tolerance = 1e-8)
  s <- mean(log(rowSums(dens(q, mk)) / rowSums(dens(q, u$mu))))
  expect_equal(r$score, s, tolerance = 1e-8)
})

test_that("gologt() maximises the stated cumulative likelihood", {
  set.seed(8)
  n <- 300
  d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
  u <- runif(n)
  d$risk <- 1 + (u < plogis(0.5 + 0.8 * d$race)) +
    (u < plogis(-1 + 0.1 * d$race - 0.3 * d$age))
  g <- gologt(d, "risk", c("race", "age"), par = "age")
  nll <- function(b) {
    e1 <- b[1] + b[3] * d$race + b[5] * d$age
    e2 <- b[2] + b[4] * d$race + b[5] * d$age
    p <- cbind(1 - plogis(e1), plogis(e1) - plogis(e2), plogis(e2))
    -sum(log(p[cbind(seq_len(n), d$risk)]))
  }
  # the reference search steps through cut points out of order (NaN logs)
  o <- suppressWarnings(stats::optim(c(0.5, -1, 0.5, 0, 0), nll,
                                     method = "BFGS",
                                     control = list(reltol = 1e-14,
                                                    maxit = 1000)))
  expect_equal(g$fit[["loglik"]], -o$value, tolerance = 1e-6)
  est <- g$coef$est
  expect_equal(est, o$par, tolerance = 1e-3)
})

test_that("hapmp() three estimates of pi and theta + (1 - theta) pi", {
  r <- hapmp(c(0, 3), 500, theta = 1e-3, mthd = "aug")
  expect_equal(r$pi, c(1, 4) / 501, tolerance = testthat_tolerance())
  expect_equal(r$mp, 1e-3 + (1 - 1e-3) * c(1, 4) / 501, tolerance = 1e-14)
  expect_equal(r$lr, 1 / r$mp, tolerance = 1e-14)
  c1 <- hapmp(c(0, 3), 500, mthd = "cp", level = 0.95)
  expect_equal(c1$pi, c(1 - 0.05^(1 / 500), stats::qbeta(0.95, 4, 497)),
               tolerance = 1e-12)
  expect_equal(hapmp(3, 500, mthd = "count")$pi, 3 / 500,
      tolerance = testthat_tolerance())
})

test_that("hsacc() hit rate, PAI, PEI and RRI", {
  pred <- c(9, 8, 7, 6, 5, 4, 3, 2)
  obs <- c(3, 0, 5, 1, 0, 2, 0, 1)
  prev <- c(4, 1, 2, 1, 1, 1, 1, 1)
  r <- hsacc(pred, obs, top = 0.25, prev = prev)
  n <- 3
  expect_equal(r$hit, n / 12, tolerance = testthat_tolerance())
  expect_equal(r$pai, (n / 12) / 0.25, tolerance = testthat_tolerance())
  expect_equal(r$pei, n / 8, tolerance = testthat_tolerance())
  expect_equal(r$rri, (n / 5) / (12 / 12), tolerance = testthat_tolerance())
})

test_that("hsper() hot cells and Jaccard overlap", {
  x <- c(0.5, 0.5, 0.5, 1.5, 2.5, 0.5, 1.5, 1.5, 2.5)
  y <- rep(0.5, 9)
  p <- c(1, 1, 1, 1, 1, 2, 2, 2, 2)
  h <- hsper(x, y, p, cell = 1, top = 0.3, org = c(0, 0))
  # three active cells, k = 1: period 1 cell (0, 0), period 2 cell (1, 0)
  expect_equal(h$k, 1, tolerance = testthat_tolerance())
  expect_equal(h$periods$jacc, c(NA, 0), tolerance = testthat_tolerance())
  expect_equal(h$periods$hotshr, c(3 / 5, 2 / 4),
      tolerance = testthat_tolerance())
})

test_that("hwex() two-allele exact p-value from Levene's probabilities", {
  g <- data.frame(locus = "L", a1 = c(rep(1, 6), rep(1, 2), rep(2, 4)),
                  a2 = c(rep(1, 6), rep(2, 2), rep(2, 4)))
  r <- hwex(g)
  n <- 12
  na <- 2 * 6 + 2
  nb <- 2 * n - na
  pr <- function(h) {
    naa <- (na - h) / 2
    nbb <- (nb - h) / 2
    exp(lfactorial(n) + lfactorial(na) + lfactorial(nb) + h * log(2) -
          lfactorial(2 * n) - lfactorial(naa) - lfactorial(nbb) -
          lfactorial(h))
  }
  hs <- seq(na %% 2, min(na, nb), by = 2)
  ps <- vapply(hs, pr, 0)
  expect_equal(sum(ps), 1, tolerance = 1e-12)
  pv <- sum(ps[ps <= pr(2) * (1 + 1e-7)])
  expect_equal(r$tab$p, pv, tolerance = 1e-12)
  expect_identical(r$tab$mthd, "exact")
})
