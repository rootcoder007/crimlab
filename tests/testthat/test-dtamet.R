# dtamet(): the marginal likelihood checked by brute-force grid
# integration, the maximum by perturbation, the Laplace fit against lme4's
# (stored in ref/dtamet.txt), quadrature nodes against the Golub-Welsch
# eigenproblem, and Zapf's estimator from eq. 21.12-21.15.

# simulated once from the model (muA 1.2, muB 1.8, sA 0.7, sB 0.5, rho -0.4)
tp <- c(46, 23, 73, 59, 67, 29, 30, 58, 62, 39)
fn <- c(16, 9, 13, 12, 9, 16, 20, 14, 18, 26)
tn <- c(79, 66, 82, 85, 79, 49, 48, 31, 71, 35)
fp <- c(32, 11, 19, 20, 27, 19, 5, 18, 14, 5)

brute <- function(cf) {
  # marginal log-likelihood by a 2D grid (trapezoid in effect: fine steps)
  sa <- sqrt(cf[["sA2"]])
  sb <- sqrt(cf[["sB2"]])
  r <- cf[["rho"]]
  ga <- seq(-8 * sa, 8 * sa, length.out = 801)
  gb <- seq(-8 * sb, 8 * sb, length.out = 801)
  da <- ga[2] - ga[1]
  db <- gb[2] - gb[1]
  q <- outer(ga^2 / sa^2, gb^2 / sb^2, "+") -
    2 * r * outer(ga / sa, gb / sb)
  phi <- exp(-q / (2 * (1 - r^2))) / (2 * pi * sa * sb * sqrt(1 - r^2))
  sum(vapply(seq_along(tp), function(i) {
    fa <- dbinom(tp[i], tp[i] + fn[i], plogis(cf[["muA"]] + ga))
    fb <- dbinom(tn[i], tn[i] + fp[i], plogis(cf[["muB"]] + gb))
    log(sum(outer(fa, fb) * phi) * da * db)
  }, 0))
}

test_that("dtamet Gauss-Hermite nodes", {
  # Golub and Welsch (1969): the nodes are the eigenvalues of the Jacobi
  # matrix of the Hermite polynomials (off-diagonal sqrt(k / 2)), the
  # weights sqrt(pi) times the squared first components of its unit
  # eigenvectors
  g <- .dtgh(11)
  j <- diag(0, 11)
  j[cbind(1:10, 2:11)] <- j[cbind(2:11, 1:10)] <- sqrt((1:10) / 2)
  e <- eigen(j, symmetric = TRUE)
  o <- order(e$values)
  expect_equal(g$x, e$values[o], tolerance = 1e-12)
  expect_equal(g$w, sqrt(pi) * e$vectors[1, o]^2, tolerance = 1e-12)
})

test_that("dtamet likelihood and maximum by brute force", {
  r <- dtamet(tp, fn, tn, fp, nq = 15)
  expect_true(r$conv)
  expect_equal(r$loglik, brute(r$coef), tolerance = 1e-7)
  for (k in c("muA", "muB")) for (h in c(-0.02, 0.02)) {
    cf <- r$coef
    cf[[k]] <- cf[[k]] + h
    expect_lt(brute(cf), r$loglik)
  }
  cf <- r$coef
  cf[["rho"]] <- cf[["rho"]] * 0.8
  expect_lt(brute(cf), r$loglik)
  expect_equal(r$se[["est"]], plogis(r$coef[["muA"]]),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$se[c("lo", "hi")]),
               plogis(r$coef[["muA"]] + c(-1, 1) * qnorm(0.975) *
                        r$se[["sterr"]]), tolerance = 1e-14)
  expect_equal(r$lrpos, r$se[["est"]] / (1 - r$sp[["est"]]),
      tolerance = testthat_tolerance())
  expect_equal(r$lrneg, (1 - r$se[["est"]]) / r$sp[["est"]],
      tolerance = testthat_tolerance())
  # quadrature converges in the number of nodes
  expect_equal(dtamet(tp, fn, tn, fp, nq = 7)$loglik, r$loglik,
               tolerance = 1e-6)
})

test_that("dtamet Laplace fit equals lme4's", {
  # glmer(nAGQ = 1) of lme4 on the studies in long form, stored in
  # ref/dtamet.txt by dev/ref/dtamet.R
  g <- refget("dtamet")
  r <- dtamet(tp, fn, tn, fp, nq = 1)
  expect_equal(unname(r$coef[1:2]), g$fix, tolerance = 1e-4)
  expect_equal(unname(r$coef[["sA2"]]), g$sA2, tolerance = 1e-3)
  expect_equal(r$loglik, g$ll, tolerance = 1e-5)
})

test_that("dtamet nonparametric estimator from eq. 21.12-21.15", {
  r <- dtamet(tp, fn, tn, fp, method = "np", level = 0.9)
  n1 <- tp + fn
  n0 <- tn + fp
  se <- sum(tp) / sum(n1)
  sp <- sum(tn) / sum(n0)
  m <- length(tp)
  v <- matrix(0, 2, 2)
  for (i in 1:m) {
    d <- c(tp[i] / sum(n1) - n1[i] / sum(n1)^2 * sum(tp),
           tn[i] / sum(n0) - n0[i] / sum(n0)^2 * sum(tn))
    v <- v + d %o% d
  }
  v <- m^2 / (m - 1) * v
  expect_equal(r$se[["est"]], se, tolerance = testthat_tolerance())
  expect_equal(r$sp[["est"]], sp, tolerance = testthat_tolerance())
  expect_equal(unname(r$vcov), v / m, tolerance = 1e-14)
  expect_equal(r$se[["lo"]], se - qnorm(0.95) * sqrt(v[1, 1] / m),
               tolerance = 1e-14)
  # each Y_i - S_i is (n1_i / n1) (Se_i - Se)
  expect_equal(r$vcov[1, 1],
               m / (m - 1) * sum((n1 / sum(n1) * (tp / n1 - se))^2),
               tolerance = 1e-14)
})

test_that("dtamet zero cells, order and refusals", {
  z <- dtamet(c(10, 0, 5, 8), c(0, 6, 2, 1), c(20, 15, 9, 0),
              c(1, 0, 3, 4))
  expect_true(is.finite(z$loglik))
  k <- c(3, 1, 6, 2, 5, 4, 10, 8, 9, 7)
  expect_equal(dtamet(tp[k], fn[k], tn[k], fp[k])$coef,
               dtamet(tp, fn, tn, fp)$coef, tolerance = 1e-6)
  e <- function(m, ...) expect_error(dtamet(...), m, fixed = TRUE)
  e("dtamet: every study must have positive and negative cases.",
    c(1, 0, 2), c(1, 0, 2), c(3, 3, 3), c(1, 1, 1))
  e("dtamet: method = \"ml\" needs at least 3 studies.", 1:2, 1:2, 1:2, 1:2)
  e("dtamet: method = \"np\" needs at least 2 studies.", 1, 1, 1, 1,
    method = "np")
  e("dtamet: `tp`, `fn`, `tn` and `fp` must have one count per study.",
    1:3, 1:3, 1:3, 1:2)
  e("dtamet: `fp` must be a whole number.", 1:3, 1:3, 1:3, c(1, 1.5, 1))
  e("dtamet: `nq` must be between 1 and 50.", tp, fn, tn, fp, nq = 60)
})
