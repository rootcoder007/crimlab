# Tests of R/dynprb.R (moved here from test-evt.R).

# Freireich et al. (1963): weeks in remission, 6-MP against placebo
gh <- data.frame(
  t = c(6, 6, 6, 7, 10, 13, 16, 22, 23, 6, 9, 10, 11, 17, 19, 20, 25, 32,
        32, 34, 35, 1, 1, 2, 2, 3, 4, 4, 5, 5, 8, 8, 8, 8, 11, 11, 12, 12,
        15, 17, 22, 23),
  e = c(rep(1, 9), rep(0, 12), rep(1, 21)),
  g = rep(c("drug", "placebo"), c(21, 21)),
  stringsAsFactors = FALSE
)

# a panel with state dependence g, a covariate related to the person's
# effect (sd sg), and the first outcome drawn with no lag
dpsim <- function(n, nt, g = 0.5, b = -0.4, sg = 0.8, seed = 1) {
  set.seed(seed)
  a <- rnorm(n, 0, sg)
  d <- data.frame(id = rep(seq_len(n), each = nt),
                  wave = rep(seq_len(nt), n))
  d$x <- rnorm(n * nt) + 0.3 * a[d$id]
  e <- rnorm(n * nt)
  d$y <- 0
  for (i in seq_len(nrow(d))) {
    lag <- if (d$wave[i] == 1) 0 else d$y[i - 1]
    d$y[i] <- as.numeric(-0.5 + g * lag + b * d$x[i] + a[d$id[i]] +
                           e[i] > 0)
  }
  d
}

dpd <- dpsim(150, 5, seed = 21)

test_that("dynprb: the fit is glmer's random-intercept probit", {
  r <- dynprb(dpd, "id", "y", "wave", "x", nq = 20)
  expect_s3_class(r, "dynprb")
  expect_identical(r$coef$term,
                   c("lag", "x", "(Intercept)", "y0", "m.x", "sigma"))
  # lme4's glmer(y ~ lag + x + y0 + mx + (1 | id), binomial("probit"),
  # nAGQ = 12), three optimisers agreeing to 2e-5
  expect_equal(r$coef$est, c(0.433307060486581, -0.498546203890615,
                             -0.824921498502049, 0.766082877860971,
                             0.40838947378551, 1.09213432928866),
               tolerance = 5e-5)
  expect_equal(r$stat[["loglik"]], -319.925815633335, tolerance = 1e-6)
  # stats::glm(binomial("probit")) on the same columns
  expect_equal(r$pool$est, c(1.15933405208937, -0.382261886303593,
                             -0.784781687492074, 0.16088821202184,
                             0.315170358040134), tolerance = 1e-6)
  expect_equal(r$stat[["loglik0"]], -333.852324252879, tolerance = 1e-10)
  # this implementation, 20 points
  expect_equal(r$coef$est, c(0.433299259322623, -0.498547578680208,
                             -0.824922275153308, 0.766089622386803,
                             0.408390256732497, 1.09214643887735),
               tolerance = 1e-7)
  expect_equal(r$coef$se, c(0.195853232404682, 0.0855843709619673,
                            0.153255802657194, 0.280658120911839,
                            0.211778978523066, 0.188965372470601),
               tolerance = 1e-6)
  expect_equal(r$coef$rse, c(0.19919822054514, 0.0848716470155194,
                             0.151616721015286, 0.289419462544439,
                             0.206104816308541, 0.176136543358036),
               tolerance = 1e-6)
  s <- r$stat
  expect_equal(s[["lr"]], 2 * (s[["loglik"]] - s[["loglik0"]]),
      tolerance = testthat_tolerance())
  expect_equal(s[["plr"]], pchisq(s[["lr"]], 1, lower.tail = FALSE) / 2,
      tolerance = testthat_tolerance())
  expect_equal(s[["rho"]], s[["sigma"]]^2 / (1 + s[["sigma"]]^2),
      tolerance = testthat_tolerance())
  expect_identical(unname(s[c("conv", "n", "nobs", "ndrop", "nq")]),
                   c(1, 150, 600, 0, 20))
  expect_lt(s[["qchk"]], 1e-5)
  expect_true(is.na(r$coef$z[6L]))
  expect_equal(r$coef$lo, r$coef$est - qnorm(0.975) * r$coef$se,
      tolerance = testthat_tolerance())
  expect_equal(unname(r$ape[c("est", "se", "pool")]),
               c(0.10657601082937, 0.0549276628152678, 0.41370227571618),
               tolerance = 1e-6)
  expect_output(print(r), "dynprb: 150 persons, 600 person-periods")
})

test_that("dynprb: likelihood, derivatives, quadrature", {
  r <- dynprb(dpd, "id", "y", "wave", "x")
  # the average partial effect from its definition
  b <- r$coef$est
  e <- dpd[dpd$wave > 1, ]
  e$y0 <- dpd$y[dpd$wave == 1][e$id]
  e$mx <- ave(e$x, e$id)
  m <- b[3L] + b[2L] * e$x + b[4L] * e$y0 + b[5L] * e$mx
  sc <- sqrt(1 + b[6L]^2)
  expect_equal(r$ape[["est"]], mean(pnorm((b[1L] + m) / sc) -
                                      pnorm(m / sc)), tolerance = 1e-12)
  # the likelihood by brute force: stats::integrate() per person
  lag <- dpd$y[dpd$wave < 5]
  eta <- b[1L] * lag + m
  q <- 2 * e$y - 1
  ll <- sum(vapply(split(seq_along(q), e$id), function(i) {
    f <- function(u) {
      vapply(u, function(v) prod(pnorm(q[i] * (eta[i] + b[6L] * v))), 0) *
        dnorm(u)
    }
    log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-10)$value)
  }, 0))
  expect_equal(r$stat[["loglik"]], ll, tolerance = 1e-7)
  # doubling the points leaves the estimates where they are
  r2 <- dynprb(dpd, "id", "y", "wave", "x", nq = 24)
  expect_equal(r2$coef$est, r$coef$est, tolerance = 1e-4)
  expect_equal(r2$stat[["loglik"]], r$stat[["loglik"]], tolerance = 1e-7)
  # too few points are reported
  expect_warning(dynprb(dpd, "id", "y", "wave", "x", nq = 2),
                 "dynprb: with 4 quadrature points an estimate moves")
  # the order of the rows and the labels of the persons do not matter
  o <- order(sin(seq_len(nrow(dpd))))
  p <- dpd[o, ]
  p$id <- paste0("p", p$id)
  p$wave <- 2000 + 2 * p$wave
  rp <- dynprb(p, "id", "y", "wave", "x")
  expect_equal(rp$coef, r$coef, tolerance = 1e-8)
  expect_equal(rp$stat, r$stat, tolerance = 1e-8)
})

test_that("dynprb: recovers the parameters, and none where there is none", {
  est <- vapply(1:12, function(s) {
    r <- dynprb(dpsim(250, 6, seed = 300 + s), "id", "y", "wave", "x")
    c(r$coef$est[1:2], r$stat[["conv"]], r$pool$est[1L])
  }, numeric(4))
  expect_identical(est[3L, ], rep(1, 12L))
  # truth 0.5 and -0.4; the pooled probit takes heterogeneity for
  # state dependence
  expect_lt(abs(mean(est[1L, ]) - 0.5), 0.08)
  expect_lt(abs(mean(est[2L, ]) + 0.4), 0.04)
  expect_gt(mean(est[4L, ]), 0.7)
  # no state dependence: the lag coefficient is near 0, the pooled one not
  r0 <- dynprb(dpsim(600, 6, g = 0, seed = 9), "id", "y", "wave", "x")
  expect_lt(abs(r0$coef$est[1L]), 2.5 * r0$coef$se[1L])
  expect_gt(r0$pool$est[1L], 0.25)
  expect_lt(r0$ape[["est"]], r0$ape[["pool"]] / 2)
  # no heterogeneity: sigma near 0, the test does not reject
  r1 <- dynprb(dpsim(300, 6, sg = 0, seed = 77), "id", "y", "wave", "x")
  expect_lt(r1$stat[["sigma"]], 0.45)
  expect_gt(r1$stat[["plr"]], 0.05)
  expect_gte(r1$stat[["lr"]], 0)
})

test_that("dynprb: gaps, unbalanced panels, columns left out", {
  d <- dpd
  # person 1 misses wave 3; person 2 enters at wave 3; person 3 has an
  # unobserved outcome at wave 4; person 4 is seen once
  d <- d[!(d$id == 1 & d$wave == 3), ]
  d <- d[!(d$id == 2 & d$wave < 3), ]
  d$y[d$id == 3 & d$wave == 4] <- NA
  d <- d[!(d$id == 4 & d$wave > 1), ]
  r <- dynprb(d, "id", "y", "wave", "x")
  # rows: 146 whole persons x 4, person 1: waves 2 and 5, person 2:
  # waves 4 and 5, person 3: waves 2 and 3, person 4: none
  expect_identical(unname(r$stat[c("n", "nobs", "ndrop")]),
                   c(149, 146 * 4 + 2 + 2 + 2, 1))
  expect_identical(r$stat[["conv"]], 1)
  # a missing covariate drops its row only
  d2 <- dpd
  d2$x[d2$id == 5 & d2$wave == 2] <- NA
  expect_identical(dynprb(d2, "id", "y", "wave", "x")$stat[["nobs"]], 599)
  # no covariates
  n0 <- dynprb(dpd, "id", "y", "wave")
  expect_identical(n0$coef$term, c("lag", "(Intercept)", "y0", "sigma"))
  # a covariate that does not change over time: its mean is left out
  d3 <- dpd
  d3$male <- as.numeric(d3$id %% 2 == 0)
  r3 <- dynprb(d3, "id", "y", "wave", c("x", "male"))
  expect_identical(r3$coef$term, c("lag", "x", "male", "(Intercept)",
                                   "y0", "m.x", "sigma"))
  expect_match(r3$notes, "m.male is constant or a combination")
  expect_output(print(r3), "note: m.male")
  # a logical outcome
  d4 <- dpd
  d4$y <- d4$y == 1
  expect_equal(dynprb(d4, "id", "y", "wave", "x")$coef,
               dynprb(dpd, "id", "y", "wave", "x")$coef,
                   tolerance = testthat_tolerance())
})

test_that("dynprb: refusals", {
  d <- dpd
  bad <- function(msg, ...) {
    expect_error(dynprb(...), paste0("^dynprb: .*", msg))
  }
  bad("`d` must be a data frame", list(1), "id", "y", "wave")
  bad("`d` has no rows", d[0, ], "id", "y", "wave")
  bad("`id` must be one piece of text", d, 1, "y", "wave")
  bad("no column named who", d, "who", "y", "wave")
  bad("no column named z", d, "id", "y", "wave", "z")
  bad("`x` must be distinct column names", d, "id", "y", "wave",
      c("x", "x"))
  bad("`x` must not name the `id`, `time` or `y` column", d, "id", "y",
      "wave", "y")
  bad("`time` must name a column of numbers", transform(d, wave = "a"),
      "id", "y", "wave")
  bad("`time` must hold at least two periods", d[d$wave == 1, ], "id",
      "y", "wave")
  bad("`time` must be equally spaced periods",
      transform(d, wave = ifelse(wave == 5, 5.5, wave)), "id", "y", "wave")
  bad("`y` must name a column of 0 and 1", transform(d, y = y + 1), "id",
      "y", "wave")
  bad("column `x` of `x` must be finite numbers",
      transform(d, x = as.character(x)), "id", "y", "wave", "x")
  bad("`id` must have no missing values",
      transform(d, id = replace(id, 1, NA)), "id", "y", "wave")
  bad("a person has two rows for one period", rbind(d, d[1, ]), "id", "y",
      "wave")
  bad("no row has its outcome",
      d[(d$id + d$wave) %% 2 == 0 & d$id < 9 & d$wave < 5, ], "id", "y",
      "wave")
  bad("the lagged outcome is the same in every row",
      transform(d, y = as.numeric(wave == 5 & id > 75)), "id", "y", "wave")
  bad("column `k` of `x` is constant", transform(d, k = 2), "id", "y",
      "wave", "k")
  bad("the pooled probit has no finite maximum",
      transform(d, s = as.numeric(y == 1)), "id", "y", "wave", "s")
  bad("`nq` must be between 2 and 200", d, "id", "y", "wave", nq = 1)
  bad("`level` must be one number strictly between 0 and 1", d, "id", "y",
      "wave", level = 0)
  bad("`maxit` must be at least 1", d, "id", "y", "wave", maxit = 0)
  bad("`tol` must be positive", d, "id", "y", "wave", tol = -1)
})

test_that("dynprb: information, sandwich and delta method by differences", {
  d <- dpsim(60, 5, seed = 4)
  r <- dynprb(d, "id", "y", "wave", "x", nq = 30)
  e <- d[d$wave > 1, ]
  e$lag <- d$y[d$wave < 5]
  e$y0 <- d$y[d$wave == 1][e$id]
  e$mx <- ave(e$x, e$id)
  Z <- cbind(e$lag, e$x, 1, e$y0, e$mx)
  q <- 2 * e$y - 1
  rows <- split(seq_len(nrow(e)), e$id)
  # log L_i by stats::integrate(), the integral of the help page
  lli <- function(par) {
    eta <- drop(Z %*% par[1:5])
    vapply(rows, function(i) {
      f <- function(u) {
        vapply(u, function(v) prod(pnorm(q[i] * (eta[i] + par[6] * v))),
               0) * dnorm(u)
      }
      log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-11,
                           abs.tol = 0)$value)
    }, 0)
  }
  b <- r$coef$est
  expect_equal(r$stat[["loglik"]], sum(lli(b)), tolerance = 1e-8)
  h <- 1e-3
  g <- vapply(1:6, function(k) {
    u <- replace(numeric(6), k, h)
    (lli(b + u) - lli(b - u)) / (2 * h)
  }, numeric(60))
  # the scores sum to 0 at the maximum
  expect_lt(max(abs(colSums(g))), 1e-3)
  H <- matrix(0, 6, 6)
  l0 <- sum(lli(b))
  for (j in 1:6) {
    for (k in j:6) {
      uj <- replace(numeric(6), j, h)
      uk <- replace(numeric(6), k, h)
      H[j, k] <- H[k, j] <- if (j == k) {
        (sum(lli(b + uj)) - 2 * l0 + sum(lli(b - uj))) / h^2
      } else {
        (sum(lli(b + uj + uk)) - sum(lli(b + uj - uk)) -
           sum(lli(b - uj + uk)) + sum(lli(b - uj - uk))) / (4 * h^2)
      }
    }
  }
  V <- solve(-H)
  expect_equal(r$var, V, ignore_attr = TRUE, tolerance = 2e-3)
  expect_equal(r$coef$se, sqrt(diag(V)), tolerance = 1e-3)
  expect_equal(r$rvar, V %*% crossprod(g) %*% V, ignore_attr = TRUE,
               tolerance = 5e-3)
  # the average partial effect and its delta-method standard errors
  ape <- function(par) {
    m <- drop(Z %*% par[1:5]) - par[1] * Z[, 1]
    s <- sqrt(1 + par[6]^2)
    mean(pnorm((par[1] + m) / s) - pnorm(m / s))
  }
  gr <- vapply(1:6, function(k) {
    u <- replace(numeric(6), k, 1e-6)
    (ape(b + u) - ape(b - u)) / 2e-6
  }, 0)
  expect_equal(r$ape[["est"]], ape(b), tolerance = 1e-12)
  expect_equal(r$ape[["se"]], sqrt(sum(gr * (r$var %*% gr))),
               tolerance = 1e-6)
  expect_equal(r$ape[["rse"]], sqrt(sum(gr * (r$rvar %*% gr))),
               tolerance = 1e-6)
  expect_equal(unname(r$ape[c("lo", "hi")]),
               r$ape[["est"]] + c(-1, 1) * qnorm(0.975) * r$ape[["se"]],
                   tolerance = testthat_tolerance())
  expect_equal(r$ape[["pool"]], ape(c(r$pool$est, 0)), tolerance = 1e-12)
  expect_equal(r$coef$rse, sqrt(diag(r$rvar)), ignore_attr = TRUE)
  expect_equal(r$coef$p[1:5], 2 * pnorm(-abs(b[1:5] / r$coef$se[1:5])),
      tolerance = testthat_tolerance())
  # the pooled probit: the likelihood equations of the probit hold
  bp <- r$pool$est
  lam <- q * dnorm(drop(Z %*% bp)) / pnorm(q * drop(Z %*% bp))
  expect_lt(max(abs(colSums(lam * Z))), 1e-8)
  expect_equal(r$stat[["loglik0"]],
               sum(pnorm(q * drop(Z %*% bp), log.p = TRUE)),
                   tolerance = testthat_tolerance())
})

test_that("dynprb: the quadrature rule of the help page", {
  # one person, by hand: mode, scale, nodes and weights
  y <- c(1, 0, 1, 1)
  eta <- c(0.3, -0.2, 0.5, 0.1)
  sg <- 0.9
  q <- 2 * y - 1
  lf <- function(u) {
    vapply(u, function(v) sum(pnorm(q * (eta + sg * v), log.p = TRUE)), 0) +
      dnorm(u, log = TRUE)
  }
  o <- stats::optimize(lf, c(-5, 5), maximum = TRUE, tol = 1e-12)
  uh <- o$maximum
  d2 <- (lf(uh + 1e-4) - 2 * lf(uh) + lf(uh - 1e-4)) / 1e-8
  sh <- 1 / sqrt(-d2)
  ev <- environment(dynprb)
  gh <- ev$.dpgh(15)
  # the rule integrates polynomials against exp(-a^2)
  expect_equal(sum(gh$w), sqrt(pi), tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$x^2), sqrt(pi) / 2, tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$x^4), 3 * sqrt(pi) / 4, tolerance = 1e-12)
  L <- sqrt(2) * sh * sum(gh$w * exp(gh$x^2) *
                            exp(lf(uh + sqrt(2) * sh * gh$x)))
  ex <- stats::integrate(function(u) exp(lf(u)), -Inf, Inf,
                         rel.tol = 1e-12)$value
  expect_equal(L, ex, tolerance = 1e-9)
  a <- list(y = y, Z = cbind(eta), p = rep(1L, 4), n = 1L)
  expect_equal(ev$.dpll(a, c(1, sg), gh)$ll, log(ex), tolerance = 1e-9)
})
