# The random-intercept logistic regression (mlvlgt()), checked against
# glmer() of lme4 (values kept here as numbers, and in ref/mlvlgt.txt),
# the exact marginal likelihood by stats::integrate(), and
# numerical derivatives.

# the worked example: 30 groups of 40, intercept -0.5, slope 0.8, sigma 0.6
mlw <- function() {
  set.seed(5)
  u <- rnorm(30, 0, 0.6)
  d <- data.frame(j = rep(1:30, each = 40), x = rbinom(1200, 1, 0.4))
  d$y <- rbinom(1200, 1, plogis(-0.5 + 0.8 * d$x + u[d$j]))
  d
}

# unbalanced groups, some of one row, some all 0 or all 1
mlu <- function() {
  set.seed(9)
  g <- rep(1:40, times = sample(1:12, 40, TRUE))
  n <- length(g)
  x <- round(rnorm(n), 2)
  y <- rbinom(n, 1, plogis(-1 + 0.5 * x + rnorm(40, 0, 1)[g]))
  data.frame(g = g, x = x, y = y)
}

# the exact marginal log-likelihood at (beta, sigma), group by group
mlex <- function(b, s, y, X, g, w = rep(1, length(y))) {
  e <- drop(X %*% b)
  sum(vapply(unique(g), function(j) {
    i <- g == j
    f <- function(u) {
      vapply(u, function(v) {
        exp(sum(w[i] * dbinom(y[i], 1, plogis(e[i] + v), log = TRUE)))
      }, 0) * dnorm(u, 0, s)
    }
    log(integrate(f, -10 * s, 10 * s, rel.tol = 1e-12,
                  subdivisions = 500L)$value)
  }, 0))
}

test_that("mlvlgt() reproduces the worked example", {
  d <- mlw()
  r <- mlvlgt(d$y, d["x"], d$j)
  # lme4's glmer(y ~ x + (1 | j), binomial, nAGQ = 12), lme4 2.0-1
  expect_equal(r$coef$est, c(-0.51061, 0.77052), tolerance = 1e-5)
  expect_equal(r$coef$se, c(0.12396, 0.12480), tolerance = 1e-4)
  expect_equal(r$sigma[["est"]], 0.5140436, tolerance = 1e-6)
  expect_equal(r$icc[["est"]], 0.07434797, tolerance = 1e-6)
  expect_equal(r$mor[["est"]], 1.632858, tolerance = 1e-6)
  expect_equal(r$fit[["loglik"]], -793.1041, tolerance = 1e-7)
  expect_s3_class(r, "mlvlgt")
  expect_named(r, c("coef", "sigma", "icc", "mor", "lr", "re", "fit",
                    "stab", "prob", "vcov", "n", "ngrp", "nq", "level",
                    "notes"))
  expect_equal(c(r$n, r$ngrp, r$nq), c(1200, 30, 12),
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["conv"]], 1, tolerance = testthat_tolerance())
  expect_length(r$notes, 0)
  # the pieces that follow from the estimates
  s <- r$sigma[["est"]]
  z <- qnorm(0.975)
  st <- sqrt(r$vcov[3, 3])
  expect_equal(r$sigma[["se"]], s * st, tolerance = testthat_tolerance())
  expect_equal(unname(r$sigma[c("lo", "hi")]), s * exp(c(-z, z) * st),
      tolerance = testthat_tolerance())
  ci <- unname(r$sigma[c("est", "lo", "hi")])
  expect_equal(unname(r$icc), ci^2 / (ci^2 + pi^2 / 3),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$mor), exp(sqrt(2 * ci^2) * qnorm(0.75)),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$or, exp(r$coef$est), tolerance = testthat_tolerance())
  expect_equal(r$coef$hi, exp(r$coef$est + z * r$coef$se),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$se, unname(sqrt(diag(r$vcov))[1:2]),
      tolerance = testthat_tolerance())
  expect_identical(rownames(r$vcov), c("(Intercept)", "x", "log(sigma)"))
  # against the logistic regression: half the chi-square tail
  g0 <- glm(y ~ x, binomial, d)
  expect_equal(r$fit[["ll0"]], as.numeric(logLik(g0)), tolerance = 1e-10)
  expect_equal(r$lr[["stat"]], 2 * (r$fit[["loglik"]] - r$fit[["ll0"]]),
      tolerance = testthat_tolerance())
  expect_equal(r$lr[["p"]],
               0.5 * pchisq(r$lr[["stat"]], 1, lower.tail = FALSE),
                   tolerance = testthat_tolerance())
  expect_equal(r$fit[["aic"]], -2 * r$fit[["loglik"]] + 6,
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["bic"]], -2 * r$fit[["loglik"]] + 3 * log(1200),
      tolerance = testthat_tolerance())
  r9 <- mlvlgt(d$y, d["x"], d$j, level = 0.9)
  expect_equal(r9$coef$lo, exp(r$coef$est - qnorm(0.95) * r$coef$se),
      tolerance = testthat_tolerance())
  # twice the nodes change nothing here
  expect_equal(r$stab[["nq"]], 24, tolerance = testthat_tolerance())
  expect_lt(abs(r$stab[["dll"]]), 1e-7)
  expect_lt(r$stab[["dmax"]], 1e-6)
})

test_that("mlvlgt() maximises the exact marginal likelihood", {
  d <- mlu()
  r <- mlvlgt(d$y, d["x"], d$g, nq = 25)
  X <- cbind(1, d$x)
  b <- r$coef$est
  s <- r$sigma[["est"]]
  l0 <- mlex(b, s, d$y, X, d$g)
  expect_equal(r$fit[["loglik"]], l0, tolerance = 1e-9)
  # the exact likelihood is flat at the estimate and lower around it
  th <- c(b, log(s))
  lf <- function(t) mlex(t[1:2], exp(t[3]), d$y, X, d$g)
  gr <- vapply(1:3, function(i) {
    e <- replace(numeric(3), i, 1e-4)
    (lf(th + e) - lf(th - e)) / 2e-4
  }, 0)
  expect_lt(max(abs(gr)), 1e-5)
  for (i in 1:3) {
    e <- replace(numeric(3), i, 0.05)
    expect_lt(lf(th + e), l0)
    expect_lt(lf(th - e), l0)
  }
  # the observed information: the Hessian of the exact likelihood
  h <- optimHess(th, function(t) -lf(t), control = list(ndeps = rep(1e-3, 3)))
  expect_equal(unname(r$vcov), solve(h), tolerance = 1e-4)
})

test_that("mlvlgt() agrees with glmer() of lme4", {
  # glmer(nAGQ = 7) and glmer(nAGQ = 1) of lme4, stored in ref/mlvlgt.txt
  # by dev/ref/mlvlgt.R
  d <- mlu()
  s <- refget("mlvlgt")
  expect_equal(c(sum(d$x), sum(d$y)), s$inp, tolerance = 1e-12,
               info = "inputs changed")
  r <- mlvlgt(d$y, d["x"], d$g, nq = 7)
  f <- s$q7
  expect_equal(r$coef$est, f$est, tolerance = 1e-6)
  expect_equal(r$sigma[["est"]], f$sigma, tolerance = 1e-6)
  expect_equal(r$fit[["loglik"]], f$ll, tolerance = 1e-9)
  expect_equal(r$coef$se, f$se, tolerance = 1e-5)
  expect_equal(r$re$mode, f$mode, tolerance = 1e-5)
  # Laplace
  r1 <- suppressWarnings(mlvlgt(d$y, d["x"], d$g, nq = 1))
  expect_equal(r1$coef$est, s$q1$est, tolerance = 1e-4)
  expect_equal(r1$fit[["loglik"]], s$q1$ll, tolerance = 1e-6)
  expect_equal(r1$nq, 1, tolerance = testthat_tolerance())
})

test_that("mlvlgt() log-likelihood is the quadrature formula", {
  d <- mlu()
  nq <- 5
  r <- mlvlgt(d$y, d["x"], d$g, nq = nq)
  # the Gauss-Hermite rule: nodes from the Jacobi matrix, weights by the
  # classical formula 2^(n - 1) n! sqrt(pi) / (n^2 H_(n - 1)(z)^2)
  J <- matrix(0, nq, nq)
  J[cbind(1:4, 2:5)] <- J[cbind(2:5, 1:4)] <- sqrt(1:4 / 2)
  z <- sort(eigen(J, symmetric = TRUE)$values)
  H <- function(m, z) {
    a <- 1
    b <- 2 * z
    if (m == 0) return(a + 0 * z)
    for (k in seq_len(m - 1)) {
      cc <- 2 * z * b - 2 * k * a
      a <- b
      b <- cc
    }
    b
  }
  om <- 2^(nq - 1) * factorial(nq) * sqrt(pi) / (nq^2 * H(nq - 1, z)^2)
  expect_equal(sum(om), sqrt(pi), tolerance = testthat_tolerance())
  s <- r$sigma[["est"]]
  e <- drop(cbind(1, d$x) %*% r$coef$est)
  ll <- sum(vapply(unique(d$g), function(j) {
    i <- d$g == j
    h <- function(v) {
      vapply(v, function(u) {
        eta <- e[i] + s * u
        sum(d$y[i] * eta - log(1 + exp(eta))) - u^2 / 2 - log(2 * pi) / 2
      }, 0)
    }
    h1 <- function(u) s * sum(d$y[i] - plogis(e[i] + s * u)) - u
    vh <- uniroot(h1, c(-20, 20), tol = 1e-13)$root
    p <- plogis(e[i] + s * vh)
    sh <- 1 / sqrt(s^2 * sum(p * (1 - p)) + 1)
    log(sqrt(2) * sh * sum(om * exp(z^2) * exp(h(vh + sqrt(2) * sh * z))))
  }, 0))
  expect_equal(r$fit[["loglik"]], ll, tolerance = 1e-10)
  # the stability report: the fit with twice the nodes
  r2 <- mlvlgt(d$y, d["x"], d$g, nq = 2 * nq)
  expect_equal(r$stab[["loglik"]], r2$fit[["loglik"]], tolerance = 1e-9)
  expect_equal(r$stab[["dll"]], r$stab[["loglik"]] - r$fit[["loglik"]],
      tolerance = testthat_tolerance())
  th <- c(r$coef$est, log(s))
  th2 <- c(r2$coef$est, log(r2$sigma[["est"]]))
  expect_equal(r$stab[["dmax"]], max(abs(th2 - th) / sqrt(diag(r$vcov))),
               tolerance = 1e-4)
})

test_that("mlvlgt() with one node is the Laplace approximation", {
  d <- mlu()
  r <- mlvlgt(d$y, d["x"], d$g, nq = 1)
  X <- cbind(1, d$x)
  # Laplace by hand at the estimates: each group's mode by optimize()
  s <- r$sigma[["est"]]
  e <- drop(X %*% r$coef$est)
  l <- sum(vapply(unique(d$g), function(j) {
    i <- d$g == j
    h <- function(u) {
      sum(dbinom(d$y[i], 1, plogis(e[i] + u), log = TRUE)) +
        dnorm(u, 0, s, log = TRUE)
    }
    u <- optimize(h, c(-10, 10), maximum = TRUE, tol = 1e-10)$maximum
    p <- plogis(e[i] + u)
    h(u) + 0.5 * log(2 * pi) - 0.5 * log(sum(p * (1 - p)) + 1 / s^2)
  }, 0))
  expect_equal(r$fit[["loglik"]], l, tolerance = 1e-8)
  # more nodes move the estimates here, and the note says so
  expect_gt(r$stab[["dmax"]], 0.01)
  expect_match(r$notes, "with 2 nodes an estimate moves by .* raise `nq`")
  expect_match(capture.output(print(r))[2], "1 node \\(Laplace\\)")
  # the posterior of a group under Laplace: its mode and curvature
  expect_equal(r$re$mean, r$re$mode, tolerance = testthat_tolerance())
  expect_true(all(r$re$sd > 0 & r$re$sd < s))
})

test_that("mlvlgt() group effects are the posterior means", {
  d <- mlu()
  r <- mlvlgt(d$y, d["x"], d$g, nq = 25)
  s <- r$sigma[["est"]]
  e <- drop(cbind(1, d$x) %*% r$coef$est)
  expect_equal(r$re$grp, as.character(1:40), tolerance = testthat_tolerance())
  expect_equal(r$re$n, as.vector(table(d$g)), tolerance = testthat_tolerance())
  for (j in c(1, 7, 23)) {
    i <- d$g == j
    f <- function(u, k) {
      vapply(u, function(v) {
        v^k * exp(sum(dbinom(d$y[i], 1, plogis(e[i] + v), log = TRUE)))
      }, 0) * dnorm(u, 0, s)
    }
    m <- vapply(0:2, function(k) {
      integrate(f, -12 * s, 12 * s, k = k, rel.tol = 1e-12)$value
    }, 0)
    expect_equal(r$re$mean[j], m[2] / m[1], tolerance = 1e-6)
    expect_equal(r$re$sd[j], sqrt(m[3] / m[1] - (m[2] / m[1])^2),
                 tolerance = 1e-6)
    u <- optimize(function(v) log(f(v, 0)), c(-10, 10), maximum = TRUE,
                  tol = 1e-10)$maximum
    expect_equal(r$re$mode[j], u, tolerance = 1e-6)
  }
  expect_equal(r$re$lo, r$re$mean - qnorm(0.975) * r$re$sd,
      tolerance = testthat_tolerance())
  expect_equal(r$re$hi, r$re$mean + qnorm(0.975) * r$re$sd,
      tolerance = testthat_tolerance())
  # groups of one row, and groups all 0 or all 1: finite, shrunk
  n1 <- r$re$n == 1
  expect_true(any(n1))
  a0 <- tapply(d$y, d$g, function(v) all(v == 0))
  a1 <- tapply(d$y, d$g, function(v) all(v == 1) && length(v) > 1)
  expect_true(any(a0))
  expect_true(any(a1))
  expect_true(all(is.finite(unlist(r$re[-1]))))
  expect_true(all(r$re$mean[a0] < 0))
  expect_true(all(r$re$mean[a1] > 0))
  expect_true(all(abs(r$re$mean[n1]) < s))
  # a smaller group is shrunk less surely: wider posterior
  expect_gt(mean(r$re$sd[r$re$n <= 2]), mean(r$re$sd[r$re$n >= 10]))
})

test_that("mlvlgt() weights are case weights; order is immaterial", {
  d <- mlu()
  d$w <- rep(c(1, 2), length.out = nrow(d))
  r <- mlvlgt(d$y, d["x"], d$g, w = d$w, nq = 5)
  d2 <- d[rep(seq_len(nrow(d)), d$w), ]
  r2 <- mlvlgt(d2$y, d2["x"], d2$g, nq = 5)
  expect_equal(r$coef$est, r2$coef$est, tolerance = 1e-8)
  expect_equal(r$coef$se, r2$coef$se, tolerance = 1e-7)
  expect_equal(r$sigma, r2$sigma, tolerance = 1e-7)
  expect_equal(r$fit[["loglik"]], r2$fit[["loglik"]], tolerance = 1e-10)
  expect_equal(r$fit[["bic"]], r2$fit[["bic"]], tolerance = 1e-10)
  expect_equal(r$re$mean, r2$re$mean, tolerance = 1e-7)
  # weight 0 leaves a row out, and with it a group
  w0 <- as.numeric(d$g != 3)
  r3 <- mlvlgt(d$y, d["x"], d$g, w = w0, nq = 5)
  k <- d$g != 3
  r4 <- mlvlgt(d$y[k], d[k, "x", drop = FALSE], d$g[k], nq = 5)
  expect_equal(r3$coef, r4$coef, tolerance = testthat_tolerance())
  expect_equal(r3$ngrp, 39, tolerance = testthat_tolerance())
  expect_equal(r3$n, sum(k), tolerance = testthat_tolerance())
  # rows shuffled, groups relabelled
  set.seed(4)
  o <- sample(nrow(d))
  r5 <- mlvlgt(d$y[o], d[o, "x", drop = FALSE], paste0("j", d$g[o]),
               w = d$w[o], nq = 5)
  expect_equal(r5$coef$est, r$coef$est, tolerance = 1e-8)
  expect_equal(r5$coef$se, r$coef$se, tolerance = 1e-7)
  expect_equal(r5$sigma, r$sigma, tolerance = 1e-7)
  # groups are reported in the order of their labels' bytes: J..., j...
  lb <- paste0(ifelse(d$g %% 2 == 0, "J", "j"), d$g)
  r6 <- mlvlgt(d$y, d["x"], lb, w = d$w, nq = 5)
  expect_equal(r6$re$grp, sort(unique(lb), method = "radix"),
      tolerance = testthat_tolerance())
  expect_equal(r6$re$grp, as.character(mlvlgt(d$y, d["x"], factor(lb),
                                              w = d$w, nq = 5)$re$grp),
    tolerance = testthat_tolerance())
  expect_equal(r6$coef$est, r$coef$est, tolerance = 1e-8)
  m <- match(paste0("j", r$re$grp), r5$re$grp)
  expect_equal(r5$re$mean[m], r$re$mean, tolerance = 1e-7)
})

test_that("mlvlgt() reports sigma = 0 when the groups do not differ", {
  d <- mlu()
  set.seed(3)
  y <- rbinom(nrow(d), 1, plogis(-0.3 + 0.4 * d$x))
  r <- mlvlgt(y, d["x"], d$g, at = data.frame(x = 1))
  g0 <- glm(y ~ d$x, binomial,
            control = glm.control(epsilon = 1e-13, maxit = 100))
  expect_equal(r$sigma[["est"]], 0, tolerance = testthat_tolerance())
  expect_true(all(is.na(r$sigma[c("se", "lo", "hi")])))
  expect_equal(r$coef$est, unname(coef(g0)), tolerance = 1e-8)
  expect_equal(r$coef$se, unname(sqrt(diag(vcov(g0)))), tolerance = 1e-7)
  expect_equal(r$fit[["loglik"]], as.numeric(logLik(g0)), tolerance = 1e-10)
  expect_equal(unname(r$lr), c(0, 1, 1), tolerance = testthat_tolerance())
  expect_equal(r$icc[["est"]], 0, tolerance = testthat_tolerance())
  expect_equal(r$mor[["est"]], 1, tolerance = testthat_tolerance())
  expect_true(all(r$re$mean == 0))
  expect_match(r$notes, "sigma is 0")
  expect_equal(r$prob$p, r$prob$cond, tolerance = testthat_tolerance())
  expect_equal(r$prob$p, plogis(sum(coef(g0))), tolerance = 1e-8)
  out <- capture.output(print(r))
  expect_true(any(grepl("^sigma 0; intraclass", out)))
})

test_that("mlvlgt() population-averaged probabilities are integrals", {
  d <- mlu()
  d$f <- rep(c("a", "b", "c"), length.out = nrow(d))
  at <- data.frame(x = c(-1, 0.5), f = c("a", "c"))
  r <- mlvlgt(d$y, d[c("x", "f")], d$g, nq = 9, at = at)
  expect_identical(r$coef$term, c("(Intercept)", "x", "fb", "fc"))
  xa <- cbind(1, at$x, 0, c(0, 1))
  pa <- function(th) {
    vapply(drop(xa %*% th[1:4]), function(a) {
      integrate(function(v) plogis(a + exp(th[5]) * v) * dnorm(v), -Inf, Inf,
                rel.tol = 1e-12)$value
    }, 0)
  }
  th <- c(r$coef$est, log(r$sigma[["est"]]))
  expect_equal(r$prob$p, pa(th), tolerance = 1e-10)
  expect_equal(r$prob$cond, plogis(drop(xa %*% th[1:4])),
      tolerance = testthat_tolerance())
  # averaged over the groups a probability is nearer one half
  expect_true(all(abs(r$prob$p - 0.5) < abs(r$prob$cond - 0.5)))
  J <- vapply(1:5, function(i) {
    e <- replace(numeric(5), i, 1e-4)
    (pa(th + e) - pa(th - e)) / 2e-4
  }, numeric(2))
  se <- sqrt(diag(J %*% r$vcov %*% t(J)))
  expect_equal(r$prob$se, se, tolerance = 1e-6)
  expect_equal(r$prob$lo, r$prob$p - qnorm(0.975) * r$prob$se,
      tolerance = testthat_tolerance())
  expect_null(mlvlgt(d$y, d["x"], d$g, nq = 3)$prob)
  # a matrix of covariates is a data frame of its columns
  m <- mlvlgt(d$y, cbind(x = d$x), d$g, nq = 3)
  expect_equal(m$coef, mlvlgt(d$y, d["x"], d$g, nq = 3)$coef,
      tolerance = testthat_tolerance())
})

test_that("mlvlgt() refuses bad input in words", {
  d <- mlu()
  n <- nrow(d)
  x <- d["x"]
  errs("mlvlgt", list(
    list("`y` must be 0 or 1", d$y + 1, x, d$g),
    list("`y` must be numeric, not logical", d$y == 1, x, d$g),
    list("`y` must be finite, with no missing values",
         replace(d$y, 2, NA), x, d$g),
    list("`y` must have at least one value", numeric(0), x[0, , drop = FALSE],
         character(0)),
    list("`y` is 0 throughout", 0 * d$y, x, d$g),
    list("`y` is 1 throughout", 0 * d$y + 1, x, d$g),
    list(sprintf("data frame or numeric matrix with %d row", n), d$y,
         x[-1, , drop = FALSE], d$g),
    list("column `x` of `x` must be finite numbers", d$y,
         data.frame(x = replace(d$x, 1, NA)), d$g),
    list("column\\(s\\) x2 of the design: constant, or a combination", d$y,
         data.frame(x = d$x, x2 = 3 * d$x + 1), d$g),
    list("column\\(s\\) k of the design", d$y, data.frame(x = d$x, k = 2),
         d$g),
    list("`grp` must give a group for every row", d$y, x, d$g[-1]),
    list("`grp` must give a group for every row", d$y, x,
         replace(d$g, 1, NA)),
    list("`grp` needs two groups or more", d$y, x, rep(1, n)),
    list("`grp` needs two groups or more", d$y, x, seq_len(n)),
    list("`w` must have one value per row", d$y, x, d$g, w = 1),
    list("`w` must be at least 0", d$y, x, d$g, w = rep(-1, n)),
    list("`w` is 0 throughout", d$y, x, d$g, w = rep(0, n)),
    list("`nq` must be between 1 and 100", d$y, x, d$g, nq = 0),
    list("`nq` must be a whole number", d$y, x, d$g, nq = 2.5),
    list("`level` must be one number strictly between 0 and 1", d$y, x,
         d$g, level = 0),
    list("`at` has no column for x", d$y, x, d$g, at = data.frame(q = 1)),
    list("s: no finite estimate \\(the outcome is separated", d$y,
         data.frame(x = d$x, s = d$y), d$g)
  ))
})

test_that("plot.mlvlgt() draws the groups in order", {
  d <- mlw()
  r <- mlvlgt(d$y, d["x"], d$j, nq = 5)
  p <- drw(plot(r))
  expect_equal(nrow(p), 30, tolerance = testthat_tolerance())
  expect_equal(p$est, sort(r$re$mean, decreasing = TRUE),
      tolerance = testthat_tolerance())
  expect_equal(p$label, r$re$grp[order(r$re$mean, decreasing = TRUE)],
      tolerance = testthat_tolerance())
  expect_equal(p$lo, r$re$lo[order(r$re$mean, decreasing = TRUE)],
      tolerance = testthat_tolerance())
  expect_error(drw(plot(structure(list(), class = "mlvlgt"))),
               "not a complete mlvlgt result")
  expect_error(drw(plot(r, main = 1)), "`main` must be one string")
  out <- capture.output(q <- print(r))
  expect_identical(q, r)
  expect_match(out[2], "1200 rows in 30 groups; 5 quadrature nodes")
  expect_true(any(grepl("median odds ratio", out, fixed = TRUE)))
})
