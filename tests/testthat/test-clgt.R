# clgt(): the log likelihood, its maximum by optim() in plain R, the
# information matrix by hand, clogit() of survival (ref/clgt.txt), refusals.

cg_dat <- function() {
  set.seed(4)
  d <- expand.grid(alt = 1:4, case = 1:60)
  d$dist <- round(runif(nrow(d), 0, 4), 2)
  d$tg <- rpois(nrow(d), 5)
  u <- -0.7 * d$dist + 0.2 * d$tg - log(-log(runif(nrow(d))))
  d$y <- as.numeric(ave(u, d$case, FUN = function(v) v == max(v)))
  d
}

cg_ll <- function(b, d) {
  e <- as.vector(cbind(d$dist, d$tg) %*% b)
  sum(e[d$y == 1]) - sum(tapply(e, d$case, function(v) log(sum(exp(v)))))
}

test_that("clgt: the maximum, information and summaries by hand", {
  d <- cg_dat()
  r <- clgt(d, "y", c("dist", "tg"), "case")
  expect_output(print(r))
  expect_s3_class(r, "clgt")
  expect_true(r$conv)
  o <- optim(c(0, 0), cg_ll, d = d, method = "BFGS",
             control = list(fnscale = -1, reltol = 1e-14, maxit = 1000))
  expect_equal(r$coef$est, o$par, tolerance = 1e-5)
  expect_equal(r$ll, cg_ll(r$coef$est, d), tolerance = 1e-12)
  expect_equal(r$ll, o$value, tolerance = 1e-9)
  X <- cbind(d$dist, d$tg)
  info <- matrix(0, 2, 2)
  for (n in unique(d$case)) {
    w <- d$case == n
    e <- exp(X[w, ] %*% r$coef$est)
    pr <- as.vector(e / sum(e))
    xb <- colSums(pr * X[w, ])
    dx <- sweep(X[w, ], 2, xb)
    info <- info + crossprod(dx * sqrt(pr))
  }
  expect_equal(unname(r$vcov), solve(info), tolerance = 1e-8)
  se <- sqrt(diag(solve(info)))
  expect_equal(r$coef$se, se, tolerance = 1e-8)
  expect_equal(r$coef$or, exp(r$coef$est), tolerance = testthat_tolerance())
  expect_equal(r$coef$lo, exp(r$coef$est - qnorm(0.975) * se),
               tolerance = 1e-8)
  expect_equal(r$coef$p, 2 * pnorm(-abs(r$coef$est / se)), tolerance = 1e-8)
  expect_equal(r$ll0, -60 * log(4), tolerance = testthat_tolerance())
  expect_equal(r$rho2, 1 - r$ll / r$ll0, tolerance = testthat_tolerance())
  expect_equal(r$aic, -2 * r$ll + 4, tolerance = testthat_tolerance())
  expect_equal(c(r$ncase, r$nobs), c(60, 240), tolerance = testthat_tolerance())
  expect_identical(r$coef$term, c("dist", "tg"))
})

test_that("clgt: row order, case labels and unequal choice sets", {
  d <- cg_dat()
  d <- d[!(d$case %in% 1:10 & d$alt == 4 & d$y == 0), ]
  a <- clgt(d, "y", c("dist", "tg"), "case")
  o <- sample(nrow(d))
  d2 <- d[o, ]
  d2$case <- paste0("c", d2$case)
  b <- clgt(d2, "y", c("dist", "tg"), "case")
  expect_equal(b$coef$est, a$coef$est, tolerance = 1e-10)
  ns <- tapply(d$case, d$case, length)
  expect_equal(a$ll0, -sum(log(ns)), tolerance = 1e-12)
})

test_that("clgt: agrees with clogit() of survival", {
  d <- cg_dat()
  r <- clgt(d, "y", c("dist", "tg"), "case")
  # the call clogit() builds, coxph(method = "exact") with strata(case):
  # an exact conditional likelihood; stored in ref/clgt.txt by
  # the generator dev/ref/clgt.R
  s <- refget("clgt")
  expect_equal(c(sum(d$dist), sum(d$tg), sum(d$y)), s$inp,
               tolerance = 1e-12, info = "inputs changed")
  expect_equal(r$coef$est, s$est, tolerance = 1e-6)
  expect_equal(r$coef$se, s$se, tolerance = 1e-5)
})

test_that("clgt: refusals in words", {
  d <- cg_dat()
  d$k <- 1
  d$k2 <- 2 * d$dist
  expect_error(clgt(d, "y", c("dist", "k"), "case"), "`k` does not vary")
  expect_error(clgt(d, "y", c("dist", "k2"), "case"), "collinear")
  e <- d
  e$y[1:4] <- 0
  expect_error(clgt(e, "y", "dist", "case"), "case 1 has 0 chosen")
  e <- d
  e$y[2] <- 2
  expect_error(clgt(e, "y", "dist", "case"), "1 for the chosen")
  expect_error(clgt(d, "y", "nope", "case"), "not a column")
  d$f <- letters[1:4]
  expect_error(clgt(d, "y", "f", "case"), "must be numeric")
  s <- d[d$case <= 5, ]
  s$sep <- s$y * 10
  expect_error(clgt(s, "y", "sep", "case"), "perfectly")
  d$dist[3] <- NA
  expect_error(clgt(d, "y", "dist", "case"), "missing")
})
