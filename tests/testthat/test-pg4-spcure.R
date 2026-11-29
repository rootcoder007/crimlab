# spcure(): the log-likelihood, AIC, share failing and Wald columns of its
# help, recomputed in R.

test_that("spcure() maximises the likelihood of its help", {
  set.seed(10)
  n <- 300
  z1 <- rbinom(n, 1, 0.4)
  fl <- rbinom(n, 1, plogis(-0.3 + 1.1 * z1))
  tt <- ifelse(fl == 1, rweibull(n, 1.4, 200), Inf)
  ce <- runif(n, 300, 1200)
  t <- pmin(tt, ce)
  d <- as.numeric(tt <= ce)
  x <- cbind(1, z1)
  nll <- function(u, dist) {
    g <- u[1:2]
    b <- u[3:4]
    dl <- plogis(drop(x %*% g))
    et <- drop(x %*% b)
    if (dist == "lognormal") {
      f <- dlnorm(t, et, exp(u[5]))
      s <- plnorm(t, et, exp(u[5]), lower.tail = FALSE)
    } else {
      k <- if (dist == "exp") 1 else exp(u[5])
      f <- dweibull(t, k, exp(et))
      s <- pweibull(t, k, exp(et), lower.tail = FALSE)
    }
    -sum(ifelse(d == 1, log(dl * f), log(1 - dl + dl * s)))
  }
  for (ds in c("weibull", "exp", "lognormal")) {
    r <- spcure(t, d, data.frame(z1), dist = ds, level = 0.9)
    u <- r$coef$est
    expect_equal(r$fit[["loglik"]], -nll(u, ds), tolerance = 1e-10)
    expect_equal(r$fit[["aic"]], 2 * nll(u, ds) + 2 * length(u),
                 tolerance = 1e-10)
    expect_equal(r$fit[["pfail"]], mean(plogis(drop(x %*% u[1:2]))),
                 tolerance = 1e-12)
    o <- optim(u, nll, dist = ds, method = "BFGS",
               control = list(reltol = 1e-14, maxit = 1000))
    expect_lt(abs(o$value - nll(u, ds)), 1e-6)
    hs <- optimHess(u, nll, dist = ds)
    expect_equal(r$coef$se, sqrt(diag(solve(hs))), tolerance = 1e-4)
    se <- r$coef$se
    expect_equal(r$coef$lo, u - qnorm(0.95) * se, tolerance = 1e-12)
    expect_equal(r$coef$p, 2 * pnorm(-abs(u / se)), tolerance = 1e-12)
  }
})
