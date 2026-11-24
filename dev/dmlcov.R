# Coverage of dmlx(model = "irm") with forest nuisances, on covariates
# coded as integers and true propensities 0.15 and 0.85: the default
# forests, honest forests, and a forest outcome with a logistic propensity.
# The help of dmlx(), section "Forest propensities", quotes this run:
#   Rscript dev/dmlcov.R   (about three minutes)
library(crimlab)
sim <- function(s, n = 2000) {
  set.seed(s)
  x <- cbind(sample(18:89, n, TRUE), sample(1:7, n, TRUE),
             sample(1:12, n, TRUE), sample(6:20, n, TRUE))
  e <- ifelse(x[, 1] > 45 | x[, 2] < 5, 0.15, 0.85)
  d <- rbinom(n, 1, e)
  lp <- -0.5 + 0.02 * (x[, 1] - 45) + 0.2 * (x[, 2] - 4)
  y <- rbinom(n, 1, plogis(lp - 1.5 * d))
  tau <- mean(plogis(lp - 1.5) - plogis(lp))
  fo <- sample(rep(1:5, length.out = n))
  f <- function(...) {
    m <- dmlx(y, d, x, model = "irm", fold = fo, ntree = 200, trim = 0.01,
              ...)
    c(m$coef, m$se, abs(m$coef - tau) <= qnorm(0.975) * m$se)
  }
  c(tau = tau, fr = f(lrn = "forest"), hn = f(lrn = "forest", hon = TRUE),
    fg = f(lrn = "forest", lrnd = "glm"))
}
o <- t(vapply(seq_len(100), sim, numeric(10)))
for (j in c("fr", "hn", "fg")) {
  b <- o[, paste0(j, 1:3)]
  cat(sprintf("%s: bias %.4f sd %.4f mean se %.4f coverage %.2f\n", j,
              mean(b[, 1] - o[, "tau"]), sd(b[, 1]), mean(b[, 2]),
              mean(b[, 3])))
}
