# Reference values of tests/testthat/test-cntmix.R ("the variance
# parameters"): glmmTMB's Laplace fit of the same models, its standard
# deviation of the random intercepts and negative binomial size with their
# Wald intervals on the log scale, and its profile likelihood interval of
# the standard deviation. From the package root:
#   Rscript dev/ref/cntmixvc.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "glmmTMB"
source(file.path("dev", "ref", "put.R"))

# the data of the test
set.seed(2)
g <- rep(1:12, each = 40)
d <- rbinom(480, 1, 0.3)
u <- rnorm(12, 0, 0.5)[g]
y <- rpois(480, exp(-1 + 0.4 * d + u))
yn <- rnbinom(480, size = 2, mu = exp(-0.5 + 0.4 * d + u))
dat <- data.frame(y = y, yn = yn, d = d, g = factor(g))
fp <- glmmTMB::glmmTMB(y ~ d + (1 | g), dat, family = stats::poisson())
fn <- glmmTMB::glmmTMB(yn ~ d + (1 | g), dat, family = glmmTMB::nbinom2())
sdp <- attr(glmmTMB::VarCorr(fp)$cond$g, "stddev")
sdn <- attr(glmmTMB::VarCorr(fn)$cond$g, "stddev")
# Wald intervals on the log scale from the parameters and their covariance
wl <- function(f, nm) {
  b <- f$fit$par
  v <- f$sdr$cov.fixed
  i <- which(names(b) == nm)[1L]
  exp(b[i] + c(0, -1, 1) * stats::qnorm(0.975) * sqrt(v[i, i]))
}
pr <- stats::confint(fp, parm = "theta_", method = "profile")
put(list(inp = c(sum(y), sum(yn), sum(d)),
         pois = c(sd = unname(sdp), wald = unname(wl(fp, "theta")),
                  prof = unname(pr[1L, 1:2])),
         nb = c(sd = unname(sdn), wald = unname(wl(fn, "theta")),
                theta = unname(wl(fn, "betadisp")))),
    "cntmixvc", need)
