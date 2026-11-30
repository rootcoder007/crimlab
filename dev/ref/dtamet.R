# Reference values of tests/testthat/test-dtamet.R: the bivariate
# random-effects logit of lme4::glmer() (Laplace, bobyqa) on the ten
# studies of the test file: fixed effects, the first variance and the
# log-likelihood. From the package root:
#   Rscript dev/ref/dtamet.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "lme4"
source(file.path("dev", "ref", "put.R"))

tp <- c(46, 23, 73, 59, 67, 29, 30, 58, 62, 39)
fn <- c(16, 9, 13, 12, 9, 16, 20, 14, 18, 26)
tn <- c(79, 66, 82, 85, 79, 49, 48, 31, 71, 35)
fp <- c(32, 11, 19, 20, 27, 19, 5, 18, 14, 5)
m <- length(tp)
long <- data.frame(
  y = c(tp, tn), n = c(tp + fn, tn + fp), st = factor(rep(1:m, 2)),
  a = rep(c(1, 0), each = m), b = rep(c(0, 1), each = m)
)
g <- lme4::glmer(cbind(y, n - y) ~ 0 + a + b + (0 + a + b | st),
                 data = long, family = binomial, nAGQ = 1,
                 control = lme4::glmerControl(optimizer = "bobyqa"))
put(list(fix = unname(lme4::fixef(g)),
         sA2 = as.matrix(lme4::VarCorr(g)$st)[1, 1],
         ll = as.numeric(logLik(g))), "dtamet", need)
