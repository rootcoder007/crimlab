# Reference values of tests/testthat/test-qntreg.R: quantreg::rq() fits at
# four quantiles with summary(se = "nid"); a weighted fit at 0.42 with its
# residuals; the iid errors at 0.42; and the objective of a fit to
# rounded outcomes, on the data of the test "qntreg() equals
# quantreg::rq() on data without ties". From the package root:
#   Rscript dev/ref/qntreg.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "quantreg"
source(file.path("dev", "ref", "put.R"))

set.seed(12)
n <- 157
x <- data.frame(a = rnorm(n), b = rexp(n), c = rbinom(n, 1, 0.37))
y <- 1 + x$a - x$b + (1 + 0.5 * x$c) * rt(n, 4)
w <- runif(n, 0.5, 2)
tau <- c(0.11, 0.42, 0.5, 0.83)
f <- quantreg::rq(y ~ a + b + c, tau, x)
s <- suppressWarnings(summary(f, se = "nid"))
fw <- quantreg::rq(y ~ a + b + c, 0.42, x, weights = w)
si <- summary(quantreg::rq(y ~ a + b + c, 0.42, x), se = "iid")
yt <- round(y)
ft <- suppressWarnings(quantreg::rq(yt ~ c, 0.5, x))
put(list(
  inp = c(sum(y), sum(w)),
  est = unname(coef(f)),
  se = unname(vapply(s, function(k) k$coefficients[, 2], numeric(4))),
  w = list(est = unname(coef(fw)),
           se = unname(suppressWarnings(summary(fw, se = "nid"))$coef[, 2]),
           res = unname(resid(fw))),
  iid = unname(si$coefficients[, 2]),
  tie = ft$rho
), "qntreg", need)
