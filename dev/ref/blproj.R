# Reference values of tests/testthat/test-blproj.R: the HC3 covariance of
# sandwich::vcovHC() for lm(g ~ x) on the scores of the test "the
# formulas written out, lm() and sandwich". From the package root:
#   Rscript dev/ref/blproj.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "sandwich"
source(file.path("dev", "ref", "put.R"))

set.seed(3)
n <- 60
x <- cbind(u = rnorm(n), v = rexp(n))
d <- rbinom(n, 1, 0.4)
y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
m1 <- x[, 1] + 1.2
m0 <- 0.8 * x[, 1]
ps <- plogis(0.3 * x[, 1])
g <- m1 - m0 + d * (y - m1) / ps - (1 - d) * (y - m0) / (1 - ps)
f <- lm(g ~ x)
put(list(inp = sum(g), hc3 = unname(sandwich::vcovHC(f, type = "HC3"))),
    "blproj", need)
