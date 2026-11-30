# Reference values of tests/testthat/test-gelbd.R: the HC1 and cluster
# (HC1) standard errors of sandwich::vcovHC() and sandwich::vcovCL() for
# the group coefficients of lm(y ~ g + a + b) on the data of the test
# "sandwich's HC1 and cluster variances". From the package root:
#   Rscript dev/ref/gelbd.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "sandwich"
source(file.path("dev", "ref", "put.R"))

set.seed(4)
n <- 120
g <- sample(c("u", "v", "w"), n, TRUE)
a <- rnorm(n) + (g == "v")
b <- rbinom(n, 1, 0.4 + 0.2 * (g == "w"))
y <- 1 + 0.5 * a - b + 0.3 * (g == "v") + rnorm(n)
cl <- rep(1:30, each = 4)
m <- lm(y ~ g + a + b)
v <- sandwich::vcovHC(m, type = "HC1")
vc <- sandwich::vcovCL(m, cluster = cl, type = "HC1")
put(list(
  inp = c(sum(y), sum(a), sum(b)),
  hc1 = unname(sqrt(diag(v))[2:3]),
  cl1 = unname(sqrt(diag(vc))[2:3])
), "gelbd", need)
