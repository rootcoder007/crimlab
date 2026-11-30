# Reference values of tests/testthat/test-cpelt.R: the change points of
# changepoint::cpt.mean(method = "PELT", penalty 10) on the series of the
# test "cpelt agrees with changepoint". From the package root:
#   Rscript dev/ref/cpelt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "changepoint"
source(file.path("dev", "ref", "put.R"))

set.seed(9)
y <- c(rnorm(50, 0), rnorm(50, 2), rnorm(50, 0.5))
cp <- changepoint::cpt.mean(y, method = "PELT", penalty = "Manual",
                            pen.value = 10)
put(list(inp = sum(y), cpts = as.integer(changepoint::cpts(cp))), "cpelt",
    need)
