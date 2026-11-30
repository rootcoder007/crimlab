# Reference values of tests/testthat/test-runtst.R: the statistic of
# tseries::runs.test() (no continuity correction) on the 40 draws of the
# test "normal approximation as eq. 3.2.11". From the package root:
#   Rscript dev/ref/runtst.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "tseries"
source(file.path("dev", "ref", "put.R"))

set.seed(4)
x <- rbinom(40, 1, 0.5)
tr <- tseries::runs.test(factor(x), alternative = "less")
put(list(inp = sum(x), z = unname(tr$statistic)), "runtst", need)
