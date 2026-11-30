# Reference values of tests/testthat/test-ebwt.R: the control weights of
# ebal::ebalance() (constraint.tolerance 1e-10), normalised to sum 1, on
# the data of the test that compares ebwt() with cbatt() and ebal. From
# the package root:
#   Rscript dev/ref/ebwt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "ebal"
source(file.path("dev", "ref", "put.R"))

set.seed(1)
x <- matrix(rnorm(400), 200)
d <- rbinom(200, 1, plogis(x[, 1]))
eb <- ebal::ebalance(Treatment = d, X = x, print.level = -1,
                     constraint.tolerance = 1e-10)
put(list(inp = c(sum(x), sum(d)), w = eb$w / sum(eb$w)), "ebwt", need)
