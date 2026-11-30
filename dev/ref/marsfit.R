# Reference values of tests/testthat/test-marsfit.R: the residual sum of
# squares and the number of selected terms of earth::earth() (degree 1,
# nk 11, thresh 0, minspan and endspan 1, backward pruning) on the data of
# the test "backward path, GCV, coefficients and predict()". From the
# package root:
#   Rscript dev/ref/marsfit.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "earth"
source(file.path("dev", "ref", "put.R"))

set.seed(2)
x <- cbind(runif(80), runif(80), runif(80))
y <- 3 * pmax(x[, 1] - 0.4, 0) + 2 * x[, 2] + rnorm(80, sd = 0.05)
e <- earth::earth(x, y, degree = 1, nk = 11, thresh = 0, minspan = 1,
                  endspan = 1, pmethod = "backward")
put(list(inp = c(sum(x), sum(y)), rss = e$rss,
         nterm = length(e$selected.terms)), "marsfit", need)
