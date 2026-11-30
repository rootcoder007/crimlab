# Reference values of tests/testthat/test-fcacc.R: RMSE and MAE of
# forecast::accuracy() for the mean forecast of the test "MASE as the
# forecast package computes it". From the package root:
#   Rscript dev/ref/fcacc.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "forecast"
source(file.path("dev", "ref", "put.R"))

set.seed(8)
x <- ts(50 + rnorm(60), frequency = 12)
tr <- window(x, end = c(4, 12))
te <- as.vector(window(x, start = c(5, 1)))
a <- forecast::accuracy(rep(mean(tr), 12), te)
put(list(inp = sum(x), acc = unname(a[1, c("RMSE", "MAE")])), "fcacc", need)
