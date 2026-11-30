# Reference values of tests/testthat/test-fcroll.R: the two-step seasonal
# naive forecast of forecast::snaive() from the first eight quarters of
# the test "the seasonal naive forecast as the forecast package makes it".
# From the package root:
#   Rscript dev/ref/fcroll.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "forecast"
source(file.path("dev", "ref", "put.R"))

y <- c(10, 20, 30, 40, 12, 22, 31, 43, 11, 25)
f <- as.vector(forecast::snaive(ts(y[1:8], frequency = 4), h = 2)$mean)
put(list(snaive = f), "fcroll", need)
