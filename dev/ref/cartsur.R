# Reference values of tests/testthat/test-cartsur.R: the split variables
# and the predictions of rpart::rpart() with surrogates (usesurrogate = 2)
# on the data with missing values of the test "missing values are handled
# as rpart(usesurrogate = 2) does". From the package root:
#   Rscript dev/ref/cartsur.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "rpart"
source(file.path("dev", "ref", "put.R"))

set.seed(29)
n <- 120
d <- data.frame(u = runif(n), v = runif(n), s = runif(n))
d$s <- d$u + rnorm(n, sd = 0.05)
d$y <- 3 * (d$u > 0.5) + 2 * (d$v > 0.3) + rnorm(n, sd = 0.3)
d$u[sample(n, 15)] <- NA
d$v[sample(n, 10)] <- NA
r <- rpart::rpart(y ~ u + v + s, d, control = rpart::rpart.control(
  cp = 0.01, minsplit = 20, minbucket = 7, xval = 0, maxsurrogate = 5,
  usesurrogate = 2, surrogatestyle = 0))
sp <- r$frame$var != "<leaf>"
put(list(inp = c(sum(d$y), sum(is.na(d$u)), sum(is.na(d$v))),
         var = as.character(r$frame$var[sp]),
         pred = unname(predict(r, d))), "cartsur", need)
