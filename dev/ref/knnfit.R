# Reference values of tests/testthat/test-knnfit.R: ten new rows and
# their classes by class::knn(k = 3) on kx, ky of the test file. From the
# package root:
#   Rscript dev/ref/knnfit.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "class"
source(file.path("dev", "ref", "put.R"))

set.seed(13)
kx <- cbind(a = runif(40), b = runif(40) * 10)
ky <- factor(ifelse(kx[, 1] + kx[, 2] / 10 > 1, "yes", "no"))
te <- cbind(a = runif(10), b = runif(10) * 10)
put(list(inp = sum(kx), te = te,
         pred = as.character(class::knn(kx, te, ky, k = 3))), "knnfit", need)
