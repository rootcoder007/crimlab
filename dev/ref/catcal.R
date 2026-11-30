# Reference values of tests/testthat/test-catcal.R: a grf::causal_forest()
# (200 trees, seed 1, one thread) on the data of the test "catcal: the
# formulas written out and grf": its predictions, Y.hat, W.hat and doubly
# robust scores, which the test passes to catcal() and blproj(), and
# grf::test_calibration() and grf::best_linear_projection() on x[, 1:2].
# From the package root:
#   Rscript dev/ref/catcal.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "grf"
source(file.path("dev", "ref", "put.R"))

set.seed(6)
n <- 300
x <- matrix(rnorm(n * 3), n)
ps <- plogis(x[, 1] / 2)
d <- rbinom(n, 1, ps)
y <- x[, 2] + d * (1 + x[, 1]) + rnorm(n)
cf <- grf::causal_forest(x, y, d, num.trees = 200, seed = 1,
                         num.threads = 1)
tc <- grf::test_calibration(cf)
bl <- grf::best_linear_projection(cf, x[, 1:2])
put(list(
  inp = c(sum(x), sum(y), sum(d)),
  fit = list(tau = predict(cf)$predictions, m = as.vector(cf$Y.hat),
             ps = as.vector(cf$W.hat), score = grf::get_scores(cf)),
  tc = unname(tc[, c(1, 2, 4)]), bl = unname(bl[, c(1, 2, 4)])
), "catcal", need)
