# Reference values of tests/testthat/test-svrfit.R: e1071::svm()
# eps-regression (radial and polynomial: gamma 0.5, coef0 1, degree 2,
# cost 2, epsilon 0.1, unscaled) on the data of the test "linear kernel
# by hand and e1071": fitted values, rho and support vectors. From the
# package root:
#   Rscript dev/ref/svrfit.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "e1071"
source(file.path("dev", "ref", "put.R"))

set.seed(1)
x <- cbind(runif(40), runif(40))
y <- sin(4 * x[, 1]) + x[, 2] + rnorm(40, sd = 0.1)
fits <- lapply(c(radial = "radial", polynomial = "polynomial"), function(k) {
  m <- e1071::svm(x, y, type = "eps-regression", kernel = k,
                  gamma = 0.5, coef0 = 1, degree = 2, cost = 2,
                  epsilon = 0.1, scale = FALSE, tolerance = 1e-8)
  list(fit = unname(fitted(m)), rho = m$rho, sv = sort(m$index))
})
put(c(list(inp = c(sum(x), sum(y))), fits), "svrfit", need)
