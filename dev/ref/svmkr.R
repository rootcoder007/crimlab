# Reference values of tests/testthat/test-svmkr.R: the decision values
# (absolute: the sign follows the class order) of e1071::svm() (radial,
# gamma 0.5, cost 2, unscaled) on the data of the test "the solution
# meets the optimality conditions". From the package root:
#   Rscript dev/ref/svmkr.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "e1071"
source(file.path("dev", "ref", "put.R"))

set.seed(22)
x <- cbind(a = rnorm(60), b = rnorm(60))
y <- factor(ifelse(x[, 1] + x[, 2] + rnorm(60, sd = 0.7) > 0, "y", "n"))
e <- e1071::svm(x, y, kernel = "radial", cost = 2, gamma = 0.5,
                scale = FALSE, tolerance = 1e-6)
de <- attr(predict(e, x, decision.values = TRUE), "decision.values")
put(list(inp = sum(x), dec = abs(unname(drop(de)))), "svmkr", need)
