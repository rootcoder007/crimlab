# Reference values of tests/testthat/test-adlas.R: the coefficients of
# glmnet::glmnet() with penalty factors w = (0.5, 1, 1, 2), unstandardised,
# at lambda 0.1 sum(w) / 4 (glmnet rescales its penalty factors to sum to
# the number of columns), on the data of the test "penalty factors: a zero
# keeps a column, glmnet agrees". From the package root:
#   Rscript dev/ref/adlas.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "glmnet"
source(file.path("dev", "ref", "put.R"))

set.seed(6)
x <- matrix(rnorm(240), 60)
y <- x[, 1] + 0.5 * x[, 2] + rnorm(60)
w <- c(0.5, 1, 1, 2)
h <- glmnet::glmnet(x, y, penalty.factor = w, standardize = FALSE,
                    lambda = 0.1 * sum(w) / 4, thresh = 1e-14)
put(list(inp = c(sum(x), sum(y)), coef = as.vector(coef(h))), "adlas", need)
