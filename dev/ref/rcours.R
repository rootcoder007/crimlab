# Reference values of tests/testthat/test-rcours.R: the optimal cost of
# the linear programme of lpSolve::lp() for the recourse of the test
# "rcours: lpSolve's linear programme". From the package root:
#   Rscript dev/ref/rcours.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "lpSolve"
source(file.path("dev", "ref", "put.R"))

w <- c(0.7, -1.2, 0.4, 2)
x <- c(3, 1, 5, 0.5)
cc <- c(1, 3, 0.5, 4)
lo <- c(0, -Inf, 2, 0)
hi <- c(Inf, 3, Inf, Inf)
room <- c(x[1] - lo[1], hi[2] - x[2], x[3] - lo[3], x[4] - lo[4])
lp <- lpSolve::lp("min", cc, rbind(abs(w), diag(4)), c(">=", rep("<=", 4)),
                  c(sum(w * x), room))
put(list(cost = lp$objval), "rcours", need)
