# Reference values of tests/testthat/test-shmin.R: the optimal staff
# totals of the integer programme of lpSolve::lp() (cover 24 hourly
# demands with shifts of 4, 8, 10 and 12 hours) of the test "against an
# integer program". From the package root:
#   Rscript dev/ref/shmin.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "lpSolve"
source(file.path("dev", "ref", "put.R"))

d <- c(3, 2, 2, 2, 3, 5, 7, 8, 8, 7, 6, 6, 6, 7, 8, 9, 9, 8, 7, 6, 5, 4,
       4, 3)
tot <- vapply(c(4, 8, 10, 12), function(len) {
  a <- t(vapply(0:23, function(h) {
    v <- numeric(24)
    v[(h - 0:(len - 1)) %% 24 + 1] <- 1
    v
  }, numeric(24)))
  lpSolve::lp("min", rep(1, 24), a, rep(">=", 24), d, all.int = TRUE)$objval
}, 0)
put(list(tot = tot), "shmin", need)
