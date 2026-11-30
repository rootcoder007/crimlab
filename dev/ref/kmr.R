# Reference values of tests/testthat/test-kmr.R: survival::survfit() by
# group with case weights (curve and numbers at risk), and its
# Nelson-Aalen cumulative hazard (ctype = 1), on the small data of the
# tests. From the package root:
#   Rscript dev/ref/kmr.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survival"
source(file.path("dev", "ref", "put.R"))

tm <- c(3, 8, 12, 5, 9)
ev <- c(1, 0, 1, 1, 1)
g <- c("a", "a", "a", "b", "b")
w <- c(4, 2, 5, 1, 3)
s <- survival::survfit(survival::Surv(tm, ev) ~ g, weights = w)
x <- list(wt = list(surv = s$surv, nrisk = s$n.risk))
tm <- c(3, 8, 8, 12, 20, 24, 5, 5, 9)
ev <- c(1, 1, 0, 1, 0, 1, 1, 1, 0)
g <- rep(c("a", "b"), c(6, 3))
x$na <- survival::survfit(survival::Surv(tm, ev) ~ g, ctype = 1)$cumhaz
put(x, "kmr", need)
