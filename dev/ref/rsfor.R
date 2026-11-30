# Reference values of tests/testthat/test-rsfor.R: the log-rank chi-square
# of survival::survdiff() on the eight times of the test "the log-rank
# statistic matches its definition and survdiff". From the package root:
#   Rscript dev/ref/rsfor.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survival"
source(file.path("dev", "ref", "put.R"))

t <- c(2, 3, 3, 5, 7, 8, 9, 12)
d <- c(1, 1, 0, 1, 1, 0, 1, 1)
g <- c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
put(list(chisq = survival::survdiff(survival::Surv(t, d) ~ g)$chisq),
    "rsfor", need)
