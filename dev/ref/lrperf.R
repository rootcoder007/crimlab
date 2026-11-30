# Reference values of tests/testthat/test-lrperf.R: the DeLong standard
# error of the AUC of pROC::roc() on the six same-source and seven
# different-source likelihood ratios of the test "lrperf AUC, DeLong
# interval and misleading-evidence intervals". From the package root:
#   Rscript dev/ref/lrperf.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "pROC"
source(file.path("dev", "ref", "put.R"))

s <- c(5, 0.5, 30, 2, 2, 9)
d <- c(0.1, 2, 0.4, 0.05, 3, 0.7, 0.2)
ro <- pROC::roc(rep(1:0, c(6, 7)), c(s, d), levels = c(0, 1),
                direction = "<", quiet = TRUE)
put(list(se = sqrt(pROC::var(ro, method = "delong"))), "lrperf", need)
