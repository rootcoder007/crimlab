# Reference values of tests/testthat/test-pmeta.R: the DerSimonian-Laird
# pooled estimate and tau^2 of metafor::rma(method = "DL") on the five
# studies of the test "pmeta fixed and DerSimonian-Laird pooling by hand".
# From the package root:
#   Rscript dev/ref/pmeta.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "metafor"
source(file.path("dev", "ref", "put.R"))

y <- c(0.2, 0.5, 0.1, 0.4, 0.9)
s <- c(0.1, 0.2, 0.15, 0.1, 0.3)
mr <- metafor::rma(y, sei = s, method = "DL")
put(list(est = as.numeric(mr$b), tau2 = mr$tau2), "pmeta", need)
