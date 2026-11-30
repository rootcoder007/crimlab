# Reference values of tests/testthat/test-ppssmp.R: the inclusion
# probabilities of sampling::inclusionprobabilities() for sizes
# (3, 0, 5, 2, 10, 4) and a sample of 3. From the package root:
#   Rscript dev/ref/ppssmp.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "sampling"
source(file.path("dev", "ref", "put.R"))

put(list(pik = sampling::inclusionprobabilities(c(3, 0, 5, 2, 10, 4), 3)),
    "ppssmp", need)
