# Reference values of tests/testthat/test-cldfr.R: the scaling of
# MASS::lda() on the speaker data of the test "cldfr solves Sb v = lambda
# Sw v with v' Sw v = 1" (absolute values: the signs are arbitrary). From
# the package root:
#   Rscript dev/ref/cldfr.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "MASS"
source(file.path("dev", "ref", "put.R"))

set.seed(21)
spk <- rep(letters[1:5], each = 6)
x <- matrix(rnorm(90), 30) + matrix(rnorm(15, sd = 2), 5)[as.integer(
  factor(spk)), ]
put(list(inp = sum(x), scal = abs(unname(MASS::lda(x, spk)$scaling))),
    "cldfr", need)
