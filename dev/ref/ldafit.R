# Reference values of tests/testthat/test-ldafit.R: the posteriors and the
# scaling (absolute values) of MASS::lda() and the posteriors of
# MASS::qda() on lx, ly of the test file. From the package root:
#   Rscript dev/ref/ldafit.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "MASS"
source(file.path("dev", "ref", "put.R"))

set.seed(12)
lx <- cbind(a = rnorm(90), b = rnorm(90), c = rnorm(90))
ly <- factor(sample(c("p", "q", "r"), 90, TRUE))
lx[ly == "q", 1] <- lx[ly == "q", 1] + 1.5
lx[ly == "r", 2] <- lx[ly == "r", 2] * 2 - 1
m <- MASS::lda(lx, ly)
q <- MASS::qda(lx, ly)
put(list(inp = sum(lx), lda = unname(predict(m, lx)$posterior),
         scal = abs(unname(m$scaling)),
         qda = unname(predict(q, lx)$posterior)), "ldafit", need)
