# Reference values of tests/testthat/test-nbfit.R: the posteriors of
# e1071::naiveBayes() on nx, ny of the test file. From the package root:
#   Rscript dev/ref/nbfit.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "e1071"
source(file.path("dev", "ref", "put.R"))

set.seed(14)
nx <- data.frame(a = rnorm(60), g = factor(sample(c("u", "v", "w"), 60,
                                                  TRUE)))
ny <- factor(ifelse(nx$a + (nx$g == "u") + rnorm(60, sd = 0.5) > 0.5,
                    "yes", "no"))
m <- e1071::naiveBayes(nx, ny)
put(list(inp = sum(nx$a), post = unname(predict(m, nx, type = "raw"))),
    "nbfit", need)
