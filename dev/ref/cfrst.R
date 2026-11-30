# Reference values of tests/testthat/test-cfrst.R: the predictions and the
# average treatment effect of grf::causal_forest() (600 trees, seed 1,
# one thread) on cfdat(1500, seed = 11) of the test file (taken from it
# unchanged). From the package root:
#   Rscript dev/ref/cfrst.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "grf"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-cfrst.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("cfdat"))) eval(e)
}
z <- cfdat(1500, seed = 11)
cf <- grf::causal_forest(z$x, z$y, z$d, num.trees = 600, seed = 1,
                         num.threads = 1)
ag <- grf::average_treatment_effect(cf)
put(list(inp = c(sum(z$x), sum(z$y)), tau = predict(cf)$predictions,
         ate = unname(ag[c("estimate", "std.err")])), "cfrst", need)
