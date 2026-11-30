# Reference values of tests/testthat/test-nstlgt.R: the log-likelihood of
# nnet::multinom() (reltol 1e-14) on nldat(600) of the test file (taken
# from it unchanged). From the package root:
#   Rscript dev/ref/nstlgt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "nnet"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-nstlgt.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("nldat"))) eval(e)
}
d <- nldat(600)
f <- nnet::multinom(y ~ x1 + x2, data.frame(y = d$y, d$x), trace = FALSE,
                    reltol = 1e-14, maxit = 1000)
put(list(inp = sum(d$x), ll = as.numeric(logLik(f))), "nstlgt", need)
