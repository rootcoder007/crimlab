# Reference values of tests/testthat/test-mnlogt.R: nnet::multinom()
# (reltol 1e-14) on mns() of the test file (taken from it unchanged):
# coefficients, standard errors and log-likelihood with and without area.
# From the package root:
#   Rscript dev/ref/mnlogt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "nnet"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-mnlogt.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("mns"))) eval(e)
}
d <- mns()
d$o <- factor(d$out, c("warn", "arrest", "cite"))
f <- nnet::multinom(o ~ age + night + area, d, trace = FALSE,
                    reltol = 1e-14, maxit = 5000)
f0 <- nnet::multinom(o ~ age + night, d, trace = FALSE, reltol = 1e-14,
                     maxit = 5000)
put(list(inp = c(sum(d$age), sum(d$night)),
         est = as.vector(t(coef(f))),
         se = as.vector(t(summary(f)$standard.errors)),
         ll = as.numeric(logLik(f)), ll0 = as.numeric(logLik(f0))),
    "mnlogt", need)
