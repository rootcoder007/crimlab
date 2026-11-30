# Reference values of tests/testthat/test-zicnt.R: the coefficients of
# pscl::zeroinfl(dist = "negbin") on zidat() of the test file (taken from
# it unchanged). From the package root:
#   Rscript dev/ref/zicnt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "pscl"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-zicnt.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("zidat"))) eval(e)
}
d <- zidat()
m <- pscl::zeroinfl(d$y ~ d$x$x1 | d$z$z1, dist = "negbin")
put(list(inp = c(sum(d$y), sum(d$x$x1)), est = unname(coef(m))), "zicnt",
    need)
