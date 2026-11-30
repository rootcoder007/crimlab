# Reference values of tests/testthat/test-corran.R: the first two
# canonical correlations of MASS::corresp() on crime() of the test file
# (Borg and Groenen 2005, Table 24.5; taken from it unchanged). From the
# package root:
#   Rscript dev/ref/corran.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "MASS"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-corran.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("crime"))) eval(e)
}
tb <- crime()
m <- suppressWarnings(MASS::corresp(tb, nf = 2))
put(list(inp = sum(tb), cor = abs(m$cor)), "corran", need)
