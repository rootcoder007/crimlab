# Reference values of tests/testthat/test-lrnrf.R: the confusion counts
# and unscaled importances of randomForest::randomForest() (300 trees,
# stratified samples of 300 per class, set.seed(1)) on rdat() of the test
# file (taken from it unchanged). From the package root:
#   Rscript dev/ref/lrnrf.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "randomForest"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-lrnrf.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("rdat"))) eval(e)
}
d <- rdat()
set.seed(1)
r <- randomForest::randomForest(d$x, d$y, ntree = 300, importance = TRUE,
                                strata = d$y, sampsize = c(300, 300))
put(list(inp = sum(d$x), conf = as.numeric(r$confusion[, 1:2]),
         imp = unname(randomForest::importance(r, scale = FALSE)[, 1:3])),
    "lrnrf", need)
