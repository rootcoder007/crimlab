# Reference values of tests/testthat/test-lrnbst.R: fitted values and
# training errors of gbm::gbm() (20 trees, depth 3, shrinkage 0.1, no
# bagging, 4 rows per node, case weights) for four families on bdat() of
# the test file (taken from it unchanged). From the package root:
#   Rscript dev/ref/lrnbst.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "gbm"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-lrnbst.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("bdat"))) eval(e)
}
d <- bdat()
fams <- c("gaussian", "bernoulli", "poisson", "adaboost")
out <- lapply(stats::setNames(fams, fams), function(fam) {
  y <- switch(fam, poisson = d$yp, gaussian = d$yg, d$yb)
  g <- gbm::gbm(y ~ ., data = cbind(d$x, y = y), distribution = fam,
                weights = d$w, n.trees = 20, interaction.depth = 3,
                shrinkage = 0.1, bag.fraction = 1, n.minobsinnode = 4,
                verbose = FALSE)
  list(fit = predict(g, d$x, n.trees = 20), dev = g$train.error)
})
put(c(list(inp = c(sum(d$x$a), sum(d$yg), sum(d$w))), out), "lrnbst", need)
