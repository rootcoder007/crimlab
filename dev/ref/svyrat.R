# Reference values of tests/testthat/test-svyrat.R: the ratio estimate of
# the total and its standard error of survey::svyratio() and predict()
# (total = 9000) on the stratified cluster design of the test "a
# stratified cluster design: linearisation by hand". From the package
# root:
#   Rscript dev/ref/svyrat.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survey"
source(file.path("dev", "ref", "put.R"))

set.seed(7)
d <- data.frame(h = rep(1:3, each = 8), j = rep(1:12, each = 2),
                x = rpois(24, 20) + 1)
d$y <- 0.5 * d$x + rnorm(24)
d$w <- rep(c(10, 20, 15), each = 8)
d$f <- rep(c(40, 50, 60), each = 8)
des <- survey::svydesign(ids = ~j, strata = ~h, weights = ~w, fpc = ~f,
                         data = d)
pr <- predict(survey::svyratio(~y, ~x, des), total = 9000)
put(list(inp = c(sum(d$x), sum(d$y)), total = as.vector(pr$total),
         se = as.vector(pr$se)), "svyrat", need)
