# Reference values of tests/testthat/test-pg3-rpt.R: the Rao-Scott
# first-order statistic of survey::svychisq(statistic = "Chisq") on the
# weighted two-way table of the test "rscchi() Pearson statistic is the
# weighted formula". From the package root:
#   Rscript dev/ref/pg3-rpt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survey"
source(file.path("dev", "ref", "put.R"))

set.seed(9)
n <- 200
x <- sample(1:2, n, TRUE)
y <- sample(1:3, n, TRUE)
w <- runif(n, 1, 3)
ds <- survey::svydesign(ids = ~1, weights = ~w,
                        data = data.frame(x = factor(x), y = factor(y), w))
s <- survey::svychisq(~ x + y, ds, statistic = "Chisq")
put(list(inp = c(sum(x), sum(y), sum(w)), rs1 = unname(s$statistic)),
    "pg3-rpt", need)
