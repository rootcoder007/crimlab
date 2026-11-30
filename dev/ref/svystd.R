# Reference values of tests/testthat/test-svystd.R: the age-standardised
# means by region of survey::svystandardize() with survey::svyby() and the
# contrast of the third and first region (survey::svycontrast()) on the
# data of helper-svyr.R. From the package root:
#   Rscript dev/ref/svystd.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survey"
source(file.path("dev", "ref", "put.R"))
for (f in c("helper-svy.R", "helper-svyr.R")) {
  source(file.path("tests", "testthat", f))
}

d <- svrdata()
pop <- c(a1 = 300, a2 = 500, a3 = 200)
ds <- survey::svydesign(ids = ~block, strata = ~region, weights = ~w,
                        data = d)
b <- survey::svyby(
  ~yb, ~region,
  survey::svystandardize(ds, by = ~age, over = ~region, population = pop),
  survey::svymean, covmat = TRUE
)
k <- survey::svycontrast(b, c(-1, 0, 1))
put(list(
  inp = c(sum(d$yb), sum(d$w)),
  est = unname(coef(b)), se = unname(survey::SE(b)),
  cmp = as.numeric(c(coef(k), survey::SE(k)))
), "svystd", need)
