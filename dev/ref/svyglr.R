# Reference values of tests/testthat/test-svyglr.R: coefficients and
# standard errors of survey::svyglm() on the data of helper-svyr.R (the
# stratified cluster design, the Fay replicate design, strata of one
# unit with options(survey.lonely.psu = "adjust")). From the package root:
#   Rscript dev/ref/svyglr.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survey"
source(file.path("dev", "ref", "put.R"))
for (f in c("helper-svy.R", "helper-svyr.R")) {
  source(file.path("tests", "testthat", f))
}

d <- svrdata()
RW <- svrboot(d)
cs <- function(m) list(est = unname(coef(m)), se = unname(survey::SE(m)))
ds <- survey::svydesign(ids = ~block, strata = ~region, weights = ~w,
                        data = d)
dr <- survey::svrepdesign(data = d, weights = ~w, repweights = RW,
                          type = "Fay", rho = 0.2, mse = TRUE,
                          combined.weights = TRUE)
x <- list(
  inp = c(sum(d$yg), sum(d$a), sum(RW)),
  gau = cs(survey::svyglm(yg ~ a + age + sex, ds)),
  bin = cs(survey::svyglm(yb ~ a + sex, ds, family = quasibinomial(),
                          epsilon = 1e-14, maxit = 100)),
  poi = cs(survey::svyglm(yc ~ a + age + offset(log(e)), ds,
                          family = quasipoisson(), epsilon = 1e-14,
                          maxit = 100)),
  fay = cs(survey::svyglm(yb ~ a, dr, family = quasibinomial(),
                          epsilon = 1e-14, maxit = 100))
)
st <- ifelse(d$block == 17, "lone2", d$region)
st <- ifelse(d$block == 18, "lone", st)
options(survey.lonely.psu = "adjust")
ds <- survey::svydesign(ids = ~block, strata = ~st, weights = ~w,
                        data = cbind(d, st = st))
x$lone <- unname(survey::SE(survey::svyglm(yb ~ a + sex, ds,
                                           family = quasibinomial(),
                                           epsilon = 1e-14, maxit = 100)))
put(x, "svyglr", need)
