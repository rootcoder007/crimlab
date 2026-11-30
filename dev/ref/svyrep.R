# Reference values of tests/testthat/test-svyrep.R: replicate standard
# errors of the survey package (svymean(), svytotal(), svyratio(),
# svyby() with svycontrast()) for six replicate designs built with
# svrepdesign() on the data and 30 bootstrap replicates of helper-svyr.R,
# and the mean bootstrap of 12 as Fay's and as a scaled bootstrap. From
# the package root:
#   Rscript dev/ref/svyrep.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survey"
source(file.path("dev", "ref", "put.R"))
for (f in c("helper-svy.R", "helper-svyr.R")) {
  source(file.path("tests", "testthat", f))
}

d <- svrdata()
RW <- svrboot(d)
rs <- rep(c(0.5, 0.8, 1), 10)
mk <- function(type, ...) {
  suppressWarnings(survey::svrepdesign(
    data = d, weights = ~w, repweights = RW, type = type,
    combined.weights = TRUE, ...
  ))
}
des <- list(
  brr = mk("BRR", mse = TRUE),
  fay = mk("Fay", rho = 0.4, mse = TRUE),
  jk1 = mk("JK1", scale = 29 / 30, mse = TRUE),
  jkn = mk("JKn", scale = 1, rscales = rs, mse = TRUE),
  oth = mk("other", scale = 5 / 30, rscales = rep(1, 30), mse = TRUE),
  boot = mk("bootstrap", mse = FALSE)
)
se <- function(x) as.numeric(survey::SE(x))
x <- lapply(des, function(s) {
  b <- survey::svyby(~v, ~region, s, survey::svymean, covmat = TRUE)
  kk <- survey::svycontrast(b, c(1, -1, 0))
  list(mean = se(survey::svymean(~y, s)), total = se(survey::svytotal(~y, s)),
       ratio = se(survey::svyratio(~y, ~x, s)), prop = se(b),
       cmp = as.numeric(c(coef(kk), survey::SE(kk))))
})
x$inp <- c(sum(d$y), sum(d$v), sum(RW))
x$m12 <- list(
  fay = se(survey::svymean(~v, mk("Fay", rho = 0.7113248654, mse = TRUE))),
  boot = se(survey::svymean(~v, mk("bootstrap", scale = 12 / 30,
                                   mse = TRUE)))
)
put(x, "svyrep", need)
