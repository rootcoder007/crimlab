# Reference values of tests/testthat/test-clgt.R: the conditional logit
# of survival::coxph() with method = "exact" and strata(case) (the call
# survival::clogit() builds) on cg_dat() of the test file. From the
# package root:
#   Rscript dev/ref/clgt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "survival"
source(file.path("dev", "ref", "put.R"))

set.seed(4)
d <- expand.grid(alt = 1:4, case = 1:60)
d$dist <- round(runif(nrow(d), 0, 4), 2)
d$tg <- rpois(nrow(d), 5)
u <- -0.7 * d$dist + 0.2 * d$tg - log(-log(runif(nrow(d))))
d$y <- as.numeric(ave(u, d$case, FUN = function(v) v == max(v)))
s <- survival::coxph(survival::Surv(rep(1, nrow(d)), y) ~ dist + tg +
                       survival::strata(case), data = d, method = "exact")
put(list(inp = c(sum(d$dist), sum(d$tg), sum(d$y)), est = unname(coef(s)),
         se = unname(sqrt(diag(vcov(s))))), "clgt", need)
