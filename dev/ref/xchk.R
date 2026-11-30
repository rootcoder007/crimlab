# Reference values of tests/testthat/test-xchk.R: the rate ratio of cx
# from lme4::glmer() (Poisson, random intercept by rc, Laplace) on the
# person-years of the test "cxvol()'s count model is the Laplace fit of
# the matched frame". From the package root:
#   Rscript dev/ref/xchk.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "lme4"
source(file.path("dev", "ref", "put.R"))

set.seed(21)
n <- 240
p <- data.frame(
  year = rep(2025:2026, n / 2),
  gender = sample(c("Male", "Female"), n, TRUE),
  age = sample(c("18 to 24", "25 to 49", "50+"), n, TRUE),
  rc = sample(c("A", "B", "C", "D", "E"), n, TRUE),
  cx = rep(0:1, each = n / 2)
)
u <- c(A = -0.3, B = 0, C = 0.2, D = 0.4, E = -0.1)
p$vm <- rpois(n, exp(-0.5 + 0.35 * p$cx + u[p$rc]))
m <- lme4::glmer(vm ~ cx + age + gender + factor(year) + (1 | rc), p,
                 poisson, nAGQ = 1)
put(list(inp = sum(p$vm), irr = exp(lme4::fixef(m)[["cx"]])), "xchk", need)
