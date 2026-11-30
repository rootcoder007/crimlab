# Reference values of tests/testthat/test-mlvlgt.R: lme4::glmer() random
# intercept logits (bobyqa, rhoend 1e-9) with 7 quadrature points and by
# Laplace on mlu() of the test file (taken from it unchanged): fixed
# effects, sigma, log-likelihood, standard errors and modes. From the
# package root:
#   Rscript dev/ref/mlvlgt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "lme4"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-mlvlgt.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("mlu"))) eval(e)
}
d <- mlu()
ct <- lme4::glmerControl(optimizer = "bobyqa",
                         optCtrl = list(rhobeg = 1e-3, rhoend = 1e-9))
f <- lme4::glmer(y ~ x + (1 | g), d, binomial, nAGQ = 7, control = ct)
f1 <- lme4::glmer(y ~ x + (1 | g), d, binomial, nAGQ = 1, control = ct)
put(list(
  inp = c(sum(d$x), sum(d$y)),
  q7 = list(est = unname(lme4::fixef(f)),
            sigma = unname(sqrt(unlist(lme4::VarCorr(f)))),
            ll = as.numeric(logLik(f)),
            se = unname(sqrt(diag(as.matrix(vcov(f))))),
            mode = lme4::ranef(f)$g[, 1]),
  q1 = list(est = unname(lme4::fixef(f1)), ll = as.numeric(logLik(f1)))
), "mlvlgt", need)
