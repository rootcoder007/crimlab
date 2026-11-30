# gocoef() lays out the coefficients of gologt() by threshold.

test_that("gocoef() tables are the fit's estimates by threshold", {
  set.seed(8)
  n <- 300
  d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
  u <- runif(n)
  d$risk <- 1 + (u < plogis(0.5 + 0.8 * d$race)) +
    (u < plogis(-1 + 0.1 * d$race - 0.3 * d$age))
  g <- gologt(d, "risk", c("race", "age"), par = "age")
  t <- gocoef(g)
  cf <- g$coef
  expect_equal(unname(t$est[, "race"]), cf$est[cf$term == "race"],
      tolerance = testthat_tolerance())
  expect_equal(unname(t$se[, "race"]), cf$se[cf$term == "race"],
      tolerance = testthat_tolerance())
  expect_equal(unname(t$est[, "age"]), rep(cf$est[cf$term == "age"], 2),
      tolerance = testthat_tolerance())
  expect_identical(rownames(t$est), cf$thr[cf$term == "(Intercept)"])
  expect_identical(t$wald$term, g$wald$term)
})
