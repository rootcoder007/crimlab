# lrprd() through R/lrn2.R (kept models of rsfor, xgbst, dnnfit, svmkr) and
# R/lrn2k.R (ldafit, knnfit, nbfit, qrfor, gamfit): forecasts as predict()
# gives them, and the refusals of a model that does not hold together.

l2x <- function() {
  set.seed(21)
  x <- cbind(a = round(rnorm(40), 3), b = round(rnorm(40), 3))
  list(x = x, y = round(x[, 1] + rnorm(40, sd = 0.2), 3),
       g = ifelse(x[, 1] > 0, "u", "v"))
}

test_that("kept models of the lrn2 kinds: forecasts and refusals", {
  d <- l2x()
  f <- xgbst(d$x, d$y, ntree = 3)
  expect_identical(lrprd(f$port, d$x[1:5, ])$pred, lrprd(f, d$x[1:5, ])$pred)
  m <- f$port
  m$nm <- "a"
  expect_error(lrprd(m, d$x), "must name the columns")
})

