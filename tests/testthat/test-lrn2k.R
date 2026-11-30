# Tests of R/lrn2k.R (moved here from test-lrn2.R).

l2x <- function() {
  set.seed(21)
  x <- cbind(a = round(rnorm(40), 3), b = round(rnorm(40), 3))
  list(x = x, y = round(x[, 1] + rnorm(40, sd = 0.2), 3),
       g = ifelse(x[, 1] > 0, "u", "v"))
}

test_that("kept models of the lrn2k kinds: the model, its fit, its JSON", {
  d <- l2x()
  for (f in list(knnfit(d$x, d$g), ldafit(d$x, d$g), nbfit(d$x, d$g))) {
    a <- lrprd(f, d$x[1:5, ])$pred
    expect_identical(lrprd(f$mdl, d$x[1:5, ])$pred, a)
    expect_length(a, 5L)
  }
})
