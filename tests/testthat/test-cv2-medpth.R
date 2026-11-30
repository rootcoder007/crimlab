# medpth(): the refusals of empty outcomes and of `n` with regression,
# and the regression form with mediator values and the bootstrap.

mdreg <- function() {
  set.seed(2)
  a <- rep(c("men", "women"), each = 30)
  m <- rnorm(60, ifelse(a == "men", 1, 0))
  y <- 0.5 * m + 0.3 * (a == "women") + rnorm(60, sd = 0.2)
  list(y = y, a = a, m = m)
}

test_that("medpth refuses an empty y and `n` with regression", {
  expect_error(medpth(numeric(0), character(0), character(0)),
               "`y` must have at least one value")
  d <- mdreg()
  expect_error(medpth(d$y, d$a, d$m, n = rep(1, 60), est = "reg"),
               "`n` is for `est = \"plug\"` only")
})

test_that("medpth regression: controlled effects at mval, bootstrap", {
  d <- mdreg()
  r <- medpth(d$y, d$a, d$m, est = "reg", ref = "men", mval = c(0, 1))
  r0 <- medpth(d$y, d$a, d$m, est = "reg", ref = "men")
  expect_true(nrow(r$eff) > nrow(r0$eff))
  b <- medpth(d$y, d$a, d$m, est = "reg", ref = "men", nboot = 5, seed = 1)
  expect_identical(b$eff$est, r0$eff$est)
  expect_false(identical(b$eff, r0$eff))
})
