# hlmfit(): the edges of its formula and arguments, refused in its own
# words or fitted as written.

hd <- function() {
  set.seed(4)
  d <- data.frame(g = rep(1:10, each = 5), x = rnorm(50), o = rnorm(50))
  d$y <- 1 + d$x + rep(rnorm(10), each = 5) + rnorm(50)
  d
}

test_that("an offset is refused, not dropped", {
  expect_error(hlmfit(y ~ x + offset(o) + (1 | g), hd()),
               "^hlmfit: offset\\(\\) terms are not fitted")
})

test_that("a term taken away after the random intercept is honoured", {
  d <- hd()
  a <- hlmfit(y ~ x + (1 | g) - 1, d)
  b <- hlmfit(y ~ 0 + x + (1 | g), d)
  expect_named(a$coefficients, "x")
  expect_identical(a$coefficients, b$coefficients)
  expect_identical(a$logLik, b$logLik)
  expect_error(hlmfit(y ~ x - (1 | g), d), "cannot be taken away")
})

test_that("REML must be TRUE or FALSE; 1L in the random term is 1", {
  d <- hd()
  for (v in list("yes", NA, 1, c(TRUE, FALSE), NULL)) {
    expect_error(hlmfit(y ~ x + (1 | g), d, REML = v),
                 "^hlmfit: `REML` must be TRUE or FALSE\\.$")
  }
  expect_identical(hlmfit(y ~ x + (1L | g), d)$logLik,
                   hlmfit(y ~ x + (1 | g), d)$logLik)
})

test_that("every group of one row is refused, as lme4 refuses it", {
  set.seed(3)
  d <- data.frame(g = 1:30, x = rnorm(30))
  d$y <- d$x + rnorm(30)
  expect_error(hlmfit(y ~ x + (1 | g), d),
               "^hlmfit: the grouping needs at least two groups and fewer")
})

test_that("the formula, the data and the response are checked first", {
  d <- hd()
  expect_error(hlmfit(~ x + (1 | g), d), "with a response")
  expect_error(hlmfit(y ~ x + (1 | g), 1:3), "`data` must be a data frame")
  d$t <- letters[seq_len(50) %% 26 + 1]
  expect_error(hlmfit(t ~ x + (1 | g), d), "the response must be numeric")
})
