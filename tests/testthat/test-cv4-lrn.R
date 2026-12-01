# nbfit() and rsfor(): the kernels' checks of the data and of a kept
# model (src/nbfit.cpp, src/rsfor.cpp), and the mortality prediction.

kn <- function(...) crimlab:::.l2k("nbfit", list(...))

nbd <- function() {
  set.seed(3)
  list(x = cbind(rnorm(20), rnorm(20)), y = rep(0:1, c(5, 15)))
}

test_that("the naive Bayes kernel takes the class shares as the prior", {
  d <- nbd()
  r <- kn(x = d$x, ncat = c(0, 0), y = d$y, laplace = 0)
  expect_equal(r$prior, c(0.25, 0.75))
})

test_that("the naive Bayes kernel checks ncat, classes, prior and codes", {
  x <- cbind(rep(0:1, 10), rnorm(20))
  y <- rep(0:1, each = 10)
  pr <- c(0.5, 0.5)
  expect_error(kn(x = x, ncat = c(0.5, 0), y = y, laplace = 0, prior = pr),
               "`ncat` must be 2 level counts")
  expect_error(kn(x = x, ncat = c(0, 0), y = c(0, rep(1, 19)), laplace = 0,
                  prior = pr),
               "class 0 has one row")
  expect_error(kn(x = x, ncat = c(0, 0), y = y, laplace = 0,
                  prior = c(0.6, 0.6)),
               "`prior` must be 2 positive numbers that sum to 1")
  expect_error(kn(x = x + 0.5, ncat = c(2, 0), y = y, laplace = 0,
                  prior = pr),
               "column 1 of `x` must hold the level codes 0 to 1")
  expect_error(kn(x = cbind(rep(0:1, each = 10), rnorm(20)), ncat = c(0, 0),
                  y = y, laplace = 0, prior = pr),
               "column `x1` is constant in class 0")
})

test_that("the naive Bayes kernel checks a kept model and its newx", {
  d <- nbd()
  g <- nbfit(data.frame(a = factor(rep(1:2, 10)), b = d$x[, 2]), d$y)
  m <- g$mdl
  expect_error(kn(mdl = m, newx = cbind(5, 0)),
               "column 1 of `newx` holds a category not seen in `x`")
  m2 <- m
  m2$prior <- c(1, 0, 0)
  expect_error(kn(mdl = m2, newx = cbind(0, 0)),
               "do not match its classes and columns")
  m3 <- m
  m3$tab <- NULL
  expect_error(kn(mdl = m3, newx = cbind(0, 0)),
               "`tab` must be a numeric matrix")
  expect_error(kn(mdl = m, newx = matrix(numeric(0), 0, 2)),
               "`newx` must be a numeric matrix")
})

rsd <- function() {
  set.seed(2)
  n <- 40
  list(x = cbind(rnorm(n), rexp(n)), tm = rexp(n) + 0.1,
       ev = rbinom(n, 1, 0.7))
}

test_that("lrprd(type = \"mort\") of a survival forest is the summed CHF", {
  d <- rsd()
  f <- rsfor(d$tm, d$ev, d$x, ntree = 5, minnode = 5)
  r <- lrprd(f, d$x[1:3, ], type = "mort")
  p <- predict(f, d$x[1:3, ])
  expect_equal(r$pred, p$mort, tolerance = testthat_tolerance())
  expect_equal(r$pred, rowSums(p$chf), tolerance = testthat_tolerance())
})

test_that("the survival forest kernel checks mtry and ntree", {
  d <- rsd()
  k <- function(...) {
    a <- list(time = d$tm, event = d$ev, x = d$x, ntree = 5, minnode = 5,
              nsplit = 2, imp = FALSE, nm = c("a", "b"), seed = 1)
    m <- list(...)
    a[names(m)] <- m
    crimlab:::.sv("rsfor", a, "list")
  }
  expect_error(k(mtry = 5), "`mtry` must be between 1 and 2")
  expect_error(k(mtry = 1.5), "`mtry` must be a whole number")
  expect_error(k(ntree = 0), "`ntree` must be one whole number")
})

test_that("a survival forest model without its cuts is refused", {
  d <- rsd()
  f <- rsfor(d$tm, d$ev, d$x, ntree = 5, minnode = 5)
  m <- f$port
  m$cut <- NULL
  expect_error(lrprd(m, d$x[1:3, ]), "cut")
})
