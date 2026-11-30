qa <- list(lbar = 3, ra = 0.9, mu = 1.5, cyc = 4, nrec = 48)

test_that("erlcyc takes a given lag and checks lags, rules and targets", {
  e <- erlcyc(lbar = 3, ra = 0.9, mu = 1.5, tgt = 0.3, cyc = 4, nrec = 48,
              lag = 0.5)
  expect_s3_class(e, "erlcyc")
  expect_error(erlcyc(lbar = 3, ra = 0.9, mu = 1.5, cyc = 4, nrec = 48,
                      lag = 99),
               "`lag` must be \"emw\", \"mu\" or one number")
  expect_error(erlcyc(lbar = 3, ra = 0.9, mu = 1.5, cyc = 4, nrec = 48,
                      rules = character(0)),
               "`rules` must name one rule at least")
  expect_error(erlcyc(lbar = 1e7, ra = 0, mu = 1, tgt = 1e-12, cyc = 4,
                      nrec = 48),
               "no number of servers up to 1e6 meets the target")
})

test_that("qdes checks the periods and the service law", {
  q <- function(...) {
    a <- utils::modifyList(c(qa, list(s = 3, nrep = 2, ncyc = 2)), list(...))
    do.call(qdes, a)
  }
  expect_error(q(plen = 3),
               "`plen` must divide the cycle `cyc` into whole periods")
  expect_error(q(nrec = 50),
               "`nrec` must be a multiple of the periods, at most 1e5")
  expect_error(q(svc = list(d = 1)), "`svc\\$d` must be one law name")
  expect_error(q(svc = TRUE),
               "`svc` must be NULL, a law name, a list or durations")
})

test_that("qdesv checks its variances and laws", {
  q <- function(...) {
    a <- utils::modifyList(c(qa, list(s = 3, nrep = 2, ncyc = 2)), list(...))
    do.call(qdesv, a)
  }
  expect_error(q(cv2 = seq(0.1, 5.1, by = 0.1)), "`cv2` must hold 1 to 50")
  expect_error(q(cv2 = 2, law = "erlang"),
               "`cv2` = 2: the erlang law must have `cv2` = 1 / k")
  expect_error(q(cv2 = 0.5, law = "h2"), "the h2 law must have `cv2` from 1")
  expect_error(q(law = "foo"), "`law` must be one of")
})

test_that("knnfit checks `k` for a numeric outcome", {
  set.seed(1)
  x <- matrix(rnorm(20), 10)
  expect_error(knnfit(x, rnorm(10), k = 10), "`k` must be between 1 and 9")
  expect_error(knnfit(x, rnorm(10), k = 2.5), "`k` must be a whole number")
})

test_that("gaopt checks bounds and seeds and crosses at one point", {
  f <- function(b) sum(b)
  expect_error(gaopt(f, 2, "real", lo = 0, hi = c(1, 1)),
               "`lo` and `hi` must have one bound per gene, 2")
  expect_error(gaopt(f, 2, "real", lo = c(0, 1), hi = c(1, 1)),
               "`lo` must be below `hi` for every gene")
  expect_error(gaopt(f, 2, seed = 2147483647),
               "`seed` \\+ `gen` \\+ 1 must be at most 2147483647")
  expect_error(gaopt(f, 2, sigma = -1), "`sigma`")
  r <- gaopt(f, 6, xover = "onepoint", popsize = 10, maxgen = 5)
  expect_lte(r$value, 6)
  expect_identical(r$value, max(r$hist))
})

test_that("gasel checks folds and seeds", {
  set.seed(2)
  x <- matrix(rnorm(60), 20)
  y <- x[, 1L] + rnorm(20)
  expect_error(gasel(x, y, fold = 1), "`fold`")
  expect_error(gasel(x, y, seed = 2147483647, maxgen = 2),
               "`seed` \\+ `maxgen` must be at most 2147483647")
})
