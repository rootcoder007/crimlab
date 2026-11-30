# mdsbt() and gproc(): the correlation dissimilarity, the failed
# replicates and the degenerate inputs of src/mdsbt.cpp.

rat <- function() {
  set.seed(1)
  matrix(sample(1:7, 40, TRUE), 10)
}

test_that("mdsbt(diss = \"cor\") uses one minus the correlation", {
  V <- rat()
  r <- mdsbt(V, diss = "cor", nboot = 20)
  want <- 1 - stats::cor(V)
  diag(want) <- 0
  expect_equal(r$D, want, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("mdsbt() refuses too small V and constant ratings", {
  V <- rat()
  expect_error(mdsbt(V[1, , drop = FALSE]),
               "two respondents \\(rows\\) and three stimuli")
  V[, 2] <- 3
  expect_error(mdsbt(V, diss = "cor", nboot = 5),
               "stimulus 1 or 2 has constant ratings")
})

test_that("mdsbt() names the replicate with too few common ratings", {
  V <- rat()
  V[-1, 1] <- NA
  expect_error(mdsbt(V, nboot = 5),
               "replicate [0-9]+: stimuli 1 and 2 have too few respondents")
})

test_that("mdsbt() gives NA coverage when the replicates do not vary", {
  V <- rbind(c(1, 2, 3, 5), c(1, 2, 3, 5))
  r <- mdsbt(V, nboot = 5)
  expect_true(all(is.na(r$inside)))
  expect_equal(r$se, matrix(0, 4, 2), tolerance = 1e-12)
})

test_that("gproc() checks maxit and a configuration at one point", {
  X <- matrix(c(0, 1, 0, 0, 0, 1), 3)
  expect_error(gproc(list(X, X), maxit = 0),
               "`maxit` must be one whole number")
  expect_error(gproc(list(X, X * 0)),
               "configuration 2 has all its points at one place")
})
