# tvtspl(): the split against R's own sample.int() after set.seed().

test_that("without strata: the order of sample.int() and the sizes", {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  s <- tvtspl(23, c(0.5, 0.3, 0.2), seed = 7)
  set.seed(7)
  p <- sample.int(23)
  c1 <- floor(0.5 * 23 + 0.5)
  c2 <- floor(0.8 * 23 + 0.5)
  expect_identical(s$idx$train, sort(p[seq_len(c1)]))
  expect_identical(s$idx$eval, sort(p[(c1 + 1):c2]))
  expect_identical(s$idx$test, sort(p[(c2 + 1):23]))
  expect_equal(unname(s$count), c(12, 6, 5), tolerance = testthat_tolerance())
  expect_equal(sum(s$frac), 1, tolerance = testthat_tolerance())
})

test_that("with strata: each stratum split in turn, in level order", {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  g <- rep(c("b", "a"), c(8, 12))
  s <- tvtspl(20, c(2, 1, 1), strata = g, seed = 11)
  set.seed(11)
  want <- character(20)
  for (h in c("a", "b")) {
    r <- which(g == h)
    p <- r[sample.int(length(r))]
    m <- length(r)
    c1 <- floor(0.5 * m + 0.5)
    c2 <- floor(0.75 * m + 0.5)
    want[p] <- rep(c("train", "eval", "test"), c(c1, c2 - c1, m - c2))
  }
  expect_identical(as.character(s$set), want)
  expect_equal(as.vector(table(s$set, g)), c(6, 3, 3, 4, 2, 2),
      tolerance = testthat_tolerance())
})

test_that("a zero share, the same seed, refusals", {
  s <- tvtspl(10, c(1, 0, 1), seed = 1)
  expect_equal(unname(s$count), c(5, 0, 5), tolerance = testthat_tolerance())
  expect_identical(tvtspl(10, seed = 4)$set, tvtspl(10, seed = 4)$set)
  expect_error(tvtspl(2), "n")
  expect_error(tvtspl(10, c(0, 1, 1)), "frac")
  expect_error(tvtspl(10, c(1, 1)), "frac")
  expect_error(tvtspl(10, strata = 1:3), "strata")
  expect_error(tvtspl(10, strata = c(NA, 1:9)), "strata")
  expect_output(print(tvtspl(10)), "10 rows")
})
