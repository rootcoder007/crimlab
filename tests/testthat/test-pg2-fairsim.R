# The models of the help pages of R/fairsim.R, checked against their
# definitions.

test_that("nordet() probability is 1 - (1 - p)^k with k in range", {
  set.seed(1)
  inc <- matrix(runif(40), ncol = 2)
  off <- matrix(runif(16), ncol = 2)
  r <- nordet(inc, off, radius = 0.3, p = 0.7)
  k <- vapply(seq_len(20), function(i) {
    sum(sqrt((inc[i, 1] - off[, 1])^2 + (inc[i, 2] - off[, 2])^2) <= 0.3)
  }, 0)
  expect_identical(as.numeric(r$k), k)
  expect_equal(r$prob, 1 - 0.3^k, tolerance = 1e-14)
  d <- nordet(inc, off, radius = 0.3, p = 0.7, draw = TRUE, seed = 5)
  expect_true(all(d$det %in% 0:1))
  expect_true(all(d$det[d$prob == 0] == 0))
  expect_true(all(d$det[d$prob == 1] == 1))
})

test_that("fairsim() follows its model: areas, rates and risk gap", {
  d <- fairsim(40000, groups = c("A", "B", "C"), nareas = 10, base = 0.3,
               bias = 0.5, seed = 2)
  g <- match(d$group, c("A", "B", "C"))
  expect_true(all((d$area - 1) %% 3 == g - 1))
  se <- sqrt(0.3 * 0.7 / 13000)
  expect_lt(abs(mean(d$truth[g == 2]) - 0.3), 5 * se)
  expect_lt(abs(mean(d$det[g == 1]) - 0.3), 5 * se)
  expect_lt(abs(mean(d$det[g == 3]) - 0.15), 5 * se)
  expect_lt(abs(mean(d$risk[g == 2]) - mean(d$risk[g == 1]) - 50),
            5 * 40 * sqrt(2 / 13000))
  expect_true(all(d$risk >= 0 & d$risk <= 500))
})
