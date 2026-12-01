# C_clab_r_thrtst takes a 15th argument `lim`, the R-hat and
# effective-size limits (NULL: 1.05 and 100, what thrtst() passes). With
# the R-hat limit at Inf and the size limit at 1e300 the R-hat check
# cannot fail and every finite effective size is below the limit, so the
# effective-size refusal is reached whatever the chains do.

test_that("thrtst() refuses too few effective draws", {
  d <- expand.grid(g = c("a", "b", "c"), a = 1:5, stringsAsFactors = FALSE)
  d$stops <- c(60, 50, 40, 55, 45)[d$a]
  d$srch <- c(12, 9, 8, 11, 7)[d$a]
  d$hits <- c(5, 3, 3, 4, 2)[d$a]
  expect_error(
    .Call(crimlab:::C_clab_r_thrtst, d$stops, d$srch, d$hits, d$g, d$a,
          NULL, NULL, 0.95, 2000, "pair", "bayes", 2, 200, 1,
          c(Inf, 1e300)),
    "the effective sample size of thr\\[a\\] is [0-9]+, below 1e\\+300"
  )
})
