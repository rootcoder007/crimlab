# Tests of R/erlcmp.R (moved here from test-erlstf.R and test-cv1-s2.R).

test_that("erlcmp tabulates the rules as the paper does", {
  lam <- 20 + 15 * sin(2 * pi * (0:11) / 12)
  r <- erlcmp(lam, mu = 0.5, tgt = 0.2, rules = c("none", "inf"),
              nstep = 10)
  expect_output(print(r))
  for (u in c("none", "inf")) {
    s <- erlstf(lam, 0.5, tgt = 0.2, by = "pw", lag = u, tv = TRUE,
                nstep = 10)
    w <- r$tab$rule == u
    expect_equal(r$tab$shrs[w], sum(s$tab$c), tolerance = testthat_tolerance())
    expect_equal(r$tab$nover[w], sum(s$tab$pdmax > 0.22),
        tolerance = testthat_tolerance())
    expect_equal(r$tab$pdmax[w], max(s$tv$pd), tolerance = testthat_tolerance())
    expect_equal(r$curve$pd[r$curve$rule == u], s$tv$pd,
        tolerance = testthat_tolerance())
  }
  expect_error(erlcmp(lam, 0.5, rules = "x"), "`rules` must be among")
  expect_error(erlcmp(lam, 0.5, tgt = 2), "erlcmp: `tgt` must be a share")
})

test_that("print.erlcmp() shows the target and the table", {
  r <- erlcmp(6 + 4 * sin(2 * pi * (0:23) / 24), mu = 1, tgt = 0.2,
              rules = c("none", "mean"), nstep = 10)
  expect_output(expect_identical(print(r), r),
                "target P(delay) 0.2", fixed = TRUE)
})
