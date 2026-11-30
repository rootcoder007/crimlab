# HSM (2010) tables 8-8 and 8-9: present values of benefits and costs.
hsm88 <- data.frame(
  proj = c("Intersection 2", "Segment 5", "Segment 7", "Segment 6",
           "Segment 1", "Segment 2", "Intersection 12", "Intersection 11",
           "Intersection 7"),
  pvb = c(33437850, 7829600, 7e6, 6.5e6, 3517400, 2936700, 1.8e6, 1.4e6,
          1.2e6),
  cost = c(695000, 3.5e6, 3.1e6, 2.75e6, 250000, 225000, 1e5, 230000, 2e5))

test_that("safbc reproduces the HSM chapter 8 sample problem", {
  r <- safbc(hsm88$pvb, hsm88$cost, proj = hsm88$proj)
  expect_no_error(drw(plot(r)))
  expect_equal(r$npv[1:3], c(32742850, 4329600, 3.9e6))
  expect_equal(r$rnpv, 1:9, tolerance = testthat_tolerance())
  expect_equal(r$proj[order(r$rinc)], hsm88$proj,
      tolerance = testthat_tolerance())  # table 8-11
  r2 <- safbc(rev(hsm88$pvb), rev(hsm88$cost), proj = rev(hsm88$proj))
  expect_equal(r2$proj[order(r2$rinc)], hsm88$proj,
      tolerance = testthat_tolerance())
})

test_that("safbc present values and cost-effectiveness", {
  r <- safbc(c(20000, 50000), c(1e5, 3e5), i = 0.04, y = 20, red = c(2, 4))
  pa <- sum(1.04^-(1:20))
  expect_equal(r$pvb, c(20000, 50000) * pa, tolerance = 1e-12)
  expect_equal(r$ceff, c(5e4, 7.5e4))
  expect_equal(safbc(10, 5, i = 0, y = 3)$pvb, 30,
      tolerance = testthat_tolerance())
  # equal cost: the larger benefit wins
  e <- safbc(c(10, 12), c(5, 5))
  expect_equal(e$rinc, c(2L, 1L), tolerance = testthat_tolerance())
  # BCR at most 1: not ranked
  expect_true(is.na(safbc(c(10, 4), c(5, 5))$rinc[2]))
})

test_that("safbc refusals", {
  expect_error(safbc(1, 0), "positive")
  expect_error(safbc(1:2, 1), "one value per value")
  expect_error(safbc(1, 1, i = 0.03), "`y` is needed")
  expect_error(safbc(1, 1, red = 1:2), "one value per project")
})
