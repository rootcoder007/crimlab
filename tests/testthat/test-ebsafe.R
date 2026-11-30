# ebsafe() (R/ebsafe.R): empirical Bayes safety of road sections, before
# and after; its print, and its refusals.

test_that("ebsafe prints and refuses rows that do not fit", {
  obs <- c(9, 11, 10, 4, 3, 5, 2, 3, 1, 2, 2, 3, 6, 5, 7, 4, 4, 3)
  pred <- c(5, 5, 5, 5, 5, 5, 2, 2, 2, 2, 2, 2, 5, 5, 5, 5, 5, 5)
  site <- rep(c("a", "b", "c"), each = 6)
  year <- rep(2018:2023, 3)
  after <- rep(rep(c(FALSE, TRUE), each = 3), 3)
  r <- ebsafe(obs, pred, k = 0.3, site = site, year = year, after = after)
  expect_output(print(r))
  expect_error(ebsafe(obs, pred[1:3], k = 0.3),
               "one value per value of `obs`, 18")
  expect_error(ebsafe(obs, pred, k = 0.3, site = site, year = year[1:3]),
               "`year` must have one value per row, 18")
})
