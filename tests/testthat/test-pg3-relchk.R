# The readings of the relchk() help page.

test_that("relchk() reads every labelling and contrast of its help", {
  tab <- matrix(c(20, 10, 5, 80, 90, 45), 3,
                dimnames = list(c("A", "B", "C"), c("yes", "no")))
  r <- relchk(tab, 2.25, ref = "B", event = "yes")
  expect_equal(nrow(r$reads), 3 * 3 * 2 * (3 + 2 - 2),
      tolerance = testthat_tolerance())
  one <- r$reads[r$reads$grp == "rows" & r$reads$group == "A" &
                   r$reads$ref == "B" & r$reads$event == "yes", ]
  a <- 20
  b <- 80
  c <- 10
  d <- 90
  v <- c(or = a * d / (b * c), rr = (a / (a + b)) / (c / (c + d)),
         rd = a / (a + b) - c / (c + d))
  expect_equal(one$value[match(c("or", "rr", "rd"), one$type)], unname(v),
               tolerance = 1e-14)
  expect_identical(r$verdict, "holds")
  expect_equal(r$tol, 0.5 * 10^-2, tolerance = testthat_tolerance())
})
