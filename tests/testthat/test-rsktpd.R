# tripod(): the counts of the TRIPOD statement's items by study, the
# record of where items are reported, refusals.

test_that("37 items, 31 for development, 31 for validation", {
  r <- tripod()
  expect_s3_class(r, "tripod")
  expect_equal(nrow(r$tab), 37L, tolerance = testthat_tolerance())
  expect_equal(sum(r$tab$need), 31L, tolerance = testthat_tolerance())
  expect_equal(sum(tripod(type = "V")$tab$need), 31L,
      tolerance = testthat_tolerance())
  expect_equal(sum(tripod(type = "DV")$tab$need), 37L,
      tolerance = testthat_tolerance())
  expect_identical(r$tab$item[r$tab$study == "D"],
               c("10a", "10b", "14a", "14b", "15a", "15b"))
  expect_identical(r$tab$item[r$tab$study == "V"],
               c("10c", "10e", "12", "13c", "17", "19a"))
  expect_length(unique(sub("[a-z]$", "", r$tab$item)), 22L)
  expect_equal(r$miss, r$tab$item[r$tab$need], tolerance = testthat_tolerance())
})

test_that("reported items are recorded and the rest listed", {
  r <- tripod(list("1" = "title", "10B" = "sec. 2.3", "16" = TRUE,
                   "17" = "Table 4", "2" = "", "3a" = FALSE, "3b" = NA),
              type = "D")
  expect_identical(r$tab$where[r$tab$item == "10b"], "sec. 2.3")
  expect_identical(r$tab$where[r$tab$item == "16"], "yes")
  expect_true(all(is.na(r$tab$where[r$tab$item %in% c("2", "3a", "3b")])))
  # item 17 is for validation: kept, not needed
  expect_true(r$tab$done[r$tab$item == "17"])
  expect_false(r$tab$need[r$tab$item == "17"])
  expect_length(r$miss, 31L - 3L)
  expect_false(any(c("1", "10b", "16") %in% r$miss))
  expect_output(print(r), "3 of 31 items reported")
})

test_that("tripod refuses in words", {
  expect_error(tripod(c("23" = "x")), "item TRIPOD does not have: 23")
  expect_error(tripod(c("x", "y")), "named by the item identifiers")
  expect_error(tripod(setNames(c("a", "b"), c("1", "1"))),
               "names item 1 twice")
  expect_error(tripod(list("1" = c("a", "b"))), "one value per item")
  expect_error(tripod(type = "X"), "type")
})
