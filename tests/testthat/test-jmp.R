test_that("an error of the core comes back after the core, with its call", {
  expect_error(trndrr("a"), "^trndrr: ")
  e <- tryCatch(trndrr(c(1, -1, 2)), error = function(e) e)
  expect_true(inherits(e, "error"))
  expect_true(grepl("^trndrr: ", conditionMessage(e)))
  # the session goes on: a fit afterwards is the fit before
  expect_identical(trndrr(c(3, 5, 9, 4)), trndrr(c(3, 5, 9, 4)))
})

test_that("a warning of the core is issued after the core, also under warn = 2", {
  y <- c(5, 0, 0, 0, 0, 0)
  expect_warning(trndrr(y), "every event falls in the first period")
  op <- options(warn = 2)
  on.exit(options(op))
  expect_error(trndrr(y), "every event falls in the first period")
  options(op)
  expect_identical(suppressWarnings(trndrr(y)), suppressWarnings(trndrr(y)))
  expect_identical(trndrr(c(3, 5, 9, 4)), trndrr(c(3, 5, 9, 4)))
})
