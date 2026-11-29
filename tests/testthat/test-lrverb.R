# lrverb(): each band of Tables 1.1 and 1.2 of the handbook and of the
# ENFSI scale, at and on both sides of its bounds.

test_that("lrverb bands the ENFSI scale as preslr does", {
  lr <- c(1, 10, 10.0001, 100, 1e3, 1e4, 1e6, 1.1e6, 0.1, 1e-7, 0, Inf)
  r <- lrverb(lr)
  expect_identical(r[["grade"]],
                   c(0L, 1L, 2L, 2L, 3L, 4L, 5L, 6L, -1L, -6L, -6L, 6L))
  expect_identical(r[["words"]][c(1, 2, 8)],
                   c("no support", "weak support", "extremely strong support"))
  expect_identical(r[["favours"]][c(1, 2, 9)], c("neither", "first", "second"))
})

test_that("lrverb bands the Nordgaard scale of Table 1.2", {
  lr <- c(1e6, 999999, 6000, 5999, 100, 99, 6, 5.99, 1 / 6, 0.16,
          1 / 100, 0.0101, 1 / 6000, 1.7e-4, 1e-6, 1.1e-6, 0)
  g <- c(4, 3, 3, 2, 2, 1, 1, 0, 0, -1, -2, -1, -3, -2, -4, -3, -4)
  expect_identical(lrverb(lr, "nordgaard")[["grade"]], as.integer(g))
})

test_that("lrverb grades Jeffreys's scale of Table 1.1", {
  lr <- c(0.5, 1, 1.0001, sqrt(10), 3.2, 10, 31, 10^1.5, 32, 100, 101)
  g <- c(0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5)
  r <- lrverb(lr, "jeffreys")
  expect_identical(r[["grade"]], as.integer(g))
  expect_identical(r[["words"]][c(3, 11)],
                   c("not worth more than a bare mention", "decisive"))
})

test_that("lrverb keeps NA and refuses bad input", {
  r <- lrverb(c(NA, 5))
  expect_true(is.na(r[["grade"]][1]))
  expect_true(is.na(r[["words"]][1]))
  expect_error(lrverb(-1), "lrverb: `lr` must be numbers from 0", fixed = TRUE)
  expect_error(lrverb("a"), "lrverb: `lr`", fixed = TRUE)
  expect_error(lrverb(1, "x"), "lrverb: `scale` must be one of", fixed = TRUE)
})
