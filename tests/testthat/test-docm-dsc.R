# The formulas of the help pages of freqtbl(), misspat() and misssmry(),
# computed from their definitions and compared with the functions.

test_that("freqtbl() percentages are 100 n_v / N and 100 n_v / (N - N_NA)", {
  v <- c("b", "a", "b", NA, "c", "b", NA, "a")
  r <- freqtbl(v)
  nv <- c(b = 3, a = 2, c = 1)
  expect_identical(r$value, c("b", "a", "c", NA))
  expect_identical(r$n, c(3L, 2L, 1L, 2L))
  expect_equal(r$pct, 100 * c(nv, 2) / 8, ignore_attr = TRUE,
               tolerance = 1e-15)
  expect_equal(r$pctvalid[1:3], 100 * nv / 6, ignore_attr = TRUE,
               tolerance = 1e-15)
  expect_true(is.na(r$pctvalid[4L]))
  # folded tail: pct still sums to 100
  f <- freqtbl(v, maxlvl = 1)
  expect_identical(f$value, c("b", "(other)", NA))
  expect_equal(f$pct, 100 * c(3, 3, 2) / 8, tolerance = 1e-15)
  expect_true(all(is.na(freqtbl(c(NA, NA))$pctvalid)))
})

test_that("misspat() pctrows is 100 n_p / N over the X/. codes", {
  d <- data.frame(a = c(NA, 1, NA, 4, 5), b = c(NA, 2, 3, 4, NA))
  r <- misspat(d)
  code <- paste0(ifelse(is.na(d$a), "X", "."), ifelse(is.na(d$b), "X", "."))
  tb <- table(code)
  expect_setequal(r$pattern, names(tb))
  expect_equal(r$pctrows, 100 * as.vector(tb[r$pattern]) / 5,
               tolerance = 1e-15)
  expect_identical(r$n_rows, as.integer(tb[r$pattern]))
  expect_identical(r$pattern[1L], "..")
})

test_that("misssmry() percentages are 100 M / (n p) and 100 C / n", {
  d <- data.frame(a = c(1, NA, 3, NaN), b = c("", NA, "x", "y"), c = 1:4)
  r <- misssmry(d)
  M <- sum(is.na(d))
  C <- sum(stats::complete.cases(d))
  expect_identical(unname(r[c("n_missing", "n_complete_rows")]),
                   c(M, C) + 0)
  expect_equal(unname(r["pct_missing"]), 100 * M / (4 * 3),
               tolerance = 1e-15)
  expect_equal(unname(r["pct_complete_rows"]), 100 * C / 4,
               tolerance = 1e-15)
})
