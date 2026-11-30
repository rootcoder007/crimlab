# Tests of R/mtord.R (moved here from test-traffic.R).

test_that("mtord: the synthetic sample", {
  f <- file.path(Sys.getenv("W", "."), "inst/extdata/mtosamp.csv")
  if (!file.exists(f)) f <- system.file("extdata", "mtosamp.csv",
                                        package = "crimlab")
  skip_if(!nzchar(f) || !file.exists(f))
  m <- mtord(f)
  expect_output(print(m))
  expect_identical(m$nread, 12L)
  expect_identical(m$n9999, 1L)
  t <- m$tab
  expect_identical(nrow(t), 11L)
  expect_identical(t$aadt[1], 21000)
  expect_true(is.na(t$aadt[7]))
  expect_identical(t$key[5], "90010+1.200")
  expect_identical(t$counted[1:2], c(TRUE, FALSE))
  expect_identical(nrow(mtord(f, keep9999 = TRUE)$tab), 12L)
  expect_identical(m$nna, 1L)
  expect_length(m$gaps, 0)
  # one key holding two sections, and a year missing from the file
  g2 <- tempfile(fileext = ".csv")
  l <- readLines(f)
  d2 <- sub(",2023,", ",2022,", l[4], fixed = TRUE)
  d2 <- sub(",SYNTHETIC A-B,1,", ",SYNTHETIC A-B,9,", d2, fixed = TRUE)
  writeLines(c(l[1:3], d2, l[6]), g2)
  expect_warning(m2 <- mtord(g2), "1 LHRS key\\(s\\) hold more than one")
  expect_identical(m2$ndup, 2L)
  expect_setequal(m2$tab$key[1:3], c("90000+0.000/1", "90000+0.000/1",
                                     "90000+0.000/9"))
  g <- tempfile(fileext = ".csv")
  writeLines(c("LHRS,Offset", "1,2"), g)
  expect_error(mtord(g), "the file has no column Year")
})

test_that("mtord: text, lines and bytes read as the file does", {
  f <- system.file("extdata", "mtosamp.csv", package = "crimlab")
  skip_if(!nzchar(f))
  m <- mtord(f)
  expect_identical(mtord(text = readLines(f)), m)
  expect_identical(mtord(text = paste(readLines(f), collapse = "\n")), m)
  expect_identical(mtord(text = readBin(f, "raw", file.size(f))), m)
  expect_identical(mtord(text = readLines(f), keep9999 = TRUE),
                   mtord(f, keep9999 = TRUE))
  expect_error(mtord(), "exactly one of `file` and `text`")
  expect_error(mtord(f, text = "a"), "exactly one of `file` and `text`")
  expect_error(mtord(text = 1), "`text` must be")
})

test_that("mtord reads lines without a final newline and no warning", {
  l <- readLines(system.file("extdata", "mtosamp.csv", package = "crimlab"))
  expect_no_warning(m <- mtord(text = l))
  expect_identical(m, mtord(system.file("extdata", "mtosamp.csv",
                                        package = "crimlab")))
})
