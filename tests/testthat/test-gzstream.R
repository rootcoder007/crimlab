# A table is inflated and read in one pass (src/gunz.h gunzips(), src/csvrd.h
# Rd): the reader stops at the row after those the manifest lists and at
# the memory a table of the file may take (gunz::memcap()), and each column is
# kept as its text and typed once read, so memory is of the order of the
# table, never of a gzip bomb or of an object per cell.

gzs <- function(r) {
  f <- tempfile()
  on.exit(unlink(f), add = TRUE)
  con <- gzfile(f, "wb")
  writeBin(r, con)
  close(con)
  readBin(f, "raw", file.size(f))
}

test_that("a bomb of short lines stops at the manifest's rows", {
  b <- gzs(c(charToRaw("a\n"), charToRaw(strrep("0\n", 2^22))))
  tm <- system.time(
    m <- tryCatch(.odread(b, NULL, list(key = "db/t", rows = 2), "odtab"),
                  error = conditionMessage)
  )[["elapsed"]]
  expect_match(m, "^odtab: `db/t` (has more rows than the 2|could not be read)")
  expect_lt(tm, 5)
})

test_that("one long line within the memory cap is a row, whatever the rows", {
  # 8 MiB in one cell: an honest wide table is no longer refused for its
  # bytes a row (stress round 4, L01); the manifest's rows still decide
  b <- gzs(c(charToRaw("a\n"), as.raw(rep(48L, 2^23))))
  m <- tryCatch(.odread(b, NULL, list(key = "db/t", rows = 3), "odtab"),
                error = conditionMessage)
  expect_identical(m, paste("odtab: `db/t` has 1 rows where its manifest",
                            "lists 3: not used."))
  r <- .odread(b, NULL, list(key = "db/t"), "odtab")
  expect_identical(nrow(r), 1L)
  r <- .odread(b, NULL, list(key = "db/t", rows = 1), "odtab")
  expect_identical(nchar(r$a), 8388608L)
})

test_that("columns are typed as .odnum() typed them", {
  txt <- paste0(
    "i,d,t,z,n,s,g,b,e\n",
    "1,1.5,007,-0,NA,1e5,1234567890123456,2147483648,\n",
    "-2,2.25,8,0,,2.5E-3,1,1,\n",
    "3,,9,1,,-7e0,2,3,\n"
  )
  r <- .odread(gzs(charToRaw(txt)), NULL, list(key = "db/t", rows = 3), "odtab")
  expect_identical(r$i, c(1L, -2L, 3L))
  expect_identical(r$d, c(1.5, 2.25, NA))
  # a leading zero is text; so are 16 significant digits
  expect_identical(r$t, c("007", "8", "9"))
  expect_identical(r$g, c("1234567890123456", "1", "2"))
  expect_identical(r$z, c(0L, 0L, 1L))
  expect_identical(r$n, rep(NA_character_, 3))
  expect_identical(r$s, c(1e5, 2.5e-3, -7))
  # past an int: double
  expect_identical(r$b, c(2147483648, 1, 3))
  expect_identical(r$e, rep(NA_character_, 3))
  # a quoted field across lines, a comma inside, read across pieces
  big <- paste0("a,b\n", strrep("\"x\ny, z\",1\n", 2e5))
  r <- .odread(gzs(charToRaw(big)), NULL, list(key = "db/t", rows = 2e5),
               "odtab")
  expect_identical(nrow(r), 200000L)
  expect_identical(r$a[[2e5]], "x\ny, z")
  expect_identical(r$b[[1]], 1L)
})
