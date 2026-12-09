# What is read from a server is bounded before it is held: the inflated
# size of a gzip file by what deflate can make of its length, the rows of
# a table by its manifest, a single-stream download by the bytes expected
# (src/gunz.h, src/csvrd.h, R/odat.R .odstream()).

gzb <- function(r) {
  f <- tempfile()
  on.exit(unlink(f), add = TRUE)
  con <- gzfile(f, "wb")
  writeBin(r, con)
  close(con)
  readBin(f, "raw", file.size(f))
}

test_that("several gzip members are read one after another", {
  b <- c(gzb(charToRaw("a,b\n1,2\n")), gzb(charToRaw("3,4\n")))
  expect_identical(rawToChar(.odbytes(b, "db/t", "odtab")), "a,b\n1,2\n3,4\n")
  # a damaged second member is refused
  b[length(b) - 5L] <- xor(b[length(b) - 5L], as.raw(1))
  expect_error(.odbytes(b, "db/t", "odtab"), "truncated or damaged")
  # the length at a member's end is checked, but never decides the cap
  b <- gzb(charToRaw("a,b\n1,2\n"))
  b[length(b) - 3L] <- as.raw(0)
  expect_error(.odbytes(b, "db/t", "odtab"), "CRC-32 or length")
})

test_that("the CSV reader stops at the row after those the manifest lists", {
  txt <- charToRaw(strrep("0\n", 1e5))
  r <- .Call(C_clab_r_csv, c(charToRaw("a\n"), txt), 5, FALSE)
  expect_identical(r[[1L]][1:2], c(7, 7))
  # exactly as many rows as allowed: read whole (and typed: whole numbers)
  r <- .Call(C_clab_r_csv, charToRaw("a\n1\n2\n"), 2, FALSE)
  expect_identical(r[[1L]][1L], 0)
  expect_identical(r[[3L]][[1L]], 1:2)
  # no limit
  r <- .Call(C_clab_r_csv, charToRaw("a\n1\n2\n"), -1, FALSE)
  expect_length(r[[3L]][[1L]], 2L)
})

test_that("a table of more rows than its manifest lists is refused early", {
  b <- gzb(c(charToRaw("a\n"), charToRaw(strrep("0\n", 2^20))))
  d <- list(key = "db/t", rows = 5)
  m <- tryCatch(.odread(b, NULL, d, "odtab"), error = conditionMessage)
  expect_identical(m, paste("odtab: `db/t` has more rows than the 5 its",
                            "manifest lists: not used."))
})

test_that("a single stream stops at the bytes expected", {
  f <- tempfile()
  on.exit(unlink(c(f, paste0(f, ".out"))), add = TRUE)
  writeBin(as.raw(seq_len(3000) %% 256), f)
  u <- paste0("file://", normalizePath(f))
  o <- list(tries = 1, wait = 0)
  hdr <- c("User-Agent" = "t")
  expect_error(
    .odone(u, paste0(f, ".out"), hdr, "`db/t`", "odtab", o, function(s) NULL,
           lim = 1000),
    "^odtab: the server sends more than the 1000 bytes of `db/t`: not used\\.$"
  )
  expect_false(file.exists(paste0(f, ".out")))
  .odone(u, paste0(f, ".out"), hdr, "`db/t`", "odtab", o, function(s) NULL,
         lim = 3000)
  expect_identical(file.size(paste0(f, ".out")), 3000)
})
