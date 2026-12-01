# The header probe of the downloader (odat.R) without a network: a local
# file's headers, and NULL when there is no answer.

test_that(".odhead reads a local file's headers and is NULL without one", {
  f <- tempfile()
  on.exit(unlink(f), add = TRUE)
  # the bytes themselves: writeLines() ends a line with CR LF on Windows
  writeBin(charToRaw("abc\n"), f)
  h <- .odhead(paste0("file://", f), c(`User-Agent` = "test"))
  # "abc" and the newline
  expect_identical(h$len, 4)
  expect_null(.odhead("nosuchscheme://x", c(`User-Agent` = "test")))
  # the user agent set for the probe is put back
  o <- getOption("HTTPUserAgent")
  .odhead("nosuchscheme://x", c(`User-Agent` = "z"))
  expect_identical(getOption("HTTPUserAgent"), o)
})
