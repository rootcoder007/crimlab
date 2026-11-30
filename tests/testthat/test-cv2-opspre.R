# The operations presets (opspre.R): the user's file from the environment,
# malformed rows, a header-only file, bad values and notes, and opswr()
# with nothing registered.

hdr <- "preset\tgeneric\targ\tvalue\tnote\tsource"

test_that("the user's file is taken from CRIMLAB_OPSFILE", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c(hdr, "envp\trotcov\tlen\t12\tfrom the environment\tme"), f)
  old <- Sys.getenv("CRIMLAB_OPSFILE", NA)
  Sys.setenv(CRIMLAB_OPSFILE = f)
  on.exit({
    if (is.na(old)) Sys.unsetenv("CRIMLAB_OPSFILE") else
      Sys.setenv(CRIMLAB_OPSFILE = old)
    unlink(f)
  }, add = TRUE)
  p <- opspre("rotcov")
  expect_true("envp" %in% p$preset)
  expect_identical(p$value[p$preset == "envp"], "12")
})

test_that("a user file with a long row or only a header", {
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(hdr, "x\trotcov\tlen\t12\tn\ts\textra"), f)
  expect_error(opspre(pfile = f),
               "line 2: a row must have a preset name and at most 6 fields")
  writeLines(hdr, f)
  # a header alone adds nothing to the shipped presets
  expect_identical(opspre(pfile = f), opspre())
  e <- .opsbind(list(), "", "opspre")
  expect_identical(nrow(e), 0L)
  expect_named(e, c("preset", "generic", "arg", "value", "note", "source",
                    "from"))
})

test_that("opsreg refuses missing values and multi-line notes", {
  expect_error(opsreg("bad1", "rotcov", len = NA_real_),
               "preset bad1: `len` must be numbers or a word")
  expect_error(opsreg("bad2", "rotcov", len = 12, note = "a\tb"),
               "`note` must be one line of text")
  expect_error(opsreg("bad3", "rotcov", len = 12, source = c("a", "b")),
               "`source` must be one line of text")
})

test_that("opswr refuses when nothing is registered", {
  old <- .opsenv$rows
  on.exit(assign("rows", old, envir = .opsenv), add = TRUE)
  assign("rows", NULL, envir = .opsenv)
  expect_error(opswr(tempfile()), "no preset is registered")
})
