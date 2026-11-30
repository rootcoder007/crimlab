# Presets: shipped values, a user's file, the checks on loading.

test_that("shipped presets give the call with the values written out", {
  expect_identical(srfac(pre = "ww8")$tab, srfac(8, 1222.5)$tab)
  expect_identical(srfac(pre = "pam93")$tab,
                   srfac(8, 413.9, aww = 40)$tab)
  # an argument in the call overrides the preset
  expect_identical(srfac(pre = "ww8", off = 1000)$tab$off, 1000)
  expect_identical(ptstaf(3673, 1, pre = "delaware")$tab,
                   ptstaf(3673, 1, share = 0.25, srf = 1.8)$tab)
  expect_identical(ptstaf(10, 1, pre = "iacp")$tab, ptstaf(10, 1)$tab)
  expect_identical(erlstf(80, 15, pre = "nena15")$tab,
                   erlstf(80, 15, tgt = 0.9, t = 15 / 3600)$tab)
  d <- opspre("erlstf")
  expect_setequal(unique(d$preset), c("nena15", "nena20"))
  expect_true(all(d$from == "shipped"))
  r <- opspre("rotcov")
  expect_setequal(unique(r$preset), c("amd5x8", "jax10", "pd7x8", "pd4x12"))
  expect_identical(rotcov(pre = "jax10", start = 7)$cov,
                   rotcov(runs = c(5, 4, 5, 4, 6, 4), len = 10, start = 7)$cov)
  expect_identical(rotcov(pre = "pd7x8")$wkh, 42)
  expect_identical(rotcov(pre = "amd5x8")$wkh, 40)
})

test_that("a user's rotation: written, loaded, same cover as the call", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("preset\tgeneric\targ\tvalue\tnote\tsource",
               "# our roster",
               "our223\trotcov\truns\t2,2,3,2,2,3\t14 days\tours",
               "our223\trotcov\tlen\t12\t\tours",
               "ww8\tsrfac\toff\t1000\tour leave\tours"), f)
  a <- rotcov(pre = "our223", pfile = f, start = c(7, 7, 19, 19),
              off = c(0, 7, 0, 7))
  expect_output(print(a))
  b <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
              off = c(0, 7, 0, 7))
  expect_identical(a$cov, b$cov)
  expect_message(r <- srfac(pre = "ww8", pfile = f), "replaces the shipped")
  # the user's ww8 replaces all of the shipped rows: len is the default
  expect_identical(r$tab$off, 1000)
  expect_identical(r$tab$len, 8)
  # through the option, as the environment variable works elsewhere
  op <- options(crimlab.opsfile = f)
  on.exit(options(op))
  expect_identical(rotcov(pre = "our223")$wkh, 42)
})

test_that("checks on loading, in words naming the line", {
  f <- tempfile(fileext = ".tsv")
  h <- "preset\tgeneric\targ\tvalue\tnote\tsource"
  w <- function(...) writeLines(c(h, ...), f)
  w("a\trotcov\truns\t2,2,3\t\t")
  expect_error(opspre(pfile = f), "line 2: `runs` must be an even number")
  w("a\trotcov\truns\t2,0\t\t")
  expect_error(opspre(pfile = f), "`runs` must be an even number")
  w("a\tnope\tlen\t1\t\t")
  expect_error(opspre(pfile = f), "line 2: `generic` must be one of")
  w("a\tsrfac\tfoo\t1\t\t")
  expect_error(opspre(pfile = f), "srfac takes no argument `foo`")
  w("a\tsrfac\toff\tx\t\t")
  expect_error(opspre(pfile = f), "the value of `off` must be numbers")
  w("a\tsrfac\toff\t1\t\t", "a\tsrfac\toff\t2\t\t")
  expect_error(opspre(pfile = f), "preset a sets `off` twice")
  writeLines("x\ty", f)
  expect_error(opspre(pfile = f), "the first line must be the header")
  expect_error(opspre(pfile = file.path(tempdir(), "none.tsv")),
               "does not exist")
  expect_error(srfac(pre = "zz"), "no preset zz for srfac")
  expect_error(opspre("x"), "`generic` must be one of")
})

test_that("the four ways to give a preset agree", {
  v <- list(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
            off = c(0, 7, 0, 7))
  a <- do.call(rotcov, v)$cov
  b <- rotcov(pre = v)$cov
  c1 <- rotcov(pre = "x", presets = list(x = v))$cov
  on.exit(if ("ses" %in% opspre()$preset) opsdel("ses"))
  do.call(opsreg, c(list("ses", "rotcov"), v, note = "n", source = "s"))
  d <- rotcov(pre = "ses")$cov
  f <- opswr(tempfile(fileext = ".tsv"))
  opsdel("ses")
  e <- rotcov(pre = "ses", pfile = f)$cov
  expect_identical(b, a)
  expect_identical(c1, a)
  expect_identical(d, a)
  expect_identical(e, a)
  expect_error(rotcov(pre = "ses"), "no preset ses for rotcov")
})

test_that("session presets: listed, replacing shipped ones, checked", {
  expect_message(opsreg("ww8", "srfac", off = 900), "replaces the shipped")
  on.exit(opsdel("ww8"))
  expect_identical(srfac(pre = "ww8")$tab$off, 900)
  expect_identical(opspre("srfac")$from[opspre("srfac")$preset == "ww8"],
                   "session")
  expect_error(opsreg("a b", "srfac", off = 1), "one word")
  expect_error(opsreg("a", "nope", off = 1), "`generic` must be one of")
  expect_error(opsreg("a", "srfac"), "a named list of values")
  expect_error(opsreg("a", "srfac", foo = 1), "takes no argument `foo`")
  expect_error(opsreg("a", "rotcov", runs = c(1, 2, 3)), "even number")
  expect_error(opsdel("nothere"), "no preset nothere is registered")
  expect_error(srfac(pre = 3), "the name of a preset or a named list")
  expect_error(srfac(pre = "x", presets = list(1)),
               "a named list of named lists")
})

test_that("a required value missing from both call and preset is refused", {
  expect_error(srfac(8), "`off` must be given")
  expect_error(ptstaf(1), "`tpc` must be given")
  expect_identical(srfac(pre = list(off = 100))$tab$off, 100)
})
