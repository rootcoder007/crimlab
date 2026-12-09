# Junk arguments are refused in the words and under the name of the
# function the user called, never with R's own error or the name of a
# helper or kernel it uses (the junk-argument fuzz of stress round 2).

refused_as <- function(expr, fn) {
  m <- tryCatch({
    utils::capture.output(force(expr))
    "(no error)"
  }, error = conditionMessage)
  expect_true(startsWith(m, paste0(fn, ": ")), info = paste(fn, "|", m))
}

test_that("raw bytes as labels are refused by the function called", {
  r <- as.raw(1:5)
  refused_as(mxlgt(r, r), "mxlgt")
  refused_as(nstlgt(r, r), "nstlgt")
  refused_as(asrule(r, r), "asrule")
  refused_as(mlvlgt(c(0, 1, 0, 1, 1), cbind(1:5), r), "mlvlgt")
})

test_that("no table at all where a matrix is due: the function's words", {
  for (v in list(NULL, sum, new.env())) {
    refused_as(adlas(v, 1:3), "adlas")
    refused_as(marsfit(v, 1:3), "marsfit")
    refused_as(svrfit(v, 1:3), "svrfit")
    refused_as(smxtun(v), "smxtun")
    refused_as(shpfit(v), "shpfit")
    refused_as(losord(v), "losord")
  }
})

test_that("messages that overflowed their own formats or arithmetic", {
  I <- .Machine$integer.max
  refused_as(hwfc(I, I), "hwfc")
  refused_as(sndcmp(I, I), "sndcmp")
  refused_as(pmeta(c(5e-324, 1e-310), c(5e-324, 1e-310)), "pmeta")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  refused_as(plothrz(c(1e308, -1e308, 1e300), c(1e308, -1e308, 1e300)),
             "plothrz")
})

test_that("a helper's or kernel's refusal carries the caller's name", {
  refused_as(mfccx(NULL), "mfccx")
  refused_as(fmreg("\xff\xfe"), "fmreg")
  df <- data.frame(a = 1:3, b = c("x", "y", "z"))
  refused_as(rfimp(df, df), "rfimp")
  refused_as(locqt(df, df), "locqt")
  refused_as(crimesch(NULL), "crimesch")
  refused_as(clssmp("\xff\xfe", 1), "clssmp")
})

test_that("the rest of the fuzz after the fixes: each refusal named", {
  f <- sum
  e <- new.env()
  refused_as(ptwkt(NULL), "ptwkt")
  refused_as(svgmap(NULL), "svgmap")
  refused_as(fdrep(f), "fdrep")
  refused_as(fdrep(e), "fdrep")
  refused_as(opsdel(f), "opsdel")
  refused_as(pldalr(f, f), "pldalr")
  refused_as(qrfor(matrix(1:20, 10), f), "qrfor")
  refused_as(rcours(NULL), "rcours")
  refused_as(dmvar(f, f, f), "dmvar")
  refused_as(ediv(NULL), "ediv")
  refused_as(cxyoy("\xff\xfe"), "cxyoy")
  df <- data.frame(a = 1:3, b = c("x", "y", "z"))
  refused_as(crimesch(df), "crimesch")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  I <- .Machine$integer.max
  refused_as(plotlrnz(I, I), "plotlrnz")
  refused_as(plotcal(I, I), "plotcal")
  refused_as(plotrdg(c(5e-324, 1e-310)), "plotrdg")
})

test_that("choice arguments are refused in words, not by match.arg()", {
  refused_as(gpdmle(rexp(50), type = 1), "gpdmle")
  refused_as(gpdmle(rexp(50), type = c("a", "b")), "gpdmle")
  refused_as(zicnt(c(0, 1, 2, 0, 3), dist = 2), "zicnt")
  refused_as(zicnt(c(0, 1, 2, 0, 3), type = NA), "zicnt")
  refused_as(slwin(1:10, 1, 10, meth = list()), "slwin")
  refused_as(slwin(1:10, 1, 10, stat = 3), "slwin")
  # the choices are still matched partially, and NULL is the first
  expect_identical(gpdmle(rexp(50), u = 0.5, type = "gp")$type, "gpd")
})

test_that("a settings file that is not a path is refused in words", {
  for (v in list(function(x) x, new.env(), 1, c("a", "b"), NA_character_)) {
    refused_as(opspre(pfile = v), "opspre")
  }
})

test_that("ediv refuses a series whose distances cannot all be kept", {
  m <- tryCatch(ediv(1:20001 / 7), error = conditionMessage)
  expect_identical(m, paste("ediv: `x` has 20001 rows: the method keeps the",
                            "distances of every pair, at most 20000 rows."))
})
