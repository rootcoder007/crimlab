# The change-table writers (R/yoyw.R, R/yoyh.R). The files in ref/yoyw
# were written once by rmoriebricklayer 1.1.1 (yoycsv(digits = 2),
# yoytsv(digits = 2, meta = FALSE), yoymd(), yoyhtml() with its version
# line replaced by GENERATOR, and the cells of its PDF table) on the
# simulated table below; the same table, laid out as yoypx() lays it out,
# must give the same bytes.

d <- data.frame(prd = rep(2019:2022, 2),
                group = rep(c("Assault", "Robbery"), each = 4),
                value = c(812, 845, 790, 901, 120, 131, 98, 98),
                stringsAsFactors = FALSE)
y <- yoypx(d$value, d$prd, d$group)
rf <- function(f) test_path("ref", "yoyw", f)
bytes <- function(f) rawToChar(readBin(f, "raw", file.size(f)))
meta <- paste("value: value; period: prd; by: group; lag: 1; units: count;",
              "interval: 95% exact rate ratio")

# the table as rmoriebricklayer names its columns
bl <- function(y) {
  x <- as.data.frame(unclass(y))[c("group", "prd", "value", "prev", "change",
                                   "pctchg", "flag", "pctlo", "pctup")]
  names(x)[4L] <- "previous"
  x$flag[!is.na(x$flag)] <- "no comparison period"
  x$verdict <- c("down", "unchanged", "up")[sign(x$change) + 2L]
  x
}

test_that("the delimited writers give rmoriebricklayer's bytes", {
  expect_identical(yoycsv(bl(y), digits = 2, meta = meta), bytes(rf("bl.csv")))
  expect_identical(yoytsv(bl(y), digits = 2), bytes(rf("bl.tsv")))
})

test_that("yoymd() gives rmoriebricklayer's bytes", {
  z <- y
  z$flag[!is.na(z$flag)] <- "no comparison period"
  # bl.md is the file rmoriebricklayer wrote with writeLines(), which adds
  # one newline after the text its yoymd() returns; the text is the table
  ref <- sub("\n$", "", bytes(rf("bl.md")))
  expect_identical(yoymd(z, meta = meta), ref)
  f <- tempfile(fileext = ".md")
  on.exit(unlink(f))
  yoymd(z, f, meta = meta)
  expect_identical(bytes(f), ref)
})

test_that("yoyhtml() gives rmoriebricklayer's bytes", {
  f <- tempfile(fileext = ".html")
  on.exit(unlink(f))
  sub <- "lag 1 period \u00b7 units: count \u00b7 95% exact rate-ratio interval"
  yoyhtml(y, f, title = "Reported offences (simulated)", sub = sub)
  h <- sub("crimlab [0-9.]+", "GENERATOR", bytes(f))
  expect_identical(h, bytes(rf("bl.html")))
})

test_that("yoypdf() writes rmoriebricklayer's cells in a PDF of its own", {
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f))
  expect_identical(yoypdf(y, f, notes = "simulated"), f)
  p <- bytes(f)
  expect_match(p, "^%PDF-1.4\n")
  expect_match(p, "%%EOF\n$")
  for (s in unique(readLines(rf("bl.pdftext")))) {
    expect_true(grepl(paste0("(", s, ") Tj"), p, fixed = TRUE), info = s)
  }
  big <- yoypx(rep(c(10, 12), 60), seq_len(120))
  yoypdf(big, f, height = 4, better = "higher", pal = "safe")
  expect_match(bytes(f), "(page 3 of", fixed = TRUE)
  expect_error(yoypdf(y, f, width = 1), "from 2 to 200")
})

test_that("the summary equals rmoriebricklayer's", {
  s <- yoysmry(y)
  expect_identical(s$group, c("Assault", "Robbery"))
  expect_identical(s$from, c(2019, 2019))
  expect_equal(c(s$totalpct, s$cagrpct),
               c(10.960591133004915, -18.333333333333336, 3.5276256728592248,
                 -6.5279839465936291), tolerance = 1e-14)
  expect_identical(c(s$up, s$down, s$flat), c(2L, 1L, 1L, 1L, 0L, 1L))
  expect_output(print(s), "2 series")
  z <- yoypx(c(0, 5, 10), 1:3, units = "continuous")
  expect_true(is.na(yoysmry(z)$totalpct))
  expect_error(yoysmry(d), "must be a change table")
  expect_error(yoysmry(y, lag = 0), "one positive number")
})

test_that("the compound rate runs over the span of the periods", {
  # a doubling over four years: 100 (2^(1/4) - 1), the standard compound
  # annual rate
  s <- yoysmry(yoypx(c(100, 200), c(2019, 2023)))
  expect_equal(s$cagrpct, 18.9207115002721, tolerance = 1e-14)
  expect_identical(s$periods, 2L)
  # a value between, at uneven gaps, does not change the span
  s <- yoysmry(yoypx(c(100, 150, 200), c(2019, 2020, 2023)))
  expect_equal(s$cagrpct, 18.9207115002721, tolerance = 1e-14)
  # missing values at the ends: the span is that of the values present
  z <- yoypx(c(100, 150, 200), c(2019, 2020, 2023))
  z <- rbind(z[1L, ], z)
  z$prd[1L] <- 2018
  z$value[1L] <- NA
  expect_equal(yoysmry(z)$cagrpct, 18.9207115002721, tolerance = 1e-14)
  # lag 2: steps of two years, two of them from 2019 to 2023
  s <- yoysmry(yoypx(c(100, 121, 146.41), c(2019, 2021, 2023), lag = 2,
                     units = "continuous"), lag = 2)
  expect_equal(s$cagrpct, 100 * (sqrt(1.4641) - 1), tolerance = 1e-13)
  s <- yoysmry(yoypx(c(100, 200), c(2019, 2023), lag = 2), lag = 2)
  expect_equal(s$cagrpct, 41.4213562373095, tolerance = 1e-14)
  # consecutive periods: the rate is the one of the count, to the last bit
  # (the values of cli/test.tsv, written before the span was used)
  t3 <- yoypx(c(812, 845, 790, 120, 131, 98), rep(2021:2023, 2),
              rep(c("Assault", "Robbery"), each = 3))
  # (as hexadecimal constants: R reads a decimal of 17 digits through long
  # double, which is double on arm64 macOS, and there these two came out a
  # unit in the last place away; a hexadecimal constant is read exactly)
  expect_identical(yoysmry(t3)$cagrpct,
                   c(-0x1.5d2ded45591b4p+0, -0x1.342c24b06b40cp+3))
  expect_identical(yoysmry(t3, lag = 2)$cagrpct,
                   c(-2.7093596059113323, -18.333333333333336))
  # one period: no step, no rate
  s <- yoysmry(yoypx(5, 2020))
  expect_true(is.na(s$cagrpct))
  expect_identical(s$totalpct, 0)
  # periods that are not numbers have no span: the values are counted
  h <- data.frame(prd = c("2019", "2023"), value = c(100, 200),
                  prev = c(NA, 100), change = c(NA, 100), pctchg = c(NA, 100),
                  stringsAsFactors = FALSE)
  expect_equal(yoysmry(h)$cagrpct, 100, tolerance = 1e-14)
  h$prd <- as.Date(c("2019-01-01", "2023-01-01"))
  expect_equal(yoysmry(h)$cagrpct, 100, tolerance = 1e-14)
  # a missing period at an end leaves no span
  h$prd <- c(2019, NA)
  expect_true(is.na(yoysmry(h)$cagrpct))
})

test_that("labels change the periods shown, never the periods", {
  expect_identical(fylbl(c(2023, 2001, NA)), c("2022/23", "2000/01", NA))
  expect_identical(fylbl("2023", "-", FALSE), "2022-2023")
  expect_identical(fylbl(c(1e300, Inf, NaN, 2023)),
                   c(NA, NA, NA, "2022/23"))
  expect_identical(fylbl("3000000000"), NA_character_)
  expect_error(fylbl(2023.5), "whole years")
  expect_error(fylbl(-1), "positive years")
  expect_error(fylbl(TRUE), "numeric or character")
  z <- yoylbl(y, fylbl)
  expect_identical(z$prd, y$prd)
  expect_identical(z$perlbl[1:2], c("2018/19", "2019/20"))
  expect_match(yoymd(z), "2018/19", fixed = TRUE)
  expect_identical(yoylbl(y, c("2019" = "first"))$perlbl[1:2],
                   c("first", "2020"))
  expect_identical(yoylbl(y, letters[1:4])$perlbl[5], "a")
  expect_error(yoylbl(y, letters[1:3]), "3 entries for 4")
  expect_error(yoylbl(y, function(p) stop("no")), "failed on the periods")
  expect_error(yoylbl(y, list(1)), "function of the periods")
  expect_error(yoylbl(y, function(p) "a"), "one label per row")
})

test_that("a table written and read back is the table", {
  a <- data.frame(code = c("046", "", "112"), n = c(1 / 3, 2, 1e-20),
                  ok = c(TRUE, FALSE, NA), stringsAsFactors = FALSE)
  for (w in list(yoycsv, yoytsv)) {
    f <- w(a, tempfile(), na = "NA")
    b <- utils::read.table(f, header = TRUE, sep = if (identical(w, yoycsv))
      "," else "\t", colClasses = c("character", "numeric", "logical"),
      na.strings = "NA", quote = "\"")
    unlink(f)
    expect_identical(b, a)
  }
  j <- yoyjs(a, pretty = FALSE)
  expect_match(j, "\"code\":\"046\"", fixed = TRUE)
  expect_match(j, "\"n\":0.3333333333333333", fixed = TRUE)
  expect_match(j, "\"ok\":null", fixed = TRUE)
  expect_match(yoyjs(y, meta = "simulated"), "\"meta\": \"simulated\"")
  expect_match(yoycsv(data.frame(a = "x,\"y\"", stringsAsFactors = FALSE)),
               "\"x,\"\"y\"\"\"", fixed = TRUE)
  expect_match(yoytsv(data.frame(a = "x\ty", stringsAsFactors = FALSE)),
               "x y", fixed = TRUE)
  # text a spreadsheet would run as a formula starts with '; numbers do not
  f <- data.frame(a = c("=HYPERLINK(\"u\")", "+1", "-x", "@s", "ok"),
                  n = c(-1, 2, 3, 4, 5), stringsAsFactors = FALSE)
  for (w in list(yoycsv, yoytsv)) {
    s <- w(f)
    expect_false(grepl("(^|[,\t\n\"])[-=+@]", sub("^[^\n]*\n", "",
      gsub("(^|[,\t\n])-[0-9]", "\\1N", s))))
    expect_match(s, "'+1", fixed = TRUE)
    expect_match(s, "'@s", fixed = TRUE)
  }
  expect_match(yoyjs(data.frame(a = "q\"\n\001", b = Inf,
                                stringsAsFactors = FALSE)),
               "\"q\\\"\\n\\u0001\"", fixed = TRUE)
  expect_error(yoycsv(1), "must be a data frame")
  expect_error(yoycsv(a, digits = 20), "from 0 to 15")
  expect_error(yoycsv(a, meta = NA), "NULL or text")
})

test_that("yoywr() picks the writer from the file name", {
  for (e in c("html", "csv", "tsv", "json", "md", "pdf")) {
    f <- tempfile(fileext = paste0(".", e))
    expect_identical(yoywr(y, f), f)
    expect_gt(file.size(f), 100)
    unlink(f)
  }
  f <- tempfile(fileext = ".txt")
  expect_error(yoywr(y, f), "cannot tell the format")
  expect_identical(yoywr(y, f, format = "markdown"), f)
  unlink(f)
  expect_error(yoywr(y, f, format = "doc"), "unknown format")
  expect_error(yoyhtml(y, NA), "one file path")
  expect_error(yoyhtml(y, f, pal = "x"), "`pal` must be one of")
  expect_error(yoyhtml(y, f, notes = 1), "`notes` must be text")
  expect_match(yoymd(yoypx(c(5, 6), 1:2, units = "percent")), "points")
  expect_match(yoymd(y, align = FALSE), "| --- |", fixed = TRUE)
})

test_that("the colour follows the better direction; control bytes show", {
  f <- tempfile(fileext = ".html")
  on.exit(unlink(f))
  z <- y
  z$group[1] <- "A<b>\033"
  yoyhtml(z, f, better = "lower", notes = "n", bars = FALSE, intv = FALSE)
  h <- bytes(f)
  expect_match(h, "<tr class=\"bad\">", fixed = TRUE)
  expect_match(h, "<tr class=\"good\">", fixed = TRUE)
  expect_match(h, "A&lt;b&gt;\\033", fixed = TRUE)
  yoyhtml(z, f, better = "higher")
  expect_match(bytes(f), "<tr class=\"good\">", fixed = TRUE)
  # as rmoriebricklayer writes it: the control byte as the text \033, whose
  # backslash Markdown leaves alone (a backslash escapes only punctuation)
  expect_match(yoymd(z), "| A&lt;b&gt;\\033 |", fixed = TRUE)
  z$group[1] <- "046 & A\\*b"
  m <- yoymd(z)
  expect_match(m, "| 046 &amp; A\\\\\\*b |", fixed = TRUE)
  expect_match(m, "| 2019 |   812 |", fixed = TRUE)
  yoyhtml(z, f)
  expect_match(bytes(f), ">046 &amp; A\\*b<", fixed = TRUE)
})

test_that("the writers refuse bad options and write the edge tables", {
  ef <- function(call, msg) expect_error(call, msg, fixed = TRUE)
  ef(fylbl(2024, sep = 1), "fylbl: `sep` must be one string.")
  ef(fylbl(2024, short = NA), "fylbl: `short` must be TRUE or FALSE.")
  ef(yoyjs(data.frame(a = 1), file = ""),
     "yoyjs: `file` must be NULL or one file path.")
  # no rows: an empty array; factors are written as their labels
  expect_identical(yoyjs(data.frame(a = 1)[0, , drop = FALSE], pretty = FALSE),
                   "{\"rows\":[]}\n")
  expect_identical(yoycsv(data.frame(f = factor(c("b", "a")), n = 1:2)),
                   "f,n\nb,1\na,2\n")
  expect_identical(yoyjs(data.frame(f = factor("b")), pretty = FALSE),
                   "{\"rows\":[{\"f\":\"b\"}]}\n")
})

test_that("a group without values, and values of many decimals", {
  d <- data.frame(prd = c(1, 2, 1, 2), group = c("a", "a", "b", "b"),
                  value = c(NA, NA, 3, 4), prev = c(NA, NA, NA, 3),
                  change = c(NA, NA, NA, 1), pctchg = c(NA, NA, NA, 100 / 3),
                  stringsAsFactors = FALSE)
  # group a has no value: no first or last, no periods
  s <- as.data.frame(unclass(yoysmry(d)))
  expect_true(all(is.nan(unlist(s[1L, c("first", "last", "totalpct",
                                         "cagrpct")]))))
  expect_identical(unlist(s[1L, c("periods", "up", "down", "flat")]),
                   c(periods = 0L, up = 0L, down = 0L, flat = 0L))
  # no value at all: no decimals, a dash in every cell
  d2 <- d
  d2[c("value", "prev", "change", "pctchg")] <- NA_real_
  m <- strsplit(yoymd(d2), "\n", fixed = TRUE)[[1L]]
  dash <- "\u2014"
  expect_identical(
    m[3L],
    sprintf("| a     | 1   |     %s |        %s |      %s |        %s |      |",
            dash, dash, dash, dash)
  )
  # a value of ten decimals is shown to six, and so is every value
  d$value <- c(0.1234567891, 0.2, 0.3, 0.4)
  m <- strsplit(yoymd(d), "\n", fixed = TRUE)[[1L]]
  expect_match(m[3L], "| 0.123457 |", fixed = TRUE)
  expect_match(m[4L], "| 0.200000 |", fixed = TRUE)
})

test_that("HTML keeps a tab and shows other control characters", {
  d <- data.frame(prd = c(1, 2), value = c(3, 4), prev = c(NA, 3),
                  change = c(NA, 1), pctchg = c(NA, 100 / 3),
                  group = "x\ty\u0001\u200e", stringsAsFactors = FALSE)
  f <- tempfile(fileext = ".html")
  on.exit(unlink(f), add = TRUE)
  yoyhtml(d, f)
  h <- rawToChar(readBin(f, "raw", file.size(f)))
  # the tab as it is; \001 in octal; the left-to-right mark as a code
  expect_true(grepl("x\ty\\001&lt;U+200E&gt;", h, fixed = TRUE))
})

test_that("every digit is the shortest text that reads back", {
  # the shortest round-trip texts (as Python's repr() gives them): a
  # subnormal, a power of two and numbers past 2^52, and 1e23, whose
  # digits 9.99... carry to 1
  v <- c(5e-324, 2^60, 1e17, 1e23, 1.5e20, 2^52)
  txt <- c("5e-324", "1.152921504606847e+18", "1e+17", "1e+23", "1.5e+20",
           "4503599627370496")
  expect_identical(
    yoyjs(data.frame(v = v), pretty = FALSE),
    paste0("{\"rows\":[", paste0("{\"v\":", txt, "}", collapse = ","),
           "]}\n")
  )
  expect_identical(as.numeric(txt), v)
})

test_that("the file writers refuse a missing path; an empty PDF has a page", {
  expect_error(yoypdf(y, NA), "yoypdf: `file` must be one file path.",
               fixed = TRUE)
  expect_error(yoywr(y, NA), "yoywr: `file` must be one file path.",
               fixed = TRUE)
  f <- tempfile(fileext = ".pdf")
  on.exit(unlink(f), add = TRUE)
  yoypdf(y[0, ], f)
  b <- readBin(f, "raw", file.size(f))
  expect_identical(rawToChar(b[1:5]), "%PDF-")
  expect_true(grepl("/Count 1", rawToChar(b[b != as.raw(0)]), fixed = TRUE))
})

test_that("a path longer than a path can be and invalid text are refused", {
  y <- yoypx(c(10, 12), 1:2)
  expect_error(expect_warning(yoycsv(y, file = strrep("x", 5000)), NA),
               "^yoycsv: `file` is longer than a file path can be")
  bad <- rawToChar(as.raw(c(0xff, 0xfe, 0x41)))
  expect_error(yoycsv(y, meta = bad), "^yoycsv: `meta` holds text")
  expect_error(fylbl(bad), "^fylbl: `endyear` holds text")
})

test_that("a table of no rows has no summary, and no summary in JSON", {
  y <- yoypx(c(10, 12), 1:2)[0, ]
  expect_error(yoysmry(y), "^yoysmry: `x` has no rows")
  expect_type(yoyjs(y), "character")
})

test_that("yoyjs() summarises with the lag it is given", {
  t2 <- yoypx(c(100, 121, 146.41), c(2019, 2021, 2023), lag = 2,
              units = "continuous")
  j1 <- yoyjs(t2, pretty = FALSE)
  j2 <- yoyjs(t2, pretty = FALSE, lag = 2)
  # the default is unchanged; with lag 2 the summary is yoysmry(t2, 2):
  # 10 percent a year over 2019-2023, 21 percent a step of two years
  expect_identical(j1, yoyjs(t2, pretty = FALSE, lag = 1))
  expect_true(grepl('"cagrpct":10', j1, fixed = TRUE))
  # 21 to the last digit of a double (1.4641^(1/2) - 1 times 100)
  g <- regmatches(j2, regexpr('"cagrpct":[0-9.e+-]+', j2))
  expect_equal(as.numeric(sub('"cagrpct":', "", g, fixed = TRUE)), 21,
               tolerance = 1e-13)
  expect_error(yoyjs(t2, lag = 0),
               "yoyjs: `lag` must be one positive number.", fixed = TRUE)
})
