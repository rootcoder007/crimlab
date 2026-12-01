# wavrd(), pnmrd() and shprep(): damaged WAV and PNM files written byte by
# byte, and the brightness limits of a nearly constant block.

wr <- function(b) {
  f <- tempfile()
  writeBin(b, f)
  f
}
le <- function(v, k) {
  as.raw(vapply(0:(k - 1), function(i) (v %/% 256^i) %% 256, 0))
}
wav <- function(fmt, data = raw(4)) {
  body <- c(charToRaw("WAVE"), charToRaw("fmt "), le(length(fmt), 4), fmt,
            charToRaw("data"), le(length(data), 4), data)
  c(charToRaw("RIFF"), le(length(body), 4), body)
}
fmt <- function(ch = 1, rate = 8000, bits = 16) {
  c(le(1, 2), le(ch, 2), le(rate, 4), le(rate * ch * bits / 8, 4),
    le(ch * bits / 8, 2), le(bits, 2))
}

test_that("wavrd() refuses short, missing and impossible fmt chunks", {
  expect_error(wavrd(wr(wav(fmt()[1:12]))), "a chunk runs past its end")
  nofmt <- c(charToRaw("RIFF"), le(12, 4), charToRaw("WAVE"),
             charToRaw("data"), le(4, 4), raw(4))
  expect_error(wavrd(wr(nofmt)), "the file has no fmt chunk")
  expect_error(wavrd(wr(wav(fmt(bits = 12)))),
               "bits per sample must be 8, 16, 24 or 32")
  expect_error(wavrd(wr(wav(fmt(ch = 0)))), "no channels or no sampling")
  expect_error(wavrd(wr(wav(fmt(rate = 0)))), "no channels or no sampling")
})

test_that("pnmrd() refuses bad headers and bad ASCII samples", {
  expect_error(pnmrd(wr(charToRaw("P5\nx 2\n255\n"))),
               "the header \\(width, height, maxval\\) is not valid")
  expect_error(pnmrd(wr(c(charToRaw("P5\n1 1\n255X"), as.raw(9)))),
               "the header \\(width, height, maxval\\) is not valid")
  expect_error(pnmrd(wr(charToRaw("P2\n1 2\n255\n3 x\n"))),
               "fewer values than width times height")
})

test_that("shprep() widens a flat block to dmin inside [0, 1]", {
  r <- shprep(matrix(0.98, 4, 4), inv = FALSE, mthd = "local", blk = 4)
  expect_identical(r$hi, matrix(1, 4, 4))
  expect_identical(r$lo, matrix(0.9, 4, 4))
  expect_equal(r$img, matrix(0.8, 4, 4), tolerance = testthat_tolerance())
  d <- shprep(matrix(0.02, 4, 4), inv = FALSE, mthd = "local", blk = 4)
  expect_identical(d$lo, matrix(0, 4, 4))
  expect_identical(d$hi, matrix(0.1, 4, 4))
  expect_equal(d$img, matrix(0.2, 4, 4), tolerance = testthat_tolerance())
})
