# pngrd(): the PNG reader (src/png.cpp) on damaged files written byte by
# byte (helper-wp7png.R): DEFLATE errors, filters, palettes and chunks.

rd <- function(b) {
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f))
  writeBin(b, f)
  pngrd(f)
}
sig <- as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))
hdr1 <- c(wp7be(1), wp7be(1), as.raw(c(8, 0, 0, 0, 0)))
# a 1 by 1 grey PNG whose zlib stream holds the DEFLATE bytes `d`
zpng <- function(d) {
  z <- c(as.raw(c(0x78, 0x01)), d, wp7adler(raw(0)))
  c(sig, wp7chunk("IHDR", hdr1), wp7chunk("IDAT", z),
    wp7chunk("IEND", raw(0)))
}
dmg <- "compressed image data are damaged"

test_that("truncated, reserved and bad dynamic DEFLATE blocks are refused", {
  expect_error(rd(zpng(as.raw(0x03))), dmg)
  expect_error(rd(zpng(as.raw(c(0x07, 0, 0, 0)))), dmg)
  expect_error(rd(zpng(as.raw(c(0x05, 0xE0, 0xFF)))), dmg)
})

test_that("an unknown filter type is refused", {
  expect_error(rd(wp7png(as.raw(c(5, 0)), 1, 1, 8, 0, stored = TRUE)),
               "a scanline has an unknown filter type")
})

test_that("a palette index past the palette is refused", {
  b <- wp7png(as.raw(c(0, 1)), 1, 1, 8, 3, plte = as.raw(c(1, 2, 3)),
              stored = TRUE)
  expect_error(rd(b), "palette entry that does not exist")
})

test_that("a chunk before IHDR and an unknown critical chunk are refused", {
  b <- c(sig, wp7chunk("PLTE", as.raw(c(1, 2, 3))),
         wp7chunk("IHDR", hdr1), wp7chunk("IEND", raw(0)))
  expect_error(rd(b), "header or chunk order is not valid")
  g <- wp7png(as.raw(c(0, 7)), 1, 1, 8, 0, stored = TRUE)
  n <- length(g)
  ins <- function(t) c(g[1:(n - 12)], wp7chunk(t, raw(0)), g[(n - 11):n])
  expect_error(rd(ins("ABCD")), "header or chunk order is not valid")
  # an unknown ancillary chunk (lower-case first letter) is skipped
  expect_identical(rd(ins("abCD"))$img, matrix(7 / 255, 1, 1))
})
