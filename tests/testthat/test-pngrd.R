wp7pngf <- function(bytes) {
  f <- tempfile(fileext = ".png")
  writeBin(bytes, f)
  f
}

test_that("pngrd round-trips grey images through all five filters", {
  set.seed(9)
  m <- matrix(sample(0:255, 35, TRUE), 5, 7)
  for (st in c(FALSE, TRUE)) {
    f <- wp7pngf(wp7png(wp7rows8(m), 7, 5, 8, 0, stored = st))
    expect_equal(pngrd(f)$img, m / 255, tolerance = 0)
    unlink(f)
  }
  f <- wp7pngf(wp7png(wp7filt(m, c(0, 1, 2, 3, 4), 1), 7, 5, 8, 0))
  expect_equal(pngrd(f)$img, m / 255, tolerance = 0)
  unlink(f)
  m16 <- matrix(sample(0:65535, 12, TRUE), 3, 4)
  f <- wp7pngf(wp7png(wp7filt(wp7pack(m16, 16), c(4, 3, 1), 2), 4, 3, 16, 0))
  expect_equal(pngrd(f)$img, m16 / 65535, tolerance = 0)
  unlink(f)
  m1 <- matrix(sample(0:1, 30, TRUE), 3, 10)
  f <- wp7pngf(wp7png(wp7filt(wp7pack(m1, 1), c(2, 4, 1), 1), 10, 3, 1, 0))
  expect_equal(pngrd(f)$img, m1 + 0, tolerance = 0)
  unlink(f)
  big <- matrix(sample(0:7, 64 * 80, TRUE) * 32, 64, 80)
  f <- wp7pngf(wp7png(wp7filt(big, rep(0:4, length.out = 64), 1), 80, 64,
                      8, 0))
  expect_equal(pngrd(f)$img, big / 255, tolerance = 0)
  unlink(f)
})

test_that("pngrd turns RGB, RGBA and palette images into luma", {
  set.seed(10)
  rgb <- array(sample(0:255, 72, TRUE), c(4, 6, 3))
  L <- (0.299 * rgb[, , 1] + 0.587 * rgb[, , 2] + 0.114 * rgb[, , 3]) / 255
  B <- t(apply(rgb, 1, function(x) as.vector(t(x))))
  f <- wp7pngf(wp7png(wp7filt(B, c(1, 2, 3, 4), 3), 6, 4, 8, 2))
  expect_equal(pngrd(f)$img, L, tolerance = 1e-15)
  unlink(f)
  B4 <- t(apply(rgb, 1, function(x) as.vector(t(cbind(x, 77)))))
  f <- wp7pngf(wp7png(wp7filt(B4, c(4, 4, 0, 3), 4), 6, 4, 8, 6))
  p <- pngrd(f)
  expect_no_error(drw(plot(p)))
  unlink(f)
  expect_equal(p$img, L, tolerance = 1e-15)
  expect_output(print(p), "alpha ignored")
  pal <- matrix(sample(0:255, 15, TRUE), 5)
  ix <- matrix(sample(0:4, 14, TRUE), 2, 7)
  f <- wp7pngf(wp7png(wp7filt(wp7pack(ix, 4), c(0, 2), 1), 7, 2, 4, 3,
                      plte = as.raw(as.vector(t(pal)))))
  ref <- (0.299 * pal[ix + 1, 1] + 0.587 * pal[ix + 1, 2] +
            0.114 * pal[ix + 1, 3]) / 255
  expect_equal(pngrd(f)$img, matrix(ref, 2), tolerance = 1e-15)
  unlink(f)
})

test_that("pngrd reads what R's png device writes", {
  skip_if_not(capabilities("png"))
  # the dimensions from the default device; the pixels themselves only
  # from cairo without antialiasing, whose rasterising is the same on
  # every platform (the Windows GDI device leaves the edge column of a
  # rectangle white); the pixel values of known images are tested above
  # with PNG files written byte by byte
  draw <- function(f, ...) {
    grDevices::png(f, width = 60, height = 40, ...)
    graphics::par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
    graphics::plot.new()
    graphics::rect(0, 0, 0.5, 1, col = "black", border = NA)
    grDevices::dev.off()
    if (!file.exists(f)) return(NULL)
    p <- pngrd(f)
    unlink(f)
    p
  }
  p <- draw(tempfile(fileext = ".png"))
  expect_equal(dim(p$img), c(40, 60), tolerance = testthat_tolerance())
  skip_if_not(capabilities("cairo"))
  p <- draw(tempfile(fileext = ".png"), type = "cairo", antialias = "none")
  # macOS R reports cairo but its png(type = "cairo") can write no file
  skip_if(is.null(p), "png(type = \"cairo\") wrote no file")
  expect_equal(dim(p$img), c(40, 60), tolerance = testthat_tolerance())
  expect_true(all(p$img[, 1:30] < 0.1))
  expect_true(all(p$img[, 31:60] > 0.9))
})
