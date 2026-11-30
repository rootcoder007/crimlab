test_that("pnmrd reads binary and ASCII greymaps row by row", {
  m <- matrix(c(0, 10, 255, 128, 7, 99), 2, 3, byrow = TRUE)
  for (mg in c("P5", "P2")) {
    f <- wp7pnm(m, mg)
    p <- pnmrd(f)
    unlink(f)
    expect_equal(p$img, m / 255, tolerance = 0)
    expect_equal(c(p$maxval, p$chan), c(255, 1),
        tolerance = testthat_tolerance())
  }
  m16 <- matrix(c(0, 300, 65535, 1000), 2)
  f <- wp7pnm(m16, "P5", mx = 65535)
  expect_equal(pnmrd(f)$img, m16 / 65535, tolerance = 0)
  unlink(f)
})

test_that("pnmrd turns colour into BT.601 luma", {
  a <- array(c(255, 0, 0, 10, 0, 255, 0, 20, 0, 0, 255, 30), c(2, 2, 3))
  for (mg in c("P6", "P3")) {
    f <- wp7pnm(a, mg)
    p <- pnmrd(f)
    unlink(f)
    ref <- (0.299 * a[, , 1] + 0.587 * a[, , 2] + 0.114 * a[, , 3]) / 255
    expect_equal(p$img, ref, tolerance = 1e-15)
    expect_equal(p$chan, 3, tolerance = testthat_tolerance())
    expect_output(print(p), "colour to grey")
  }
})

test_that("pnmrd refuses other formats and broken files", {
  f <- tempfile()
  writeBin(as.raw(c(0x89, 0x50, 0x4e, 0x47)), f)
  expect_error(pnmrd(f), "convert PNG")
  writeBin(charToRaw("P1\n2 2\n0 1 1 0\n"), f)
  expect_error(pnmrd(f), "PBM")
  writeBin(c(charToRaw("P5\n4 4\n255\n"), as.raw(1:5)), f)
  expect_error(pnmrd(f), "truncated")
  writeBin(charToRaw("P2\n2 1\n10\n3 11\n"), f)
  expect_error(pnmrd(f), "above the stated maxval")
  writeBin(charToRaw("P5\n0 2\n255\n"), f)
  expect_error(pnmrd(f), "header")
  unlink(f)
})
