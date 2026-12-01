# The image readers and tread pictures: path refusals, PNG and PNM files
# given by path, print and plot methods (pnmrd.R, pngrd.R, phcorr.R,
# shacc.R, shprep.R), and print methods of shfpr() and shmin().

pgmf <- function(m, magic = "P5") {
  f <- tempfile(fileext = ".pnm")
  hd <- charToRaw(sprintf("%s\n%d %d\n255\n", magic, ncol(m), nrow(m)))
  px <- if (magic == "P6") as.raw(rep(t(m), each = 3)) else as.raw(t(m))
  writeBin(c(hd, px), f)
  f
}

pngf <- function(m) {
  f <- tempfile(fileext = ".png")
  writeBin(wp7png(wp7rows8(m), ncol(m), nrow(m), 8, 0), f)
  f
}

imgm <- function() outer(1:6, 1:8, function(i, j) 30 * ((i + j) %% 3))

test_that("pnmrd and pngrd refuse bad paths, print and plot", {
  expect_error(pnmrd(1), "`file` must be one path")
  expect_error(pnmrd(tempdir()), "does not exist")
  expect_error(pngrd(NA_character_), "`file` must be one path")
  expect_error(pngrd(file.path(tempdir(), "none.png")), "does not exist")
  f <- pgmf(imgm(), "P6")
  on.exit(unlink(f), add = TRUE)
  p <- pnmrd(f)
  expect_match(capture.output(print(p)),
               "^Image 8 x 6 pixels \\(width x height\\), colour to grey")
  expect_identical(drw(plot(p)), p)
  g <- pngf(imgm())
  on.exit(unlink(g), add = TRUE)
  q <- pngrd(g)
  expect_identical(drw(plot(q, main = "png")), q)
})

test_that("phcorr reads images by path and plots the surface", {
  a <- outer(1:16, 1:16, function(i, j) 100 + 80 * sin(i / 3) * cos(j / 4))
  a <- round(a)
  b <- a[c(3:16, 1:2), c(5:16, 1:4)]
  fa <- pgmf(a)
  fb <- pngf(b)
  on.exit(unlink(c(fa, fb)), add = TRUE)
  p <- phcorr(fa, fb)
  expect_identical(p, phcorr(a / 255, b / 255))
  k <- keeps(plot(p))
  expect_false(k$visible)
  expect_identical(k$value, p)
  expect_error(phcorr(a, replace(a, 1, NA)), "`b` must hold finite values")
  # a reader's result is taken for its image
  expect_identical(phcorr(pnmrd(fa), pngrd(fb)), p)
})

test_that("phcorr plots a one-row surface", {
  a <- matrix(c(1, 5, 2, 8, 3, 9, 4, 7), 1)
  p <- phcorr(a, a[, c(3:8, 1:2), drop = FALSE])
  expect_identical(p$dim[1], 1)
  expect_identical(drw(plot(p)), p)
})

test_that("shacc plots marks, labels and wear", {
  b <- matrix(FALSE, 30, 40)
  b[5:12, 5:35] <- TRUE
  b[18:25, 5:35] <- TRUE
  b[8:9, 15:16] <- FALSE
  b[18:19, 28:30] <- FALSE
  a <- shacc(b)
  k <- keeps(plot(a))
  expect_false(k$visible)
  expect_identical(k$value, a)
  e <- shacc(matrix(FALSE, 10, 10))
  expect_identical(nrow(e$acc), 0L)
  expect_identical(drw(plot(e)), e)
})

test_that("shprep prints and plots both images", {
  m <- outer(1:30, 1:20, function(i, j) {
    (0.2 + 0.5 * ((i %/% 6) %% 2)) * (0.5 + j / 40)
  })
  p <- shprep(m, inv = TRUE, blk = 10)
  out <- capture.output(v <- withVisible(print(p)))
  expect_false(v$visible)
  expect_match(out[1], "^Preprocessed image 20 x 30 \\(width x height\\), inv")
  k <- keeps(plot(p))
  expect_false(k$visible)
  expect_true(k$par)
})

test_that("shfpr and shmin print their summaries", {
  s <- shfpr(xb = c(9, 3, 2, 6, 1), nb = c(17, 6, 6, 17, 1),
             xa = c(3, 2, 2, 2, 1), na = c(3, 3, 3, 3, 2))
  out <- capture.output(v <- withVisible(print(s)))
  expect_false(v$visible)
  expect_identical(out[1], "shfpr: shift of proportions at 5 sites")
  expect_match(out[2], "significant\\) at 90%$")
  d <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10,
         11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
  m <- shmin(d, len = 8, srf = 1.5)
  out <- capture.output(print(m))
  expect_match(out[1], paste0("^shmin: ", m$tot, " shifts of 8 hours cover",
                              " 24 hours"))
  expect_identical(trimws(out[3]),
                   paste("officers to assign:", format(m$ros)))
  st <- rep(FALSE, 24)
  st[c(7, 15, 23)] <- TRUE
  # a logical `start` is the same as the hours 6, 14 and 22
  expect_identical(shmin(d, 8, start = st)$x, shmin(d, 8, c(6, 14, 22))$x)
})
