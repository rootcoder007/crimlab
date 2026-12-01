wav2 <- function(l, r, rate = 8000) {
  # a 16-bit PCM WAV file of two channels
  f <- tempfile(fileext = ".wav")
  s <- as.integer(round(32767 * rbind(l, r)))
  con <- file(f, "wb")
  on.exit(close(con))
  nb <- 2L * length(s)
  writeChar("RIFF", con, eos = NULL)
  writeBin(36L + nb, con, size = 4, endian = "little")
  writeChar("WAVEfmt ", con, eos = NULL)
  writeBin(c(16L), con, size = 4, endian = "little")
  writeBin(c(1L, 2L), con, size = 2, endian = "little")
  writeBin(c(as.integer(rate), as.integer(rate) * 4L), con, size = 4,
           endian = "little")
  writeBin(c(4L, 16L), con, size = 2, endian = "little")
  writeChar("data", con, eos = NULL)
  writeBin(nb, con, size = 4, endian = "little")
  writeBin(s, con, size = 2, endian = "little")
  f
}

t <- (0:1599) / 8000
sig <- sin(2 * pi * 200 * t) * (t > 0.05 & t < 0.15)

test_that("a two-channel WAV prints, plots and feeds vadrm", {
  w <- wavrd(wav2(sig, sig))
  expect_identical(as.integer(w$chan), 2L)
  expect_output(v <- print(w), "2 channels averaged")
  expect_identical(v, w)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(w), w)
  a <- vadrm(w)
  b <- vadrm(w$x, w$rate)
  expect_identical(a$keep, b$keep)
  expect_true(any(a$keep))
  expect_false(all(a$keep))
  expect_identical(plot(a), a)
})

test_that("vadrm and spgrm refuse bad signals and frames", {
  expect_error(vadrm(c(sig, Inf), 8000), "`x` must be finite")
  expect_error(vadrm(sig, 8000, wlen = 1e-5),
               "`wlen` and `step` must span a sample")
  expect_error(spgrm(c(sig, NA), 8000), "`x` must be finite")
  expect_error(spgrm(sig, 8000, wlen = 1e-4),
               "`wlen` must span at least 2 samples")
  expect_error(spgrm(sig, 8000, step = 1e-5),
               "`step` must span at least 1 sample")
})

test_that("spgrm plots its power in decibels", {
  s <- spgrm(sig, 8000)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(s), s)
  expect_identical(plot(s, db = 20), s)
})

test_that("thrbin plots the image and its criterion", {
  set.seed(3)
  m <- matrix(c(runif(50, 0, 0.3), runif(50, 0.7, 1)), 10)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (k in c("li", "otsu")) {
    b <- thrbin(m, k)
    expect_identical(plot(b), b)
    # the two halves of the image fall on either side of the threshold
    expect_identical(mean(b$img), 0.5)
  }
})
