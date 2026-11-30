test_that("the FFT kernel agrees with R's fft", {
  set.seed(3)
  for (n in c(1L, 2L, 8L, 64L, 1024L)) {
    z <- complex(real = rnorm(n), imaginary = rnorm(n))
    f <- .Call(C_clab_r_fft, z, FALSE)
    expect_equal(f, stats::fft(z), tolerance = 1e-12)
    g <- .Call(C_clab_r_fft, z, TRUE)
    expect_equal(g, stats::fft(z, inverse = TRUE), tolerance = 1e-12)
  }
  expect_error(.Call(C_clab_r_fft, complex(6), FALSE),
               "power of 2")
})

test_that("spgrm is the windowed periodogram computed in plain R", {
  set.seed(1)
  rate <- 8000
  x <- rnorm(1000)
  s <- spgrm(x, rate, wlen = 0.02, step = 0.01, pre = 0.97)
  L <- 160
  H <- 80
  K <- 256
  y <- c(x[1], x[-1] - 0.97 * x[-length(x)])
  w <- 0.54 - 0.46 * cos(2 * pi * (0:(L - 1)) / (L - 1))
  nf <- 1 + (1000 - L) %/% H
  P <- t(vapply(seq_len(nf), function(f) {
    seg <- y[(f - 1) * H + seq_len(L)]
    Mod(stats::fft(c(w * seg, rep(0, K - L))))^2
  }, numeric(K)))[, 1:(K / 2 + 1)]
  expect_equal(dim(s$P), c(nf, K / 2 + 1), tolerance = testthat_tolerance())
  expect_equal(s$P, P, tolerance = 1e-10)
  expect_equal(s$win, w, tolerance = 1e-15)
  expect_equal(s$freq, (0:128) * rate / K, tolerance = testthat_tolerance())
  expect_equal(s$time, ((0:(nf - 1)) * H + (L - 1) / 2) / rate,
      tolerance = testthat_tolerance())
})

test_that("a sum of sinusoids peaks at its frequencies", {
  rate <- 8000
  t <- (0:3999) / rate
  x <- sin(2 * pi * 500 * t) + 0.5 * sin(2 * pi * 1500 * t)
  s <- spgrm(x, rate, wlen = 0.032, step = 0.016)
  m <- colMeans(s$P)
  pk <- s$freq[order(m, decreasing = TRUE)[1:2]]
  expect_setequal(pk, c(500, 1500))
  # amplitude ratio 2 : power ratio 4 at bins hit exactly (256 points)
  expect_equal(m[s$freq == 500] / m[s$freq == 1500], 4, tolerance = 1e-2)
})

test_that("spgrm takes a wavrd result and refuses bad framing", {
  f <- wp7wav(round(1000 * sin(1:400)), rate = 8000)
  on.exit(unlink(f))
  w <- wavrd(f)
  expect_output(print(w))
  expect_no_error(drw(plot(w)))
  expect_equal(spgrm(w)$P, spgrm(w$x, 8000)$P, tolerance = testthat_tolerance())
  expect_output(print(spgrm(w)), "Spectrogram: 4 frames")
  expect_error(spgrm(1:10, 8000), "shorter than one frame")
  expect_error(spgrm(c(1, NA, 3), 1), "finite")
  expect_error(spgrm(rnorm(400), 8000, nfft = 200), "power of 2")
  expect_error(spgrm(rnorm(400), 8000, nfft = 128), "nfft")
  expect_error(spgrm(rnorm(400), 8000, pre = 1), "below 1")
  expect_error(spgrm(rnorm(400)), "rate")
})
