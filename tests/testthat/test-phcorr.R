wp7tread <- function() {
  outer(1:32, 1:64, function(i, j) {
    0.5 + 0.3 * ((i %/% 4 + j %/% 6) %% 2) + 0.1 * sin(i * j / 17)
  })
}

test_that("phcorr finds a circular shift with peak 1", {
  a <- wp7tread()
  b <- a[c(5:32, 1:4), c(9:64, 1:8)]  # b(x) = a(x + (4, 8))
  for (m in c("poc", "ncc")) {
    p <- phcorr(a, b, m)
    expect_equal(unname(p$shift), c(4, 8), tolerance = testthat_tolerance())
    # POC: frequencies where the pattern has no energy are set to 0
    if (m == "ncc") {
      expect_equal(p$peak, 1, tolerance = 1e-10)
    } else {
      expect_gt(p$peak, 0.99)
    }
  }
  # negative shifts are reported signed
  b2 <- a[c(29:32, 1:28), c(61:64, 1:60)]  # b2(x) = a(x - (4, 4))
  expect_equal(unname(phcorr(a, b2)$shift), c(-4, -4),
      tolerance = testthat_tolerance())
  expect_output(print(phcorr(a, b, "ncc")), "peak 1.0000 at a shift of 4 rows")
})

test_that("phcorr NCC is the Pearson correlation of circular shifts", {
  set.seed(61)
  a <- matrix(runif(64), 8)
  b <- matrix(runif(64), 8)
  p <- phcorr(a, b, "ncc")
  expect_no_error(drw(plot(p)))
  sh <- function(m, u, v) {
    m[(seq_len(8) - 1 - u) %% 8 + 1, (seq_len(8) - 1 - v) %% 8 + 1]
  }
  ref <- outer(0:7, 0:7, Vectorize(function(u, v) {
    sum((a - mean(a)) * (sh(b, u, v) - mean(b))) /
      (64 * sqrt(mean((a - mean(a))^2)) * sqrt(mean((b - mean(b))^2)))
  }))
  expect_equal(p$surf, ref, tolerance = 1e-10)
  expect_equal(p$peak, max(ref), tolerance = 1e-10)
  # the phase-only surface by R's fft
  A <- fft(a)
  B <- fft(b)
  R <- A * Conj(B)
  R <- R / Mod(R)
  expect_equal(phcorr(a, b)$surf, Re(fft(R, inverse = TRUE)) / 64,
               tolerance = 1e-10)
})

test_that("phcorr pads to powers of 2 and refuses mismatched images", {
  a <- matrix(runif(30), 5, 6)
  p <- phcorr(a, a)
  expect_equal(p$dim, c(8, 8), tolerance = testthat_tolerance())
  expect_equal(unname(p$shift), c(0, 0), tolerance = testthat_tolerance())
  expect_error(phcorr(a, a[, 1:5]), "same size")
  expect_error(phcorr(matrix(1, 4, 4), matrix(1, 4, 4), "ncc"), "constant")
})
