wp7mel <- function(f) 2595 * log10(1 + f / 700)
wp7imel <- function(m) 700 * (10^(m / 2595) - 1)

# The filter bank computed from its definition.
wp7fb <- function(J, lo, hi, fq) {
  e <- wp7imel(seq(wp7mel(lo), wp7mel(hi), length.out = J + 2))
  t(vapply(seq_len(J), function(j) {
    a <- e[j]
    b <- e[j + 1]
    c <- e[j + 2]
    dn <- ifelse(fq > b & fq <= c, (c - fq) / (c - b), 0)
    ifelse(fq >= a & fq <= b, (fq - a) / (b - a), dn)
  }, numeric(length(fq))))
}

test_that("two filters: c1 is (E1 - E2) / sqrt(2), computed by hand", {
  set.seed(2)
  x <- rnorm(800)
  s <- spgrm(x, 8000)
  expect_no_error(drw(plot(s)))
  m <- mfccx(s, nfilt = 2, ncep = 1, ord = 0)
  expect_no_error(drw(plot(m)))
  H <- wp7fb(2, 0, 4000, s$freq)
  expect_equal(m$fb, H, tolerance = 1e-12)
  E <- log(s$P %*% t(H))
  expect_equal(m$lE, E, tolerance = 1e-12)
  expect_equal(unname(m$c[, 1]), (E[, 1] - E[, 2]) / sqrt(2),
               tolerance = 1e-12)
})

test_that("mfccx is the DCT of the log mel energies, with deltas", {
  set.seed(5)
  rate <- 8000
  x <- rnorm(4000)
  s <- spgrm(x, rate)
  m <- mfccx(s, nfilt = 20, band = c(300, 3400), ncep = 12, ord = 2, k = 2)
  H <- wp7fb(20, 300, 3400, s$freq)
  E <- log(s$P %*% t(H))
  D <- sqrt(2 / 20) * cos(pi * outer(1:20 - 0.5, 1:12) / 20)
  C <- E %*% D
  dl <- function(a, k) {
    n <- nrow(a)
    cl <- function(i) pmin(pmax(i, 1), n)
    Reduce(`+`, lapply(seq_len(k), function(i) {
      i * (a[cl(seq_len(n) + i), , drop = FALSE] -
             a[cl(seq_len(n) - i), , drop = FALSE])
    })) / (2 * sum(seq_len(k)^2))
  }
  d1 <- dl(C, 2)
  d2 <- dl(d1, 2)
  expect_equal(unname(m$c), cbind(C, d1, d2), tolerance = 1e-10)
  expect_identical(colnames(m$c)[c(1, 13, 25)], c("c1", "d1", "dd1"))
  # the deltas of a linear trend are its slope away from the ends
  a <- matrix(3 * (1:10), 10, 1)
  expect_equal(dl(a, 2)[3:8], rep(3, 6), tolerance = testthat_tolerance())
})

test_that("mfccx takes signals and refuses bad settings", {
  t <- (0:3999) / 8000
  x <- sin(2 * pi * 300 * t) + 0.3 * sin(2 * pi * 1200 * t)
  m <- mfccx(x, 8000)
  expect_s3_class(m, "mfccx")
  expect_equal(dim(m$c), c(nrow(spgrm(x, 8000)$P), 42),
      tolerance = testthat_tolerance())
  expect_output(print(m), "14 coefficients \\+ deltas \\+ double deltas")
  expect_error(mfccx(x, 8000, ncep = 26), "below `nfilt`")
  expect_error(mfccx(x, 8000, band = c(300, 5000)), "band")
  expect_error(mfccx(x, 8000, ord = 3), "ord")
  expect_warning(mfccx(x, 8000, nfilt = 60, band = c(0, 400)),
                 "cover no FFT bin")
})
