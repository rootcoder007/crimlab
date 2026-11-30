# The chapter's contrast step written out in plain R.
wp7con <- function(I, bs, dmin, L, global = FALSE) {
  h <- nrow(I)
  w <- ncol(I)
  if (global) bs <- max(h, w)
  rs <- split(seq_len(h), (seq_len(h) - 1) %/% bs)
  cs <- split(seq_len(w), (seq_len(w) - 1) %/% bs)
  B <- NULL
  for (r in rs) for (c in cs) {
    v <- I[r, c]
    hi <- min(max(v), 2 * mean(v) - min(v))
    lo <- min(v)
    if (hi - lo < dmin) {
      p <- (hi + min(v) + dmin) / 2
      q <- (hi + min(v) - dmin) / 2
      hi <- p
      lo <- q
      if (hi > 1) {
        hi <- 1
        lo <- 1 - dmin
      } else if (lo < 0) {
        lo <- 0
        hi <- dmin
      }
    }
    B <- rbind(B, c(mean(range(r)) - 1, mean(range(c)) - 1, lo, hi))
  }
  pr <- row(I) - 1
  pc <- col(I) - 1
  mp <- function(k) {
    if (nrow(B) == 1L) return(matrix(B[1, k], h, w))
    num <- den <- 0
    for (b in seq_len(nrow(B))) {
      e <- exp(-((pr - B[b, 1])^2 + (pc - B[b, 2])^2) / (2 * L^2))
      num <- num + e * B[b, k]
      den <- den + e
    }
    num / den
  }
  lo <- mp(3)
  hi <- mp(4)
  # pmax(M, 0), not pmax(0, M): the attributes come from the first
  list(img = pmin(pmax((I - lo) / (hi - lo), 0), 1), lo = lo, hi = hi)
}

test_that("shprep local and global contrast follow sec. 17.7.1", {
  set.seed(41)
  I <- matrix(runif(130, 0.1, 0.6), 10, 13)
  I[2:4, 5:9] <- 0.9
  I[8:10, 1:3] <- 0.12  # a flat block: the d_min rule
  r <- shprep(I, inv = FALSE, mthd = "local", blk = 4, dmin = 0.2, L = 3)
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  ref <- wp7con(I, 4, 0.2, 3)
  expect_equal(r$lo, ref$lo, tolerance = 1e-12)
  expect_equal(r$hi, ref$hi, tolerance = 1e-12)
  expect_equal(r$img, ref$img, tolerance = 1e-12)
  g <- shprep(I, inv = FALSE, mthd = "global", dmin = 0.2)
  expect_equal(g$img, wp7con(I, 4, 0.2, 3, global = TRUE)$img,
               tolerance = 1e-12)
  expect_output(print(r), "contrast local")
})

test_that("shprep inverts a bright background and filters", {
  I <- matrix(0.9, 12, 12)
  I[4:8, 4:8] <- 0.1
  r <- shprep(I, mthd = "none")
  expect_true(r$inv)
  expect_equal(r$img, 1 - I, tolerance = testthat_tolerance())
  expect_false(shprep(1 - I, mthd = "none")$inv)
  # Gaussian filter: separable, weights summing to 1, edges replicated
  s <- 1
  k <- dnorm(-3:3, sd = s)
  k <- k / sum(k)
  pad <- function(v) c(rep(v[1], 3), v, rep(v[length(v)], 3))
  sm <- function(v) {
    vapply(seq_along(v), function(i) sum(k * pad(v)[i + 0:6]), 0)
  }
  J <- 1 - I
  ref <- t(apply(apply(J, 2, sm), 1, sm))
  g <- shprep(I, mthd = "none", sig = s)
  expect_equal(g$img, ref, tolerance = 1e-12)
  # Laplacian sharpening of a constant image changes nothing
  expect_equal(shprep(matrix(0.4, 5, 5), FALSE, "none", lap = 2)$img,
               matrix(0.4, 5, 5), tolerance = testthat_tolerance())
})

test_that("shprep refuses values outside [0, 1] and bad settings", {
  expect_error(shprep(matrix(2, 3, 3)), "\\[0, 1\\]")
  expect_error(shprep(1:5), "numeric matrix")
  expect_error(shprep(matrix(0.5, 3, 3), dmin = 0), "dmin")
  expect_error(shprep(matrix(0.5, 3, 3), inv = "yes"), "inv")
})
