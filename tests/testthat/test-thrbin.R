test_that("thrbin minimises the Li-Lee cross entropy over all levels", {
  set.seed(51)
  I <- matrix(c(rbeta(300, 2, 8), rbeta(200, 8, 3)), 25)
  b <- thrbin(I, "li")
  expect_no_error(drw(plot(b)))
  lv <- floor(I * 255) + 1
  h <- tabulate(lv, 256)
  i <- 1:256
  eta <- vapply(2:256, function(t) {
    lo <- i < t
    n1 <- sum(h[lo])
    n2 <- sum(h[!lo])
    if (n1 == 0 || n2 == 0) return(NaN)
    s1 <- sum(i[lo] * h[lo])
    s2 <- sum(i[!lo] * h[!lo])
    -s1 * log(s1 / n1) - s2 * log(s2 / n2)
  }, 0)
  expect_equal(b$crit, eta, tolerance = 1e-12)
  t <- which.min(eta) + 1
  expect_equal(b$thr, (t - 1) / 255, tolerance = testthat_tolerance())
  expect_identical(b$img, lv >= t)
})

test_that("thrbin Otsu maximises the between-class variance", {
  set.seed(52)
  I <- matrix(c(runif(100, 0, 0.3), runif(60, 0.6, 1)), 16)
  b <- thrbin(I, "otsu")
  lv <- floor(I * 255) + 1
  bc <- vapply(2:256, function(t) {
    a <- lv[lv < t]
    z <- lv[lv >= t]
    if (!length(a) || !length(z)) return(NaN)
    length(a) * length(z) / length(lv)^2 * (mean(a) - mean(z))^2
  }, 0)
  expect_equal(b$crit, bc, tolerance = 1e-12)
  expect_identical(b$img, lv >= which.max(bc) + 1)
  # two well separated groups are split between them
  expect_identical(b$img, I > 0.5)
  expect_output(print(b), "Otsu threshold")
})

test_that("thrbin refuses a flat image and values outside [0, 1]", {
  expect_error(thrbin(matrix(0.3, 4, 4)), "single grey level")
  expect_error(thrbin(matrix(-1, 2, 2)), "\\[0, 1\\]")
})
