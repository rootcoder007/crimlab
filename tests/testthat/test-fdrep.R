# fdrep(): the map's worked example, the repair written with quantile()
# and median() as the map computes it, partial repair, ties, missing
# values, the input forms and the refusals.

fx <- c(1, 2, 3, 4, 3, 4, 5, 6)
fg <- rep(c("a", "b"), each = 4)

ref <- function(x, g, lam = 1) {
  r <- ave(x, g, FUN = function(v) rank(v) / length(v))
  t <- vapply(r, function(p) {
    median(vapply(unique(g), function(l) {
      unname(quantile(x[g == l], p, type = 1))
    }, 0))
  }, 0)
  (1 - lam) * x + lam * t
}

test_that("fdrep: the worked example and partial repair", {
  r <- fdrep(fx, fg)
  expect_s3_class(r, "fdrep")
  expect_equal(r$x, c(2, 3, 4, 5, 2, 3, 4, 5), tolerance = testthat_tolerance())
  expect_equal(fdrep(fx, fg, lambda = 0.5)$x,
               c(1.5, 2.5, 3.5, 4.5, 2.5, 3.5, 4.5, 5.5))
  expect_equal(fdrep(fx, fg, lambda = 0)$x, fx,
      tolerance = testthat_tolerance())
  expect_identical(r$cols, "x")
  expect_output(print(r), "fdrep: x repaired, lambda 1")
})

test_that("fdrep: three groups, unequal sizes, ties, against quantile()", {
  set.seed(5)
  x <- round(rexp(61) * 10)
  g <- sample(c("p", "q", "r"), 61, TRUE)
  expect_equal(fdrep(x, g)$x, ref(x, g), tolerance = 1e-14)
  expect_equal(fdrep(x, g, lambda = 0.3)$x, ref(x, g, 0.3),
               tolerance = 1e-14)
  g4 <- sample(c("p", "q", "r", "s"), 61, TRUE)
  expect_equal(fdrep(x, g4)$x, ref(x, g4), tolerance = 1e-14)
  o <- sample(61)
  expect_equal(fdrep(x[o], g[o])$x, fdrep(x, g)$x[o],
      tolerance = testthat_tolerance())
  # ranks within groups are kept
  y <- fdrep(x, g)$x
  for (l in c("p", "q", "r")) {
    k <- g == l
    expect_true(all(diff(y[k][order(x[k])]) >= 0))
  }
})

test_that("fdrep: forms, missing values, refusals", {
  d <- data.frame(u = fx, v = rev(fx), s = letters[1:8])
  r <- fdrep(d, fg)
  expect_identical(r$cols, c("u", "v"))
  expect_identical(r$x$s, letters[1:8])
  expect_equal(r$x$u, fdrep(fx, fg)$x, tolerance = testthat_tolerance())
  m <- fdrep(cbind(a = fx, b = fx^2), fg)$x
  expect_true(is.matrix(m))
  expect_identical(colnames(m), c("a", "b"))
  xn <- c(fx, NA)
  rn <- fdrep(xn, c(fg, "a"))$x
  expect_equal(rn, c(fdrep(fx, fg)$x, NA), tolerance = testthat_tolerance())
  expect_error(fdrep(fx, c(fg[-1], NA)), "narm")
  rm <- fdrep(fx, c(fg[-1], NA), narm = TRUE)$x
  expect_identical(rm[8], 6)
  expect_error(fdrep(fx, fg, lambda = 2), "between 0 and 1")
  expect_error(fdrep(data.frame(s = letters[1:8]), fg), "numeric column")
  expect_error(fdrep(fx, fg[-1]), "one value per row")
})
