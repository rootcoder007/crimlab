test_that("cldfr solves Sb v = lambda Sw v with v' Sw v = 1", {
  set.seed(21)
  spk <- rep(letters[1:5], each = 6)
  x <- matrix(rnorm(90), 30) + matrix(rnorm(15, sd = 2), 5)[as.integer(
    factor(spk)), ]
  f <- cldfr(x, spk)
  expect_no_error(drw(plot(f)))
  gm <- rowsum(x, spk) / 6
  m <- colMeans(x)
  Sw <- crossprod(x - gm[spk, ]) / (30 - 5)
  Sb <- crossprod(sqrt(6) * sweep(gm, 2, m)) / (5 - 1)
  e <- eigen(solve(Sw) %*% Sb)
  expect_equal(f$ev, Re(e$values[1:3]), tolerance = 1e-8)
  expect_equal(crossprod(f$W, Sw %*% f$W), diag(3), tolerance = 1e-8)
  expect_equal(Sb %*% f$W, Sw %*% f$W %*% diag(f$ev), tolerance = 1e-8)
  expect_equal(f$z, sweep(x, 2, m) %*% f$W, tolerance = 1e-12)
  # the scaling of lda() of MASS, stored in ref/cldfr.txt by dev/ref/cldfr.R
  s <- refget("cldfr")
  expect_equal(sum(x), s$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(s$scal, abs(f$W), tolerance = 1e-6)
})

test_that("cldfr projects new vectors and refuses too few rows", {
  set.seed(2)
  x <- matrix(rnorm(40), 20)
  spk <- rep(1:4, 5)
  f <- cldfr(x, spk, k = 1, new = x[1:3, ])
  expect_equal(f$new, f$z[1:3, , drop = FALSE],
      tolerance = testthat_tolerance())
  expect_output(print(f), "1 of 2 dimensions")
  expect_error(cldfr(x[1:5, ], spk[1:5]), "at least")
  expect_error(cldfr(x, rep(1, 20)), "two speakers")
  expect_error(cldfr(x, spk, k = 3), "k")
  expect_error(cldfr(x, spk[-1]), "each row")
})
