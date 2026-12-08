# SPDX-License-Identifier: GPL-3.0-or-later
#
# The C entry points refuse bad input on their own.
#
# Each of these has an R wrapper that checks its arguments first, which is where
# a user's mistake is normally caught. That leaves the check inside the C entry
# point unreachable from the public function and untested -- and it is the one
# that still has to hold when the CLI, the Python binding or a `.Call` from
# someone else's package reaches the kernel directly. These tests call the
# entry points the way those callers do, past the wrapper.

test_that("the geometry entry point refuses vectors of different length", {
  expect_error(
    .Call(C_clab_r_ptwkt, c(1, 2, 3), c(4, 5)),
    "differ in length"
  )
})

test_that("the schema entry point refuses a frame it cannot read", {
  # a data frame with no columns has no header to read; the wrapper would not
  # get this far, but the entry point must not read past what it was given
  expect_error(.Call(C_clab_r_crimesch, data.frame()))
})

test_that("the map entry point refuses mismatched coordinate vectors", {
  expect_error(
    .Call(C_clab_r_svgmap, c(1, 2, 3), c(4, 5), 400, 300),
    "differ in length|length"
  )
})

test_that("the mixed model entry point refuses a design of the wrong length", {
  y <- c(1, 2, 3, 4)
  X <- matrix(1, nrow = 4, ncol = 1)
  g <- c(1L, 1L, 2L)
  expect_error(.Call(C_clab_r_hlmfit, y, X, g, TRUE))
})

# These three raised R errors from inside C++ frames, so the long jump
# skipped the destructors of their std::vector locals; they now unwind
# first and raise from the entry point, with the same messages.
test_that("the bootstrap covariance refuses draws with no complete row", {
  expect_error(
    .Call(C_clab_r_axcov, matrix(NA_real_, 2, 2)),
    "no complete element pairs"
  )
})

test_that("the contraction curve refuses a share past its last knot", {
  expect_error(
    .Call(
      C_clab_r_j2ctr,
      rep(1, 4),
      c(1, 0, -1, -1),
      as.double(1:4),
      as.double(1:4),
      c(1L, 1L, 2L, 2L),
      2L,
      1L,
      NULL
    ),
    "subscript out of bounds"
  )
})

test_that("the Cox likelihood refuses a set without its elements", {
  expect_error(
    .Call(C_clab_r_cxev, matrix(0, 1, 1), 0, 1, list(a = 1), FALSE),
    "no element o1"
  )
})
