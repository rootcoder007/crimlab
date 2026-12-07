# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# The numbers of a model's JSON (.frjs(), read by .odjson()): written with
# the shortest digits that read back the same and read as the nearest
# double, both in C++ (src/dfmt.h) and not by the C library, whose printf
# and strtod missed the last digit on Windows on arm64

bits <- function(x) writeBin(x, raw())

test_that("doubles go to the JSON of a model and back to the last bit", {
  set.seed(11)
  edge <- c(0.15789473684210528, -0.18100000000000002, -0.13612794718629909,
            9 / 57, 0.35, 0.1, 1 / 3, 2 / 3, 1, -1, 0, -0, 2^53, 2^53 + 2,
            1e15, 1e16, 1e23, 1e-5, 1e-4, 123456.789,
            .Machine$double.xmax, -.Machine$double.xmax,
            .Machine$double.xmin, 2^-1022 - 2^-1074, 2^-1074, -2^-1074,
            2^-1073, 4503599627370497 * 2^-1074)
  pat <- readBin(as.raw(sample(0:255, 8 * 3000, TRUE)), "double", 3000)
  x <- c(edge, rnorm(1000), runif(1000) * 10^runif(1000, -300, 300),
         pat[is.finite(pat)])
  y <- unlist(.odjson(.frjs(list(a = x)))$a)
  expect_length(y, length(x))
  expect_identical(bits(y), bits(x))
})

test_that("the text is the shortest, and text of 17 digits reads exactly", {
  expect_identical(.frjs(list(a = c(0.35, 0.1, 1e15, 1e16, -0, NA, 2^-1074))),
                   paste0("{\"a\":[0.35,0.1,1000000000000000,1e+16,-0,null,",
                          "5e-324]}"))
  # the texts of the failing Windows arm64 run: each pair, one double
  y <- .odjson(paste0("[0.15789473684210527,0.15789473684210529,",
                      "-0.18100000000000001,-0.18100000000000003,",
                      "-0.1361279471862991,-0.13612794718629908]"))
  expect_identical(bits(unlist(y)),
                   bits(rep(c(0x1.435e50d79435fp-3, -0x1.72b020c49ba5fp-3,
                              -0x1.16ca3fc9e4e79p-3), each = 2)))
  # ties to even, overflow, underflow, and more than 780 digits
  expect_identical(bits(unlist(.odjson(paste0(
    "[9007199254740993,9007199254740995,1e400,-1e-400,",
    "2.4703282292062327e-324,2.4703282292062328e-324,",
    "9007199254740993.", strrep("0", 800), "1]")))),
    bits(c(2^53, 2^53 + 4, Inf, -0, 0, 2^-1074, 2^53 + 2)))
})
