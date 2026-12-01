# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# the helpers of the forensic DNA functions: tables of allele
# frequencies, reference profiles and mixtures, each refusal in its words

test_that("tables of columns are checked, NULL allowed when asked", {
  expect_identical(.frand("a"), "a")
  expect_identical(.frand(c("a", "b", "c")), "a, b and c")
  expect_null(.frdf(NULL, "id", "ref", "f", null = TRUE))
  expect_error(.frdf(list(), "id", "ref", "f", null = TRUE),
               "`ref` must be NULL or a data frame with columns id",
               fixed = TRUE)
  expect_error(.frdf(list(), c("a", "b"), "mix", "f"),
               "`mix` must be a data frame with columns a and b",
               fixed = TRUE)
  expect_identical(.frlab(factor(c("x", "y")), "id", "f"), c("x", "y"))
  expect_error(.frlab(c("x", NA), "id", "f"),
               "`id` must be labels with no missing values", fixed = TRUE)
})

test_that("a table of frequencies is refused in its own words", {
  fq <- function(l, a, f) data.frame(locus = l, allele = a, freq = f)
  e <- function(d, msg) expect_error(.frfq(d, "f"), msg, fixed = TRUE)
  e(fq("L1", "a", 1.5), "`freq$freq` must be numbers above 0 and at most 1")
  e(fq(character(0), character(0), numeric(0)),
    "`freq` must have at least one row")
  e(fq(c("L1", "L1"), c("a", "a"), c(0.2, 0.3)),
    "`freq` lists an allele twice at one marker")
  e(fq(c("L1", "L1"), c("a", "b"), c(0.6, 0.7)),
    "`freq` sums above 1 at marker L1")
  ok <- .frfq(fq(c("L1", "L1"), c("a", "b"), c(0.4, 0.6)), "f")
  expect_identical(ok$L1, c(a = 0.4, b = 0.6))
})

test_that("reference profiles: one genotype per marker, each id once", {
  r <- data.frame(id = c("p", "p"), locus = c("L1", "L1"), a1 = c("a", "a"),
                  a2 = c("b", "b"))
  expect_error(.frref(r, "f"),
               "`ref` gives one profile two genotypes at one marker",
               fixed = TRUE)
  ref <- .frref(r[1L, ], "f")
  expect_error(.frids(c("p", "p"), ref, "sus", "f"),
               "`sus` names a profile twice", fixed = TRUE)
  expect_identical(.frgt(ref, "p", "L1", "f"), c("a", "b"))
  expect_error(.frgt(ref, "p", "L2", "f"),
               "profile p has no genotype at marker L2", fixed = TRUE)
})

test_that("a mixture must have at least one allele", {
  fq <- data.frame(locus = "L1", allele = "a", freq = 0.5)
  mx <- data.frame(locus = character(0), allele = character(0))
  expect_error(.frmix(mx, fq, "f"), "`mix` must have at least one allele",
               fixed = TRUE)
})
