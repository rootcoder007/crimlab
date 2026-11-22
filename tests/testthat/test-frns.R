# Values of the forensic kernels are checked in C++ (src/t_frns.cpp); here
# what R forms itself, the labels and the messages.

test_that("gtmp labels its loci and gives the ratio as the inverse", {
  r <- gtmp(c(a = 0.1, b = 0.2), c(0.3, NA), hom = c(FALSE, TRUE))
  expect_equal(r[["log10lr"]], -r[["log10mp"]], tolerance = 1e-10)
  expect_identical(r[["locus"]][["locus"]], c("a", "b"))
})

test_that("lrpost applies Bayes rule", {
  expect_equal(lrpost(1e6, 1 / 5e6), (1e6 / (5e6 - 1)) / (1 + 1e6 / (5e6 - 1)),
               tolerance = 1e-10)
  expect_equal(lrpost(1, 0.3), 0.3)
  expect_equal(lrpost(c(1, 3), c(0.5, 0.25)), c(0.5, 0.5))
  expect_equal(lrpost(1e308, 0.5), 1, tolerance = 1e-10)
})

test_that("bad forensic input stops with the argument named", {
  errs("gtmp", list(
    list("`p`", 0),
    list("at most 1", 1.2, hom = TRUE),
    list("`q`", 0.2),
    list("`q`", 0.6, 0.6),
    list("`q`", 0.2, "x"),
    list("`q`", c(0.2, 0.2), 0.1),
    list("`hom`", 0.2, hom = NA),
    list("`theta`", 0.2, hom = TRUE, theta = 1)
  ))
  errs("cllr", list(list("`same`", c(1, 0), 1), list("`diff`", 1, -1)))
  errs("lrpost", list(
    list("`lr`", 0, 0.5),
    list("`prior`", 2, 1),
    list("`prior`", 2, c(0.1, 0.2))
  ))
})

test_that("an empty set of ratios is refused as empty, not as non-finite", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(cllr(numeric(0), 1), "cllr: `same` must have at least one value.")
  e(cllr(1, numeric(0)), "cllr: `diff` must have at least one value.")
  e(cllrmin(numeric(0), 1), "cllrmin: `same` must have at least one value.")
  e(lrcal(1, numeric(0)), "lrcal: `diff` must have at least one value.")
  e(lrpost(numeric(0), 0.5), "lrpost: `lr` must have at least one value.")
  e(lrpost(2, numeric(0)), "lrpost: `prior` must have at least one value.")
  e(gtmp(numeric(0)), "gtmp: `p` must have at least one value.")
  # what is not numbers at all keeps its message
  m <- "cllr: `same` must be finite numbers with no missing values."
  e(cllr(NULL, 1), m)
  e(cllr("a", 1), m)
})
