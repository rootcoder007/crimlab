# dviscr(): each pair's index against kinidx() and the handbook's sibling
# row (Table 12.3: uv with uv, p .1 and .2, 8.375).

test_that("dviscr gives kinidx's index for each relationship", {
  freq <- data.frame(locus = "L", allele = c("u", "v", "w"),
                     freq = c(0.1, 0.2, 0.7))
  rem <- data.frame(id = "R", locus = "L", a1 = "u", a2 = "v")
  for (rl in c("parent", "sibling", "half", "cousin")) {
    refs <- data.frame(id = "F", locus = "L", a1 = "u", a2 = "v")
    r <- dviscr(rem, refs, freq, rl)
    want <- kinidx(c("u", "v"), c("u", "v"), c(0.1, 0.2), rl)
    expect_equal(r$log10lr, want$log10idx, tolerance = 1e-12)
  }
  r <- dviscr(rem, data.frame(id = "F", locus = "L", a1 = "u", a2 = "v"),
             freq, "sibling")
  expect_equal(r$lr, 8.375, tolerance = 1e-12)
  r <- dviscr(rem, data.frame(id = "F", locus = "L", a1 = "u", a2 = "v"),
             freq, "self")
  expect_equal(r$lr, 1 / (2 * 0.1 * 0.2), tolerance = 1e-12)
})

test_that("dviscr index by hand for shared alleles and homozygotes", {
  freq <- data.frame(locus = "L", allele = c("u", "v", "w"),
                     freq = c(0.1, 0.2, 0.7))
  rem <- data.frame(id = "R", locus = "L", a1 = "u", a2 = "u")
  refs <- data.frame(id = "F", locus = "L", a1 = "u", a2 = "w")
  # parent uw, remains uu: (1/2)(p_u / p_u^2) = 1 / (2 p_u)
  expect_equal(dviscr(rem, refs, freq, "parent")$lr, 5, tolerance = 1e-12)
  # half sibling: 1/2 + 1/2 * 5
  expect_equal(dviscr(rem, refs, freq, "half")$lr, 3, tolerance = 1e-12)
  rem2 <- data.frame(id = "R", locus = "L", a1 = "v", a2 = "w")
  expect_identical(dviscr(rem2, data.frame(id = "F", locus = "L", a1 = "u",
                                          a2 = "u"), freq, "parent")$lr, 0)
})

test_that("dviscr screens every pair over shared markers and ranks them", {
  freq <- data.frame(locus = rep(c("L", "M"), each = 3),
                     allele = c("a", "b", "c", "x", "y", "z"),
                     freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
  rem <- data.frame(id = c("R1", "R1", "R2"), locus = c("L", "M", "L"),
                    a1 = c("a", "x", "b"), a2 = c("b", "y", "c"))
  refs <- data.frame(id = rep(c("F1", "F2"), each = 2), locus = c("L", "M"),
                     a1 = c("a", "x", "c", "y"), a2 = c("c", "x", "c", "z"))
  r <- dviscr(rem, refs, freq, rel = c(F1 = "parent", F2 = "sibling"))
  expect_identical(nrow(r), 4L)
  expect_true(all(diff(r$log10lr) <= 0))
  i <- r$rem == "R2" & r$ref == "F1"
  expect_identical(r$nloc[i], 1)
  want <- kinidx(rbind(L = c("a", "c"), M = c("x", "x")),
                 rbind(L = c("a", "b"), M = c("x", "y")),
                 rbind(L = c(0.1, 0.6), M = c(0.2, 0.2)), "parent")
  j <- r$rem == "R1" & r$ref == "F1"
  expect_equal(r$log10lr[j], want$log10idx, tolerance = 1e-12)
  expect_equal(r$nfp, pmin(4, 4 / r$lr), tolerance = testthat_tolerance())
})

test_that("dviscr refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  freq <- data.frame(locus = "L", allele = "u", freq = 0.1)
  p <- data.frame(id = "R", locus = "L", a1 = "u", a2 = "q")
  e(dviscr(p, p, freq, "self"), "an allele of `rem` at marker L is not")
  e(dviscr(p, p, freq, "aunt"), "dviscr: `rel` must be among")
  e(dviscr(p, p, freq, c(X = "self")), "relationship of every reference")
})

test_that("dviscr(): nfp is min(N, N / KI), N when the index is below 1", {
  fr <- data.frame(locus = rep(c("A", "B"), each = 3),
                   allele = rep(c("1", "2", "3"), 2),
                   freq = c(0.2, 0.3, 0.5, 0.1, 0.6, 0.3))
  rem <- data.frame(id = "r", locus = c("A", "B"), a1 = c("1", "2"),
                    a2 = c("2", "2"))
  ref <- data.frame(id = "f", locus = c("A", "B"), a1 = c("1", "2"),
                    a2 = c("3", "3"))
  r <- dviscr(rem, ref, fr, rel = "sibling")
  # by hand: KI = (1/4 + 0.15 / 0.12 / 2) (1/4 + 0.3 / 0.36 / 2) = 0.5833
  ki <- (1 / 4 + 0.5 * 0.15 / 0.12) * (1 / 4 + 0.5 * 0.3 / 0.36)
  expect_equal(r$lr, ki, tolerance = 1e-12)
  expect_lt(r$lr, 1)
  expect_identical(r$nfp, 1)
})
