# semilr(): full enumeration by hand of the drop-out/drop-in likelihoods,
# with and without coancestry, and mixlr() as the limit D = C = 0.

test_that("semilr: suspect ab, only a seen (LR 4.4413 by enumeration)", {
  alle <- data.frame(locus = "L", allele = "a")
  freq <- data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2))
  ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "b")
  r <- semilr(alle, freq, ref, hp = "S", nc = 1, d = 0.3, pc = 0.05)
  dd <- 0.3
  cc <- 0.05
  num <- dd * (1 - dd) * (1 - cc)
  # the unknown over a and the rest (b and unlisted alleles, 0.9)
  den <- 0.1^2 * (1 - dd^2) * (1 - cc) + 2 * 0.1 * 0.9 * (1 - dd) * dd *
    (1 - cc) + 0.9^2 * dd^2 * cc * 0.1
  expect_equal(r$locus$lp, num, tolerance = 1e-14)
  expect_equal(r$locus$ld, den, tolerance = 1e-14)
  expect_equal(round(c(num, den, r$lr), 4), c(0.1995, 0.0449, 4.4413))
})

test_that("semilr with coancestry follows the sampling formula", {
  alle <- data.frame(locus = "L", allele = "a")
  freq <- data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.3))
  ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "a")
  th <- 0.05
  dd <- 0.2
  cc <- 0.1
  r <- semilr(alle, freq, ref, hp = "S", nc = 1, d = dd, pc = cc, theta = th)
  pa <- (2 * th + (1 - th) * 0.1) / (1 + th)
  paa <- pa * (3 * th + (1 - th) * 0.1) / (1 + 2 * th)
  paq <- 2 * pa * ((1 - th) * 0.9) / (1 + 2 * th)
  pqq <- ((1 - th) * 0.9) / (1 + th) * (th + (1 - th) * 0.9) / (1 + 2 * th)
  expect_equal(paa + paq + pqq, 1, tolerance = 1e-14)
  den <- paa * (1 - dd^2) * (1 - cc) + paq * (1 - dd) * dd * (1 - cc) +
    pqq * dd^2 * cc * 0.1
  expect_equal(r$locus$ld, den, tolerance = 1e-14)
  expect_equal(r$locus$lp, (1 - dd^2) * (1 - cc), tolerance = 1e-14)
})

test_that("semilr with no drop-out or drop-in is mixlr", {
  alle <- data.frame(locus = "L", allele = c("a", "b", "c", "d"))
  freq <- data.frame(locus = "L", allele = c("a", "b", "c", "d", "e"),
                     freq = c(0.1, 0.2, 0.05, 0.15, 0.3))
  ref <- data.frame(id = c("V", "S"), locus = "L", a1 = c("a", "c"),
                    a2 = c("b", "d"))
  r <- semilr(alle, freq, ref, hp = c("V", "S"), nc = 2, hd = "V", d = 0,
            pc = 0)
  m <- mixlr(c(a = 0.1, b = 0.2, c = 0.05, d = 0.15), character(0), 0,
             c("c", "d"), 1)
  expect_equal(r$lr, m[["lr"]], tolerance = 1e-12)
  r3 <- semilr(alle, freq, ref, hp = c("V", "S"), nc = 3, hd = "V", d = 0,
             pc = 0)
  m3 <- mixlr(c(a = 0.1, b = 0.2, c = 0.05, d = 0.15), character(0), 1,
              c("c", "d"), 2)
  expect_equal(r3$lr, m3[["lr"]], tolerance = 1e-12)
})

test_that("semilr multiplies markers and counts a marker with nothing seen", {
  alle <- data.frame(locus = "L", allele = "a")
  freq <- data.frame(locus = c("L", "L", "M"), allele = c("a", "b", "x"),
                     freq = c(0.1, 0.2, 0.4))
  ref <- data.frame(id = "S", locus = c("L", "M"), a1 = c("a", "x"),
                    a2 = c("b", "x"))
  r <- semilr(alle, freq, ref, hp = "S", nc = 1, d = 0.3, pc = 0.05)
  # marker M: S drops both copies; an unknown drops every copy too
  lpm <- 0.3^2 * 0.95
  ldm <- 0.3^2 * 0.95
  expect_equal(r$locus$lp[2], lpm, tolerance = 1e-14)
  expect_equal(r$locus$ld[2], ldm, tolerance = 1e-14)
  expect_equal(r$log10lr, sum(r$locus$log10lr),
      tolerance = testthat_tolerance())
})

test_that("semilr refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  alle <- data.frame(locus = "L", allele = "z")
  freq <- data.frame(locus = "L", allele = "a", freq = 0.1)
  ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "a")
  e(semilr(alle, freq, ref, "S", 1), "semilr: allele z at marker L is not in")
  e(semilr(alle[0, ], freq, ref, "S", 1, d = 1),
    "semilr: `d` must be below 1.")
  e(semilr(alle[0, ], freq, ref, "S", 0),
    "semilr: `nc` must be between 1 and 5.")
  ref2 <- rbind(ref, data.frame(id = "T", locus = "L", a1 = "a", a2 = "a"))
  e(semilr(alle[0, ], freq, ref2, c("S", "T"), 1), "`nc` must be at least")
  e(semilr(data.frame(locus = "K", allele = "a"), freq, ref, "S", 1),
    "semilr: marker K of `alle` is not in `freq`.")
})
