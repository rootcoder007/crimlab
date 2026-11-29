# ncntst(): the tail probability derived by hand (only genotype cd reaches
# 1 / (2 pc pd), so p = 2 pc pd = 1 / LR), E[LR | Hd] = 1, and the
# simulation against the exact enumeration.

mk <- function() {
  list(
    mix = data.frame(locus = rep(c("L", "M"), c(4, 3)),
                     allele = c("a", "b", "c", "d", "p", "q", "r")),
    freq = data.frame(locus = rep(c("L", "M"), c(5, 4)),
                      allele = c("a", "b", "c", "d", "e", "p", "q", "r", "s"),
                      freq = c(0.1, 0.2, 0.05, 0.15, 0.5, 0.3, 0.1, 0.2, 0.4)),
    ref = data.frame(id = rep(c("V", "S"), each = 2), locus = c("L", "M"),
                     a1 = c("a", "p", "c", "q"), a2 = c("b", "p", "d", "r"))
  )
}

test_that("ncntst on one marker: p = 2 pc pd = 1 / LR", {
  d <- mk()
  r <- ncntst(d$mix[1:4, ], d$freq, d$ref, "S", "V")
  expect_equal(r$lr, 1 / (2 * 0.05 * 0.15), tolerance = 1e-12)
  expect_equal(r$lr, mixlr(c(a = 0.1, b = 0.2, c = 0.05, d = 0.15),
                           character(0), 0, c("c", "d"), 1)[["lr"]],
               tolerance = 1e-12)
  expect_equal(r$p, 0.015, tolerance = 1e-12)
  expect_equal(r$p, r$bound, tolerance = 1e-12)
  expect_equal(r$mean, 1, tolerance = 1e-12)
  expect_identical(r$mthd, "exact")
})

test_that("ncntst over two markers equals brute-force enumeration", {
  d <- mk()
  r <- ncntst(d$mix, d$freq, d$ref, "S", "V", xp = 0, xd = 1)
  # every genotype pair over the listed alleles, by mixlr-type counting
  lr1 <- function(g) {
    if (!all(g %in% c("a", "b", "c", "d"))) return(0)
    if (all(c("c", "d") %in% g)) 1 / (2 * 0.05 * 0.15) else 0
  }
  lr2 <- function(g) {
    if (!all(g %in% c("p", "q", "r"))) return(0)
    if (all(c("q", "r") %in% g)) 1 / (2 * 0.1 * 0.2) else 0
  }
  f1 <- c(a = 0.1, b = 0.2, c = 0.05, d = 0.15, e = 0.5)
  f2 <- c(p = 0.3, q = 0.1, r = 0.2, s = 0.4)
  tot <- 0
  for (i in names(f1)) for (j in names(f1)) for (k in names(f2)) {
    for (l in names(f2)) {
      v <- lr1(c(i, j)) * lr2(c(k, l))
      if (v >= r$lr * (1 - 1e-9)) tot <- tot + f1[[i]] * f1[[j]] * f2[[k]] *
          f2[[l]]
    }
  }
  expect_equal(r$p, tot, tolerance = 1e-12)
  expect_equal(r$lr, 1 / (2 * 0.05 * 0.15 * 2 * 0.1 * 0.2), tolerance = 1e-12)
  expect_equal(r$mean, 1, tolerance = 1e-12)
})

test_that("ncntst with unknowns under both: mean 1 and the bound holds", {
  d <- mk()
  r <- ncntst(d$mix, d$freq, d$ref, "S", "V", xp = 1, xd = 2)
  expect_equal(r$mean, 1, tolerance = 1e-12)
  expect_lte(r$p, r$bound + 1e-12)
})

test_that("ncntst simulates when asked and agrees with the exact p", {
  d <- mk()
  ex <- ncntst(d$mix, d$freq, d$ref, "S", "V", xp = 1, xd = 2)
  r <- ncntst(d$mix, d$freq, d$ref, "S", "V", xp = 1, xd = 2, emax = 1,
              nsim = 20000, seed = 5)
  expect_identical(r$mthd, "sim")
  expect_lt(abs(r$p - ex$p), 4 * sqrt(ex$p * (1 - ex$p) / 20000))
  expect_lte(r$lo, r$p)
  expect_lte(r$p, r$hi)
  r2 <- ncntst(d$mix, d$freq, d$ref, "S", "V", xp = 1, xd = 2, emax = 1,
               nsim = 20000, seed = 5)
  expect_identical(r, r2)
})

test_that("ncntst: an excluded person of interest and refusals", {
  d <- mk()
  ref <- rbind(d$ref, data.frame(id = "X", locus = c("L", "M"),
                                 a1 = c("e", "p"), a2 = c("e", "p")))
  r <- ncntst(d$mix, d$freq, ref, "X", "V")
  expect_identical(c(r$lr, r$p), c(0, 1))
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(ncntst(d$mix, d$freq, d$ref, "Z"), "`poi` names Z")
  e(ncntst(d$mix, d$freq, d$ref, c("S", "V")), "ncntst: `poi` must be one id.")
  e(ncntst(d$mix, d$freq, d$ref, "S", "V", xd = 0),
    "cannot be explained under hd")
})
