# The pedigree likelihood of the pedlr() help page, summed by hand.

test_that("pedlr() of a trio is the sum over the untyped of its help", {
  ped <- data.frame(id = c("F", "M", "C"), fid = c(NA, NA, "F"),
                    mid = c(NA, NA, "M"))
  geno <- data.frame(id = c("M", "C"), locus = "L", a1 = c("a", "a"),
                     a2 = c("b", "c"))
  freq <- data.frame(locus = "L", allele = c("a", "b", "c"),
                     freq = c(0.2, 0.3, 0.5))
  p <- c(a = 0.2, b = 0.3, c = 0.5)
  r <- 0.01
  M <- matrix(r / 2, 3, 3, dimnames = list(names(p), names(p)))
  diag(M) <- 1 - r
  tr <- function(u, w, x) (M[u, x] + M[w, x]) / 2
  # father untyped: sum over his two alleles; the child's phases
  l1 <- 0
  for (u in names(p)) for (w in names(p)) {
    pf <- p[u] * p[w]
    ch <- tr(u, w, "a") * tr("a", "b", "c") + tr(u, w, "c") * tr("a", "b", "a")
    l1 <- l1 + pf * ch
  }
  l1 <- l1 * 2 * p["a"] * p["b"]
  l2 <- 2 * p["a"] * p["b"] * 2 * p["a"] * p["c"]
  x <- pedlr(ped, geno, freq, mut = "equal", rate = r)
  expect_equal(x$locus$l1, log10(unname(l1)), tolerance = 1e-12)
  expect_equal(x$locus$l2, log10(unname(l2)), tolerance = 1e-12)
  expect_equal(x$lr, unname(l1 / l2), tolerance = 1e-12)
})
