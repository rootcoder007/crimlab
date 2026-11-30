# The shared readers of R/frau.R (profiles, frequency tables, mixtures):
# what they return and the refusals they name.

fq <- data.frame(locus = c("D1", "D1", "D2"), allele = c("10", "11", "7"),
                 freq = c(0.4, 0.3, 0.5))

test_that("labels, frequency tables and their refusals", {
  expect_identical(.frlab(factor(c("a", "b")), "x", "f"), c("a", "b"))
  expect_error(.frlab(c("a", NA), "x", "f"), "labels with no missing")
  f <- .frfq(fq, "f")
  expect_identical(names(f), c("D1", "D2"))
  expect_identical(f$D1, c(`10` = 0.4, `11` = 0.3))
  expect_error(.frfq(transform(fq, freq = 2), "f"), "above 0 and at most 1")
  expect_error(.frfq(fq[0, ], "f"), "at least one row")
  expect_error(.frfq(rbind(fq, fq[1, ]), "f"), "an allele twice")
  expect_error(.frfq(transform(fq, freq = c(0.6, 0.6, 0.5)), "f"),
               "sums above 1 at marker D1")
})

test_that("profiles, ids, genotypes and mixtures", {
  ref <- data.frame(id = c("s", "s", "v"), locus = c("D1", "D2", "D1"),
                    a1 = c("10", "7", "11"), a2 = c("11", "7", "11"))
  r <- .frref(ref, "f")
  expect_identical(r$s$D1, c("10", "11"))
  expect_identical(.frref(NULL, "f"), list())
  expect_error(.frref(rbind(ref, ref[1, ]), "f"), "two genotypes at one")
  expect_identical(.frids(c("s", "v"), r, "ids", "f"), c("s", "v"))
  expect_identical(.frids(NULL, r, "ids", "f"), character(0))
  expect_error(.frids("z", r, "ids", "f"), "names z, not a profile")
  expect_error(.frids(c("s", "s"), r, "ids", "f"), "names a profile twice")
  expect_identical(.frgt(r, "s", "D2", "f"), c("7", "7"))
  expect_error(.frgt(r, "v", "D2", "f"), "profile v has no genotype at")
  mx <- data.frame(locus = c("D1", "D1"), allele = c("10", "11"))
  expect_identical(.frmix(mx, fq, "f")$e$D1, c("10", "11"))
  expect_error(.frmix(mx[0, ], fq, "f"), "at least one allele")
})
