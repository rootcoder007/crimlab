# patidx(mu =): Buckleton, Bright and Taylor (2016), ch. 11, pp. 386-390.

test_that("patidx mu gives the book's trio formula (father lacks AP)", {
  # mother AM AM, father A1 A2, child AM AP: PI ~ (mu(A1->AP) +
  # mu(A2->AP)) / (2 p_AP), mu(x->y) = mu s_k / 2 (p. 390)
  r <- patidx(child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2),
              mother = c(12, 12), mu = 0.002)
  expect_equal(r$locus$idx, (0.002 * 0.9 / 2 + 0) / (2 * 0.2),
      tolerance = testthat_tolerance())
  r2 <- patidx(child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2),
               mother = c(12, 12), mu = 0.002, steps = c(0.9, 0.08))
  expect_equal(r2$locus$idx,
               (0.002 * 0.9 / 2 + 0.002 * 0.08 / 2) / (2 * 0.2),
                   tolerance = testthat_tolerance())
})

test_that("patidx mu gives the book's ambiguous case (after Dawid et al.)", {
  # mother ab, child ac, father aa: (muM(a->c) + muM(b->c) + muP(a->c)) / p_c
  st <- c(0.9, 0.1)
  r <- patidx(child = c(10, 12), father = c(10, 10), freq = c(0.15, 0.05),
              mother = c(10, 11), mu = 0.002, mum = 0.001, steps = st)
  want <- (0.001 * st[2] / 2 + 0.001 * st[1] / 2 + 0.002 * st[2] / 2) / 0.05
  expect_equal(r$locus$idx, want, tolerance = testthat_tolerance())
})

test_that("patidx mu leaves consistent loci and refuses what it cannot do", {
  ch <- rbind(a = c(12, 14), b = c(8, 9))
  fa <- rbind(a = c(14, 15), b = c(7, 11))
  mo <- rbind(a = c(12, 12), b = c(9, 9))
  fr <- rbind(a = c(0.1, 0.2), b = c(0.3, 0.25))
  p0 <- patidx(ch, fa, fr, mo)
  p1 <- patidx(ch, fa, fr, mo, mu = c(0.001, 0.003))
  expect_equal(p1$locus$idx[1], p0$locus$idx[1],
      tolerance = testthat_tolerance())
  expect_identical(p0$locus$idx[2], 0)
  # paternal 8 from the father's 7 by one step, rate 0.003
  expect_equal(p1$locus$idx[2], (0.003 * 0.9 / 2) / (2 * 0.3),
      tolerance = testthat_tolerance())
  expect_equal(p1$log10idx, sum(log10(p1$locus$idx)),
      tolerance = testthat_tolerance())
  expect_error(patidx(c(12, 14), c(15, 16), c(0.1, 0.2), mu = 0.002),
               "mother")
  expect_error(patidx(c(12, 14), c(15, 16), c(0.1, 0.2), c(12, 12),
                      theta = 0.01, mu = 0.002), "theta")
  expect_error(patidx(c("A", "B"), c("C", "D"), c(0.1, 0.2), c("A", "A"),
                      mu = 0.002), "repeat numbers")
})
