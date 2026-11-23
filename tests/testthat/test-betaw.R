# betaw(): the allele-matching estimators written out by loops over pairs
# of alleles and of individuals.

test_that("betaw gives beta_i and beta_W for two populations", {
  cnt <- data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
                    allele = c("a", "b", "a", "b"), n = c(50, 50, 90, 10))
  r <- betaw(cnt)
  m1 <- (50 * 49 + 50 * 49) / (100 * 99)
  m2 <- (90 * 89 + 10 * 9) / (100 * 99)
  mb <- 0.5 * 0.9 + 0.5 * 0.1
  b <- (c(m1, m2) - mb) / (1 - mb)
  expect_equal(r$pop$beta, b, tolerance = 1e-14)
  expect_equal(round(c(m1, m2, mb, b, mean(b)), 4),
               c(0.4949, 0.8182, 0.5, -0.0101, 0.6364, 0.3131))
  expect_equal(r$betaw, mean(b), tolerance = 1e-14)
})

test_that("betaw sums numerators and denominators over loci", {
  cnt <- data.frame(
    pop = c("A", "A", "B", "B", "C", "C", "A", "A", "B", "B", "B"),
    locus = rep(c("L1", "L2"), c(6, 5)),
    allele = c(1, 2, 1, 2, 1, 2, 7, 8, 7, 8, 9),
    n = c(30, 10, 12, 28, 20, 20, 5, 15, 6, 6, 8)
  )
  r <- betaw(cnt)
  mw <- function(x) sum(x * (x - 1)) / (sum(x) * (sum(x) - 1))
  p <- list(A = c(30, 10) / 40, B = c(12, 28) / 40, C = c(20, 20) / 40)
  mb1 <- mean(c(sum(p$A * p$B), sum(p$A * p$C), sum(p$B * p$C)))
  q <- list(A = c(5, 15, 0) / 20, B = c(6, 6, 8) / 20)
  mb2 <- sum(q$A * q$B)
  ba <- (mw(c(30, 10)) - mb1 + mw(c(5, 15)) - mb2) / (2 - mb1 - mb2)
  bc <- (mw(c(20, 20)) - mb1) / (1 - mb1)
  expect_equal(r$pop$beta[c(1, 3)], c(ba, bc), tolerance = 1e-14)
  expect_equal(r$locus$mb, c(mb1, mb2), tolerance = 1e-14)
})

test_that("betaw kinship from dosages by a loop over pairs", {
  x <- rbind(i1 = c(0, 1, 2, 1, 0), i2 = c(0, 1, 2, 2, 0),
             i3 = c(2, 1, 0, 0, 1), i4 = c(1, 1, 1, 0, 2))
  r <- betaw(dose = x)
  n <- 4
  mjj <- function(j, k) (1 + (x[j, ] - 1) * (x[k, ] - 1)) / 2
  ps <- utils::combn(n, 2)
  mb <- rowMeans(apply(ps, 2, function(p) mjj(p[1], p[2])))
  want <- (sum(mjj(1, 2)) - sum(mb)) / sum(1 - mb)
  expect_equal(r$beta["i1", "i2"], want, tolerance = 1e-14)
  expect_equal(r$beta["i2", "i1"], want, tolerance = 1e-14)
  expect_equal(r$mb, mb, tolerance = 1e-14)
  expect_true(all(is.na(diag(r$beta))))
  # relative to the average pair: the mean off-diagonal is 0
  expect_equal(mean(r$beta[upper.tri(r$beta)]), 0, tolerance = 1e-14)
})

test_that("betaw refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(betaw(), "betaw: give exactly one of `cnt` and `dose`.")
  e(betaw(data.frame(pop = "A", locus = "L", allele = "a", n = 2)),
    "two populations or more")
  e(betaw(data.frame(pop = c("A", "B"), locus = "L", allele = "a",
                     n = c(1, 3))), "fewer than two alleles at marker L")
  e(betaw(dose = matrix(c(0, 3), 2)), "betaw: `dose` must hold 0, 1 or 2.")
  e(betaw(dose = matrix(c(0, NA, 1, 1), 2)), "missing dosages")
  expect_identical(betaw(dose = matrix(c(0, NA, 1, 1), 2),
                         narm = TRUE)$nsnp, 1L)
})
