# snpkin(): Weir-Goudet allele matching and KING-robust kinship.

# reference implementations by loops, from the definitions
wgref <- function(g) {
  n <- nrow(g)
  mb <- vapply(seq_len(ncol(g)), function(l) {
    x <- g[, l]
    ok <- which(!is.na(x))
    v <- NULL
    for (i in ok) for (j in ok) if (i != j) v <- c(v, (1 + (x[i] - 1) *
                                                         (x[j] - 1)) / 2)
    mean(v)
  }, 0)
  k <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    l <- which(!is.na(g[i, ]) & !is.na(g[j, ]) & mb < 1)
    m <- (1 + (g[i, l] - 1) * (g[j, l] - 1)) / 2
    k[i, j] <- sum(m - mb[l]) / sum(1 - mb[l])
  }
  k
}
kgref <- function(g, i, j) {
  l <- !is.na(g[i, ]) & !is.na(g[j, ])
  x <- g[i, l]
  y <- g[j, l]
  hh <- sum(x == 1 & y == 1)
  op <- sum((x == 0 & y == 2) | (x == 2 & y == 0))
  ni <- sum(x == 1)
  nj <- sum(y == 1)
  if (ni > nj) {
    tmp <- ni
    ni <- nj
    nj <- tmp
  }
  (hh - 2 * op) / (2 * ni) + 0.5 - (ni + nj) / (4 * ni)
}

g0 <- rbind(a = c(0, 1, 2, 1, 1), b = c(1, 1, 2, 0, NA), c = c(2, 1, 0, 1, 1),
            d = c(1, 0, 1, 1, 2))

test_that("snpkin wg equals the definition on a small set", {
  r <- snpkin(g0)
  expect_equal(unname(r$kin), wgref(g0), tolerance = 1e-14)
  expect_identical(rownames(r$kin), c("a", "b", "c", "d"))
  expect_equal(nrow(r$pairs), 6, tolerance = testthat_tolerance())
  expect_equal(r$pairs$nsnp[r$pairs$id1 == "a" & r$pairs$id2 == "b"], 4,
      tolerance = testthat_tolerance())
  expect_equal(r$pairs$kin, r$kin[upper.tri(r$kin)][c(1, 2, 4, 3, 5, 6)],
      tolerance = testthat_tolerance())
})

test_that("snpkin king equals the definition", {
  r <- snpkin(g0, "king")
  for (i in 1:3) for (j in (i + 1):4) {
    expect_equal(r$kin[i, j], kgref(g0, i, j), tolerance = 1e-14)
    expect_equal(r$kin[j, i], r$kin[i, j], tolerance = 1e-14)
  }
  expect_equal(unname(diag(r$kin)), rep(0.5, 4),
      tolerance = testthat_tolerance())
})

test_that("snpkin separates sibs, twins and unrelated on simulated data", {
  set.seed(11)
  L <- 4000
  p <- runif(L, 0.2, 0.8)
  h1 <- rbind(rbinom(L, 1, p), rbinom(L, 1, p))
  h2 <- rbind(rbinom(L, 1, p), rbinom(L, 1, p))
  kid <- function() {
    h1[cbind(sample(2, L, TRUE), seq_len(L))] +
      h2[cbind(sample(2, L, TRUE), seq_len(L))]
  }
  s1 <- kid()
  g <- rbind(s1, kid(), s1, t(replicate(20, rbinom(L, 2, p))))
  k <- snpkin(g, "king")$kin
  expect_equal(k[1, 3], 0.5, tolerance = 1e-12)
  expect_lt(abs(k[1, 2] - 0.25), 0.05)
  expect_lt(abs(k[4, 5]), 0.05)
  w <- snpkin(g)$kin
  expect_gt(w[1, 2], w[4, 5] + 0.15)
})

test_that("snpkin edge cases and refusals", {
  g <- rbind(c(1, 1), c(1, 1))
  expect_true(all(is.nan(snpkin(g, "king")$kin[1, 2]) |
                    snpkin(g, "king")$kin[1, 2] == 0.5))
  expect_error(snpkin(rbind(c(0, 0), c(0, 0))), "varies")
  expect_error(snpkin(rbind(c(0, 3), c(1, 1))), "doses")
  expect_error(snpkin(matrix(1, 1, 3)), "two or more")
  expect_error(snpkin(letters), "matrix")
  expect_equal(snpkin(as.data.frame(g0))$kin, snpkin(g0)$kin,
               ignore_attr = TRUE)
})
