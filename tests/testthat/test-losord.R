# losord(): Rabinowitz (1976), Psychometrika 41(3), Table 1.

R1 <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
            c(20, 60, 60, 60, 20))

# plain R from the paper's items 1-9
.los <- function(R) {
  q <- ncol(R)
  pr <- which(upper.tri(diag(q)), arr.ind = TRUE)
  pr <- pr[order(pr[, 2], pr[, 1]), , drop = FALSE]
  S <- apply(pr, 1, function(m) sort(R[, m[1]] + R[, m[2]]))
  D <- apply(pr, 1, function(m) {
    sort(abs(R[, m[1]] - R[, m[2]]), decreasing = TRUE)
  })
  list(Bc = apply(S + D, 2, cumsum), Sc = apply(S, 2, cumsum),
       Dc = apply(D, 2, cumsum))
}

test_that("losord reproduces the cumulative B of Table 1", {
  tb <- rbind(c(100, 90, 70), c(200, 150, 150), c(290, 230, 250),
              c(410, 370, 360), c(540, 500, 480))
  expect_equal(.los(R1)$Bc, tb, tolerance = testthat_tolerance())
  f <- losord(R1)
  expect_no_error(drw(plot(f)))
  expect_identical(f$row, 1L)
  expect_equal(f$bhat, tb[1, ], tolerance = testthat_tolerance())
  expect_equal(f$pairs, rbind(c(1, 2), c(1, 3), c(2, 3)),
      tolerance = testthat_tolerance())
  # pair (2, 3) most similar, then (1, 3), then (1, 2)
  expect_equal(f$rank[2, 3], 1, tolerance = testthat_tolerance())
  expect_equal(f$rank[1, 3], 2, tolerance = testthat_tolerance())
  expect_equal(f$rank[1, 2], 3, tolerance = testthat_tolerance())
  expect_equal(f$diss[1, 2], 100, tolerance = testthat_tolerance())
  expect_equal(diag(f$rank), rep(0, 3), tolerance = testthat_tolerance())
})

test_that("losord adequacy follows DISCRIM * DENSE^expo", {
  set.seed(4)
  R <- matrix(sample(1:9, 60 * 5, replace = TRUE), 60)
  f <- losord(R)
  B <- .los(R)$Bc
  P <- ncol(B)
  ad <- vapply(seq_along(f$adequ), function(g) {
    (length(unique(B[g, ])) - 1) / (P - 1) * ((60 - g) / 59)^3
  }, FUN.VALUE = 0)
  expect_equal(f$adequ, ad, tolerance = testthat_tolerance())
  g <- f$row
  expect_identical(g, which.max(ad))
  expect_equal(f$bhat, B[g, ], tolerance = testthat_tolerance())
  expect_equal(f$rho, stats::cor(.los(R)$Sc[g, ], .los(R)$Dc[g, ],
                                 method = "spearman"),
                                     tolerance = testthat_tolerance())
  # the stop rule: no increase over the last max(4, p/150) rows examined
  expect_gte(length(ad) - g, 4)
})

test_that("losord recovers the order of distances from ideal-point data", {
  set.seed(9)
  C <- cbind(c(0, 1, 3, 0, 2), c(0, 0, 1, 2, 3))
  V <- matrix(runif(2000 * 2, -1, 4), ncol = 2)
  R <- round(as.matrix(dist(rbind(C, V)))[-(1:5), 1:5] * 3)
  f <- losord(R)
  dc <- as.matrix(dist(C))
  expect_gt(stats::cor(f$diss[upper.tri(dc)], dc[upper.tri(dc)],
                       method = "spearman"), 0.95)
})

test_that("losord rev and refusals", {
  expect_equal(losord(100 - R1, rev = TRUE)$rank, losord(R1)$rank,
      tolerance = testthat_tolerance())
  expect_error(losord(R1[, 1:2]), "three columns")
  expect_error(losord(R1[1, , drop = FALSE]), "two rows")
  R2 <- R1
  R2[1, 1] <- NA
  expect_error(losord(R2), "finite")
})
