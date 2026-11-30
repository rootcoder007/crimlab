# The formulas of the bbxerr and betaw pages, from their definitions.

test_that("bbxerr: rates, Clopper-Pearson, LR and the Simel interval", {
  truth <- rep(c(TRUE, FALSE), c(60 + 25 + 15, 4 + 20 + 76))
  call <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
              c(60, 25, 15, 4, 20, 76))
  r <- bbxerr(truth, call)
  fpr <- 4 / (4 + 76)
  fnr <- 15 / (15 + 60)
  expect_equal(r$rate$est, c(fpr, fnr), tolerance = testthat_tolerance())
  cp <- function(x, n) c(qbeta(0.025, x, n - x + 1), qbeta(0.975, x + 1, n - x))
  expect_equal(c(r$rate$lo[1], r$rate$hi[1]), cp(4, 80), tolerance = 1e-12)
  expect_equal(r$rate$up[1], qbeta(0.95, 5, 76), tolerance = 1e-12)
  lp <- (1 - fnr) / fpr
  se <- sqrt(1 / 60 - 1 / 75 + 1 / 4 - 1 / 80)
  expect_equal(r$lr$est[1], lp, tolerance = 1e-12)
  expect_equal(r$lr$lo[1], exp(log(lp) - qnorm(0.975) * se),
               tolerance = 1e-10)
  i <- bbxerr(truth, call, inc = "error")
  expect_equal(i$rate$est, c((4 + 20) / 100, (15 + 25) / 100),
      tolerance = testthat_tolerance())
  k <- r$cat[r$cat$call == "inc", ]
  expect_equal(k$lr, (25 / 100) / (20 / 100), tolerance = testthat_tolerance())
})

test_that("betaw: matching proportions and their ratio of sums", {
  cnt <- data.frame(pop = rep(c("P1", "P2", "P3"), each = 2), locus = "L",
                    allele = c("a", "b"), n = c(50, 50, 90, 10, 30, 70))
  r <- betaw(cnt)
  n <- matrix(c(50, 50, 90, 10, 30, 70), 3, byrow = TRUE)
  p <- n / rowSums(n)
  mw <- rowSums(n * (n - 1)) / (rowSums(n) * (rowSums(n) - 1))
  mb <- 0
  for (i in 1:3) for (j in 1:3) if (i != j) mb <- mb + sum(p[i, ] * p[j, ])
  mb <- mb / 6
  expect_equal(r$pop$beta, (mw - mb) / (1 - mb), tolerance = 1e-14)
  expect_equal(r$betaw, mean((mw - mb) / (1 - mb)), tolerance = 1e-14)
  x <- rbind(a = c(0, 1, 2, 2), b = c(1, 1, 0, 2), c = c(2, 0, 1, 1))
  k <- betaw(dose = x)
  m <- function(j, h, l) (1 + (x[j, l] - 1) * (x[h, l] - 1)) / 2
  mbl <- vapply(1:4, function(l) {
    mean(c(m(1, 2, l), m(1, 3, l), m(2, 3, l)))
  }, 0)
  b12 <- sum(vapply(1:4, function(l) m(1, 2, l) - mbl[l], 0)) / sum(1 - mbl)
  expect_equal(k$beta["a", "b"], b12, tolerance = 1e-14)
  expect_equal(k$mb, mbl, tolerance = 1e-14)
})
