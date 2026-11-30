# HSM (2010) section 9.12: total and fatal-and-injury crashes at 13 sites.
hsm912 <- data.frame(nb = c(17, 6, 6, 17, 1, 5, 18, 12, 8, 4, 10, 10, 18),
                     xb = c(9, 3, 2, 6, 1, 2, 12, 3, 1, 3, 1, 3, 4),
                     na = c(3, 3, 3, 3, 2, 3, 10, 2, 1, 1, 6, 7, 1),
                     xa = c(3, 2, 2, 2, 1, 0, 3, 1, 1, 0, 2, 1, 1))

test_that("shfpr reproduces the HSM 9.12 sample problem", {
  r <- with(hsm912, shfpr(xb, nb, xa, na))
  expect_equal(round(sum(r$tab$d), 3), 1.247)
  expect_equal(round(r$dbar, 2), 0.10)
  expect_equal(r$tplus, 54, tolerance = testthat_tolerance())
  expect_equal(r$nstar, 13L, tolerance = testthat_tolerance())
  expect_false(r$sig)
  expect_equal(r$p, wilcox.test(r$tab$d, exact = TRUE)$p.value,
               tolerance = 1e-12)
})

test_that("shfpr exact law with ties matches enumeration", {
  d <- c(0.1, -0.1, 0.2, 0.3, 0.3, -0.05, 0)
  xb <- c(1, 2, 1, 1, 1, 2, 1)
  nb <- rep(10, 7)
  na <- rep(20, 7)
  xa <- (xb / 10 + d) * 20
  r <- shfpr(xb, nb, xa, na)
  expect_output(print(r))
  nz <- d != 0
  rk <- rank(abs(d[nz]))
  s <- as.matrix(expand.grid(rep(list(0:1), length(rk))))
  tt <- drop(s %*% rk)
  tp <- sum(rk[d[nz] > 0])
  p <- min(1, 2 * min(mean(tt >= tp - 1e-9), mean(tt <= tp + 1e-9)))
  expect_equal(r$tplus, tp, tolerance = testthat_tolerance())
  expect_equal(r$p, p, tolerance = 1e-12)
  expect_true(is.na(r$tab$rank[7]))
})

test_that("shfpr refusals", {
  expect_error(shfpr(1, 0, 1, 2), "both periods")
  expect_error(shfpr(3, 2, 1, 2), "exceed")
  expect_error(shfpr(1, 2, 1, 2), "every difference is zero")
  expect_error(shfpr(1:2, c(2, 2), 1, 2), "one value per value")
})
