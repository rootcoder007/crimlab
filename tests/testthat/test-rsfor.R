# rsfor(): random survival forests; log-rank, Nelson-Aalen and Harrell's
# concordance against hand computations and survival.

test_that("the log-rank statistic matches its definition and survdiff", {
  t <- c(2, 3, 3, 5, 7, 8, 9, 12)
  d <- c(1, 1, 0, 1, 1, 0, 1, 1)
  g <- c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
  u <- v <- 0
  for (s in sort(unique(t[d == 1]))) {
    Y <- sum(t >= s)
    YL <- sum(t >= s & g)
    dt <- sum(t == s & d == 1)
    dL <- sum(t == s & d == 1 & g)
    u <- u + dL - YL * dt / Y
    if (Y > 1) v <- v + YL / Y * (1 - YL / Y) * (Y - dt) / (Y - 1) * dt
  }
  expect_equal(.rslr(t, d, g), u / sqrt(v))
  skip_if_not_installed("survival")
  sd <- survival::survdiff(survival::Surv(t, d) ~ g)
  expect_equal(.rslr(t, d, g)^2, sd$chisq, tolerance = 1e-10)
})

test_that("leaves hold the Nelson-Aalen hazard", {
  t <- c(1, 2, 2, 4, 5)
  d <- c(1, 1, 1, 0, 1)
  h <- .rsna(t, d, c(0.5, 1, 2, 3, 5))
  expect_equal(h, c(0, 1 / 5, 1 / 5 + 2 / 4, 1 / 5 + 2 / 4, 0.7 + 1))
})

test_that("Harrell's concordance counts usable pairs", {
  t <- c(1, 2, 3, 4)
  d <- c(1, 0, 1, 1)
  m <- c(4, 3, 3, 1)
  # usable: (1,2) (1,3) (1,4) (3,4): concordant 1, 1, 1, 1
  expect_equal(.rscon(t, d, m), 1)
  expect_equal(.rscon(t, d, c(1, 1, 1, 1)), 0.5)
})

test_that("a forest of root leaves is the hazard of the bootstrap samples", {
  set.seed(18)
  x <- cbind(a = runif(40))
  t <- rexp(40)
  d <- rbinom(40, 1, 0.8)
  f <- rsfor(t, d, x, ntree = 2, minnode = 40, seed = 5,
             newx = cbind(a = 0.5))
  set.seed(5)
  s1 <- sample.int(40, 40, replace = TRUE)
  s2 <- sample.int(40, 40, replace = TRUE)
  g <- sort(unique(t[d == 1]))
  h <- (.rsna(t[s1], d[s1], g) + .rsna(t[s2], d[s2], g)) / 2
  expect_equal(drop(f$pchf), h)
  expect_equal(f$times, g)
  expect_equal(f$pmort, sum(h))
})

test_that("rsfor ranks risk and refuses impossible input", {
  set.seed(19)
  x <- cbind(a = runif(150), z = runif(150))
  t0 <- rexp(150, exp(2 * x[, 1]))
  cn <- rexp(150, 0.3)
  f <- rsfor(pmin(t0, cn), as.numeric(t0 <= cn), x, ntree = 20,
             imp = TRUE)
  expect_gt(f$cindex, 0.6)
  expect_gt(f$imp[["a"]], f$imp[["z"]])
  expect_equal(f$surv, exp(-f$chf))
  expect_error(rsfor(1:3, c(0, 0, 0), cbind(1:3)), "no event")
  expect_error(rsfor(c(1, -1, 2), c(1, 1, 1), cbind(1:3)), "positive")
  expect_output(print(f), "Random survival forest")
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(plot(f), f)
})
