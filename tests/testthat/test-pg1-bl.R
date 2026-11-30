# The formulas of the blfeat, blkprm, blproj, bnet and bufas pages, from
# their definitions.

test_that("blfeat: r_l over the overlap, D at the best shift, SAM", {
  set.seed(1)
  a <- cumsum(rnorm(40))
  b <- c(a[4:40], rnorm(3)) + rnorm(40, 0, 0.1)
  r <- blfeat(a, b, maxlag = 6)
  rl <- function(l) {
    i <- seq_along(a)
    j <- i - l
    ok <- j >= 1 & j <= length(b)
    cor(a[i[ok]], b[j[ok]])
  }
  cc <- vapply(-6:6, rl, 0)
  expect_equal(r$prof$ccf, cc, tolerance = 1e-12)
  l <- (-6:6)[which.max(cc)]
  expect_equal(r$lag, l, tolerance = testthat_tolerance())
  i <- seq_along(a)
  ok <- (i - l) >= 1 & (i - l) <= 40
  expect_equal(r$d, sqrt(mean((a[ok] - b[i[ok] - l])^2)), tolerance = 1e-12)
  m <- matrix(c(0.1, 0.9, 0.2, 0.3, 0.1, 0.8, 0.7, 0.2, 0.1), 3)
  s <- blfeat(scr = m)
  sa <- vapply(0:2, function(k) {
    mean(vapply(1:3, function(i) m[i, ((i - 1 + k) %% 3) + 1], 0))
  }, 0)
  expect_equal(unname(s$sa), sa, tolerance = 1e-15)
  expect_equal(s$sam, max(sa), tolerance = testthat_tolerance())
})

test_that("blkprm: exact p over all within-block arrangements", {
  d <- data.frame(y = c(3, 5, 2, 8, 6, 9), t = c(0, 1, 0, 1, 1, 0),
                  b = c(1, 1, 2, 2, 2, 2))
  r <- blkprm(d, "y", "t", "b", exact = TRUE)
  st <- function(z) mean(d$y[z == 1]) - mean(d$y[z == 0])
  arr <- list()
  for (i in combn(2, 1, simplify = FALSE)) {
    for (j in combn(4, 2, simplify = FALSE)) {
      z <- numeric(6)
      z[i] <- 1
      z[2 + j] <- 1
      arr[[length(arr) + 1]] <- z
    }
  }
  tt <- vapply(arr, st, 0)
  t0 <- st(d$t)
  expect_equal(r$est, t0, tolerance = 1e-14)
  expect_equal(r$nperm, 12, tolerance = testthat_tolerance())
  expect_equal(r$p, mean(abs(tt) >= abs(t0) - 1e-9), tolerance = 1e-14)
  rs <- blkprm(d, "y", "t", "b", stat = "strat", exact = TRUE)
  ts <- sum(c(2, 4) / 6 * c(5 - 3, mean(c(8, 6)) - mean(c(2, 9))))
  expect_equal(rs$est, ts, tolerance = 1e-14)
})

test_that("blproj: least squares of the AIPW scores with HC3", {
  set.seed(2)
  n <- 50
  x <- rnorm(n)
  d <- rbinom(n, 1, 0.5)
  y <- 1 + d * (1 + x) + rnorm(n)
  m1 <- 2 + x
  m0 <- rep(1, n)
  ps <- rep(0.5, n)
  g <- m1 - m0 + d * (y - m1) / ps - (1 - d) * (y - m0) / (1 - ps)
  a <- cbind(1, x)
  b <- solve(crossprod(a), crossprod(a, g))
  u <- drop(g - a %*% b)
  h <- rowSums((a %*% solve(crossprod(a))) * a)
  bi <- solve(crossprod(a))
  v <- bi %*% crossprod(a * (u / (1 - h))) %*% bi
  r <- blproj(data.frame(x = x), y, d, m1, m0, ps)
  expect_equal(r$coef$est, drop(b), tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_equal(r$coef$se, sqrt(diag(v)), tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_equal(r$coef$p, 2 * pt(-abs(drop(b) / sqrt(diag(v))), n - 2),
               tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("bnet: the cab example by enumeration", {
  st <- c("white", "blue")
  cab <- c(white = 0.62, blue = 0.38)
  wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2), list(witness = st, cab = st))
  r <- bnet(list(cab = cab, witness = wit), ev = c(witness = "blue"))
  pe <- 0.62 * 0.2 + 0.38 * 0.7
  expect_equal(r$pev, pe, tolerance = 1e-15)
  expect_equal(unname(r$marg$cab["blue"]), 0.38 * 0.7 / pe,
               tolerance = 1e-15)
})

test_that("bufas: treated, comparison, excluded by the distances", {
  p <- cbind(c(0, 100, 900, 2000, 2100), c(0, 0, 0, 0, 0))
  site <- cbind(0, 0)
  comp <- cbind(2000, 0)
  r <- bufas(p, site = site, comp = comp, r = 150, buf = 1000)
  ds <- abs(p[, 1])
  dc <- abs(p[, 1] - 2000)
  g0 <- ifelse(dc <= 150 & ds > 1000, "comparison", "excluded")
  g <- ifelse(ds <= 150, "treated", g0)
  expect_equal(as.character(r$pts$grp), g, tolerance = testthat_tolerance())
  expect_equal(r$pts$dsite, ds, tolerance = testthat_tolerance())
})
