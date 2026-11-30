# gelbd(): the worked example of the fairness map (hand values as exact
# fractions), the delta-method rows written out from their definitions
# with lm() and solve(), sandwich's HC1 and cluster variances (stored in
# ref/gelbd.txt), and the refusals.

gy <- c(1, 0, 1, 1, 0, 1, 1, 1, 0, 1)
ga <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
gx <- data.frame(x1 = c(0, 0, 1, 1, 0, 1, 2, 2, 1, 2),
                 x2 = c(1, 0, 0, 1, 0, 0, 1, 1, 0, 1))

test_that("gelbd: the worked example (exact fractions)", {
  r <- gelbd(gy, ga, gx)
  expect_s3_class(r, "gelbd")
  expect_equal(r$gap$base, 0.2, tolerance = 1e-12)
  expect_equal(r$gap$full, -6 / 19, tolerance = 1e-12)
  expect_equal(r$gap$diff, 9.8 / 19, tolerance = 1e-12)
  expect_equal(unname(r$aux[1, ]), c(1.2, 0.2), tolerance = 1e-12)
  expect_equal(unname(r$coef), c(7, 7) / 19, tolerance = 1e-12)
  expect_identical(r$parts$block, c("x1", "x2"))
  expect_equal(r$parts$delta, c(8.4, 1.4) / 19, tolerance = 1e-12)
  expect_equal(sum(r$parts$share), 1, tolerance = 1e-12)
  expect_identical(r$base, "0")
  expect_identical(r$gap$group, "1")
  expect_identical(c(r$n, r$ndrop), c(10L, 0L))
  expect_output(print(r), "gelbd: 10 cases, base group 0, hc1")
})

test_that("gelbd: standard errors are the literal delta-method rows", {
  n <- 10
  Z <- cbind(1, ga)
  X <- cbind(Z, as.matrix(gx))
  e0 <- resid(lm(gy ~ ga))
  e <- resid(lm(gy ~ ga + gx$x1 + gx$x2))
  pb <- (Z * e0) %*% solve(crossprod(Z))
  pf <- (X * e) %*% solve(crossprod(X))
  cc <- n / (n - 4)
  gam <- coef(lm(gy ~ ga + gx$x1 + gx$x2))[3:4]
  G <- c(coef(lm(gx$x1 ~ ga))[2], coef(lm(gx$x2 ~ ga))[2])
  pz <- Z %*% solve(crossprod(Z))
  ps1 <- pz[, 2] * resid(lm(gx$x1 ~ ga)) * gam[1] + G[1] * pf[, 3]
  ps2 <- pz[, 2] * resid(lm(gx$x2 ~ ga)) * gam[2] + G[2] * pf[, 4]
  r <- gelbd(gy, ga, gx)
  expect_equal(r$gap$basese, sqrt(cc * sum(pb[, 2]^2)), tolerance = 1e-10)
  expect_equal(r$gap$fullse, sqrt(cc * sum(pf[, 2]^2)), tolerance = 1e-10)
  expect_equal(r$gap$se, sqrt(cc * sum((pb[, 2] - pf[, 2])^2)),
               tolerance = 1e-10)
  expect_equal(r$gap$se, sqrt(cc * sum((ps1 + ps2)^2)), tolerance = 1e-10)
  expect_equal(r$parts$se, sqrt(cc * c(sum(ps1^2), sum(ps2^2))),
               tolerance = 1e-10)
  z <- qnorm(0.975)
  expect_equal(r$parts$lo, r$parts$delta - z * r$parts$se,
      tolerance = testthat_tolerance())
  expect_equal(r$parts$p, 2 * pnorm(-abs(r$parts$delta / r$parts$se)),
      tolerance = testthat_tolerance())
})

test_that("gelbd: sandwich's HC1 and cluster variances", {
  set.seed(4)
  n <- 120
  g <- sample(c("u", "v", "w"), n, TRUE)
  a <- rnorm(n) + (g == "v")
  b <- rbinom(n, 1, 0.4 + 0.2 * (g == "w"))
  y <- 1 + 0.5 * a - b + 0.3 * (g == "v") + rnorm(n)
  cl <- rep(1:30, each = 4)
  # the HC1 and cluster HC1 errors of sandwich's vcovHC() and vcovCL() for
  # lm(y ~ g + a + b), stored in ref/gelbd.txt by dev/ref/gelbd.R
  s <- refget("gelbd")
  expect_equal(c(sum(y), sum(a), sum(b)), s$inp, tolerance = 1e-12,
               info = "inputs changed")
  r <- gelbd(y, g, data.frame(a, b))
  expect_equal(r$gap$fullse, s$hc1, tolerance = 1e-10)
  rc <- gelbd(y, g, data.frame(a, b), clus = cl)
  expect_equal(rc$gap$fullse, s$cl1, tolerance = 1e-10)
  expect_identical(rc$vce, "cluster")
})

test_that("gelbd: blocks, keep, weights, factors, three groups", {
  set.seed(2)
  n <- 90
  g <- factor(sample(c("b", "a", "c"), n, TRUE), levels = c("c", "a", "b"))
  k <- rnorm(n)
  a <- rnorm(n) + (g == "a")
  s <- sample(c("lo", "mid", "hi"), n, TRUE)
  t <- rnorm(n)
  w <- runif(n, 0.5, 2)
  y <- a + (s == "hi") + 0.5 * t + k + rnorm(n)
  r <- gelbd(y, g, data.frame(a, s, t), keep = k, w = w,
             blocks = list(one = c("a", "t"), two = "s"), base = "a")
  fb <- coef(lm(y ~ relevel(g, "a") + k, weights = w))[2:3]
  ff <- coef(lm(y ~ relevel(g, "a") + k + a + factor(s) + t,
                weights = w))[2:3]
  expect_identical(r$gap$group, c("c", "b"))
  expect_equal(r$gap$base, unname(fb), tolerance = 1e-10)
  expect_equal(r$gap$full, unname(ff), tolerance = 1e-10)
  expect_equal(r$gap$diff, unname(fb - ff), tolerance = 1e-10)
  ts <- tapply(r$parts$delta, r$parts$group, sum)
  expect_equal(unname(c(ts[c("c", "b")])),
               unname(fb - ff), tolerance = 1e-10)
  # block one alone: the change from adding a and t to y ~ g + k + s
  f1 <- coef(lm(y ~ relevel(g, "a") + k + factor(s), weights = w))[2:3]
  ff1 <- coef(lm(y ~ relevel(g, "a") + k + factor(s) + a + t,
                 weights = w))[2:3]
  # the part of a block is not the change from adding it last: the two
  # differ unless the blocks are uncorrelated given the groups
  expect_false(isTRUE(all.equal(r$parts$delta[r$parts$block == "one"],
                                unname(f1 - ff1))))
  expect_identical(colnames(r$aux), c("a", "slo", "smid", "t"))
})

test_that("gelbd: equal group means, no part; constant within groups", {
  z <- c(1, 2, 3, 4, 5, 5, 4, 3, 2, 1)
  r <- gelbd(gy, ga, data.frame(x1 = gx$x1, z = z))
  expect_equal(r$aux[1, "z"], 0, tolerance = 1e-12)
  expect_equal(r$parts$delta[r$parts$block == "z"], 0, tolerance = 1e-12)
  expect_error(gelbd(gy, ga, data.frame(x1 = gx$x1, z = 3 * ga)),
               "`z` is collinear")
})

test_that("gelbd: order of rows and labels, missing values, bootstrap", {
  o <- 10:1
  r1 <- gelbd(gy, ga, gx)
  r2 <- gelbd(gy[o], ga[o], gx[o, ])
  expect_equal(r1$parts, r2$parts, tolerance = 1e-12)
  r3 <- gelbd(gy, ifelse(ga == 1, "w", "m"), gx, base = "m")
  expect_equal(r3$parts$delta, r1$parts$delta, tolerance = 1e-12)
  yna <- c(gy, NA)
  expect_error(gelbd(yna, c(ga, 1), rbind(gx, gx[1, ])), "narm = TRUE")
  rn <- gelbd(yna, c(ga, 1), rbind(gx, gx[1, ]), narm = TRUE)
  expect_equal(rn$parts$delta, r1$parts$delta, tolerance = 1e-12)
  expect_identical(rn$ndrop, 1L)
  set.seed(9)
  n <- 80
  g <- rep(0:1, each = 40)
  a <- rnorm(n) + g
  y <- a + rnorm(n)
  b1 <- gelbd(y, g, a, nboot = 50, seed = 3)
  b2 <- gelbd(y, g, a, nboot = 50, seed = 3)
  expect_identical(b1, b2)
  expect_identical(b1$vce, "boot")
  expect_lt(b1$parts$lo, b1$parts$delta)
  expect_lt(b1$parts$delta, b1$parts$hi)
  expect_equal(b1$parts$delta, gelbd(y, g, a)$parts$delta,
      tolerance = testthat_tolerance())
})

test_that("gelbd: refusals", {
  expect_error(gelbd(gy, rep(1, 10), gx), "at least two groups")
  expect_error(gelbd(gy, ga, cbind(gx, x3 = gx$x1 * 2)),
               "column `x3` is collinear")
  expect_error(gelbd(gy, ga, gx, blocks = list(a = "x1")), "`x2` is in no")
  expect_error(gelbd(gy, ga, gx, blocks = list(a = "x1", b = c("x1", "x2"))),
               "more than one block")
  expect_error(gelbd(gy, ga, gx, base = "z"), "names no group")
  expect_error(gelbd(gy, ga, gx, level = 1), "between 0 and 1")
  expect_error(gelbd(gy, ga[-1], gx), "one value per row")
  expect_error(gelbd(gy, ga, gx, w = -gy), "0 or more")
  expect_error(gelbd(letters[1:10], ga, gx), "numeric")
})
