# rsfor(): random survival forests; log-rank, Nelson-Aalen and Harrell's
# concordance against hand computations and survival.

# the log-rank statistic, Nelson-Aalen hazard and concordance in plain R:
# independent references for the core's
.tlr <- function(t, d, g) {
  o <- order(t)
  t <- t[o]
  d <- d[o]
  g <- g[o]
  m <- length(t)
  first <- !duplicated(t)
  # at risk at each distinct time: rows with time >= t
  Y <- (m:1)[first]
  YL <- rev(cumsum(rev(g)))[first]
  dt <- rowsum(d, t)[, 1L]
  dL <- rowsum(d * g, t)[, 1L]
  e <- dt > 0
  Y <- Y[e]
  YL <- YL[e]
  dt <- dt[e]
  dL <- dL[e]
  r <- YL / Y
  v <- ifelse(Y > 1, r * (1 - r) * (Y - dt) / (Y - 1) * dt, 0)
  V <- sum(v)
  if (V <= 0) {
    return(0)
  }
  sum(dL - YL * dt / Y) / sqrt(V)
}

.tna <- function(t, d, grid) {
  ev <- sort(unique(t[d == 1]))
  if (!length(ev)) {
    return(numeric(length(grid)))
  }
  h <- vapply(ev, function(s) sum(d[t == s]) / sum(t >= s), 0)
  c(0, cumsum(h))[findInterval(grid, ev) + 1L]
}

.tcon <- function(t, d, m) {
  ok <- is.finite(m)
  t <- t[ok]
  d <- d[ok]
  m <- m[ok]
  num <- den <- 0
  for (i in which(d == 1)) {
    j <- t > t[i]
    den <- den + sum(j)
    num <- num + sum(m[i] > m[j]) + 0.5 * sum(m[i] == m[j])
  }
  if (den == 0) NA_real_ else num / den
}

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
  expect_equal(.tlr(t, d, g), u / sqrt(v), tolerance = testthat_tolerance())
  # survdiff() of survival, stored in ref/rsfor.txt by dev/ref/rsfor.R
  expect_equal(.tlr(t, d, g)^2, refget("rsfor")$chisq, tolerance = 1e-10)
})

test_that("leaves hold the Nelson-Aalen hazard", {
  t <- c(1, 2, 2, 4, 5)
  d <- c(1, 1, 1, 0, 1)
  h <- .tna(t, d, c(0.5, 1, 2, 3, 5))
  expect_equal(h, c(0, 1 / 5, 1 / 5 + 2 / 4, 1 / 5 + 2 / 4, 0.7 + 1),
      tolerance = testthat_tolerance())
})

test_that("Harrell's concordance counts usable pairs", {
  t <- c(1, 2, 3, 4)
  d <- c(1, 0, 1, 1)
  m <- c(4, 3, 3, 1)
  # usable: (1,2) (1,3) (1,4) (3,4): concordant 1, 1, 1, 1
  expect_equal(.tcon(t, d, m), 1, tolerance = testthat_tolerance())
  expect_equal(.tcon(t, d, c(1, 1, 1, 1)), 0.5)
})

test_that("a forest of root leaves is the hazard of the bootstrap samples", {
  set.seed(18)
  x <- cbind(a = runif(40))
  t <- rexp(40)
  d <- rbinom(40, 1, 0.8)
  f <- rsfor(t, d, x, ntree = 2, minnode = 40, seed = 5,
             newx = cbind(a = 0.5))
  expect_no_error(drw(plot(f, rows = 1)))
  set.seed(5)
  s1 <- sample.int(40, 40, replace = TRUE)
  s2 <- sample.int(40, 40, replace = TRUE)
  g <- sort(unique(t[d == 1]))
  h <- (.tna(t[s1], d[s1], g) + .tna(t[s2], d[s2], g)) / 2
  expect_equal(drop(f$pchf), h, tolerance = testthat_tolerance())
  expect_equal(f$times, g, tolerance = testthat_tolerance())
  expect_equal(f$pmort, sum(h), tolerance = testthat_tolerance())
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
  expect_equal(f$surv, exp(-f$chf), tolerance = testthat_tolerance())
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

test_that("the root split has the largest log-rank statistic", {
  set.seed(25)
  x <- cbind(a = runif(30))
  t <- rexp(30, exp(x[, 1]))
  d <- rbinom(30, 1, 0.7)
  f <- rsfor(t, d, x, ntree = 1, nsplit = 0, minnode = 5, seed = 7)
  set.seed(7)
  s <- sample.int(30, 30, replace = TRUE)
  xs <- x[s, 1]
  best <- 0
  for (c in sort(unique(xs))[-length(unique(xs))]) {
    g <- xs <= c
    if (sum(g) < 5 || sum(!g) < 5) next
    v <- abs(.tlr(t[s], d[s], g))
    if (v > best) {
      best <- v
      cb <- c
    }
  }
  expect_identical(f$port$var[1], 0L)
  expect_equal(f$port$cut[1], cb, tolerance = testthat_tolerance())
  expect_equal(f$cindex, .tcon(t, d, f$mort), tolerance = testthat_tolerance())
})

test_that("the kept model forecasts as predict() does, from JSON too", {
  set.seed(26)
  x <- cbind(a = runif(60), b = runif(60))
  t <- rexp(60, exp(x[, 1]))
  d <- rbinom(60, 1, 0.8)
  f <- rsfor(t, d, x, ntree = 5, minnode = 8, newx = x[1:3, ])
  expect_identical(lrprd(lrmdl(f), x[1:3, ], "chf")$pred, f$pchf)
  expect_equal(lrprd(f, x[1:3, ])$pred, predict(f, x[1:3, ])$surv,
      tolerance = testthat_tolerance())
  expect_equal(predict(f, x[1:3, ])$mort, f$pmort,
      tolerance = testthat_tolerance())
  g <- rsfor(t, d, x, ntree = 5, minnode = 8, newx = x[1:3, ])
  expect_identical(g$pchf, f$pchf)
})
