# The spatial weights and autocorrelation pages of R/spw.R recomputed in R.

pg4wm <- function(w) {
  m <- matrix(0, w$n, w$n)
  m[cbind(w$i, w$j)] <- w$w
  m
}

pg4s <- function(m) {
  c(s0 = sum(m), s1 = 0.5 * sum((m + t(m))^2),
    s2 = sum((rowSums(m) + colSums(m))^2))
}

test_that("spwt() knn and band weights are those of its help", {
  set.seed(1)
  p <- cbind(x = runif(15), y = runif(15))
  d <- as.matrix(dist(p))
  w <- spwt(p, k = 3, idw = 1, style = "row")
  m <- pg4wm(w)
  for (i in 1:15) {
    o <- setdiff(order(d[i, ], seq_len(15)), i)[1:3]
    v <- numeric(15)
    v[o] <- 1 / d[i, o]
    expect_equal(m[i, ], v / sum(v), tolerance = 1e-12)
  }
  b <- pg4wm(spwt(p, type = "band", d = 0.3, style = "raw"))
  expect_equal(b, unname((d <= 0.3 & d > 0) * 1),
      tolerance = testthat_tolerance())
})

test_that("gearc() statistic and variances are those of its help", {
  set.seed(2)
  p <- cbind(x = runif(30), y = runif(30))
  x <- p[, 1] + rnorm(30, sd = 0.3)
  w <- spwt(p, k = 4)
  m <- pg4wm(w)
  s <- pg4s(m)
  n <- 30
  z <- x - mean(x)
  m2 <- sum(z^2)
  b2 <- n * sum(z^4) / m2^2
  cc <- (n - 1) * sum(m * outer(x, x, "-")^2) / (2 * s[["s0"]] * m2)
  vn <- ((2 * s[["s1"]] + s[["s2"]]) * (n - 1) - 4 * s[["s0"]]^2) /
    (2 * (n + 1) * s[["s0"]]^2)
  vr <- ((n - 1) * s[["s1"]] * (n^2 - 3 * n + 3 - (n - 1) * b2) -
           0.25 * (n - 1) * s[["s2"]] * (n^2 + 3 * n - 6 - (n^2 - n + 2) * b2) +
           s[["s0"]]^2 * (n^2 - 3 - (n - 1)^2 * b2)) /
    (n * (n - 2) * (n - 3) * s[["s0"]]^2)
  r <- gearc(x, w)
  expect_equal(r[["c"]], cc, tolerance = 1e-12)
  expect_equal(r[["vn"]], vn, tolerance = 1e-12)
  expect_equal(r[["vr"]], vr, tolerance = 1e-12)
  expect_equal(r[["pr"]], pnorm((1 - cc) / sqrt(vr), lower.tail = FALSE),
               tolerance = 1e-12)
})

test_that("gorg() moments are those of its help", {
  set.seed(3)
  p <- cbind(x = runif(25), y = runif(25))
  x <- exp(2 * p[, 1]) + runif(25)
  w <- spwt(p, type = "band", d = 0.3, style = "raw")
  m <- pg4wm(w)
  s <- pg4s(m)
  n <- 25
  W <- s[["s0"]]
  S1 <- s[["s1"]]
  S2 <- s[["s2"]]
  mk <- vapply(1:4, function(k) sum(x^k), FUN.VALUE = 0)
  den <- mk[1]^2 - mk[2]
  g <- sum(m * outer(x, x)) / den
  e <- W / (n * (n - 1))
  b0 <- (n^2 - 3 * n + 3) * S1 - n * S2 + 3 * W^2
  b1 <- -((n^2 - n) * S1 - 2 * n * S2 + 6 * W^2)
  b2 <- -(2 * n * S1 - (n + 3) * S2 + 6 * W^2)
  b3 <- 4 * (n - 1) * S1 - 2 * (n + 1) * S2 + 8 * W^2
  b4 <- S1 - S2 + W^2
  eg2 <- (b0 * mk[2]^2 + b1 * mk[4] + b2 * mk[1]^2 * mk[2] +
            b3 * mk[1] * mk[3] + b4 * mk[1]^4) /
    (den^2 * n * (n - 1) * (n - 2) * (n - 3))
  r <- gorg(x, w)
  expect_equal(r[["g"]], g, tolerance = 1e-12)
  expect_equal(r[["e"]], e, tolerance = 1e-12)
  expect_equal(r[["v"]], eg2 - e^2, tolerance = 1e-10)
})

test_that("lmorn() moments and quadrants are those of its help", {
  set.seed(4)
  p <- cbind(x = runif(20), y = runif(20))
  x <- rnorm(20) + p[, 2]
  w <- spwt(p, k = 4)
  m <- pg4wm(w)
  n <- 20
  z <- x - mean(x)
  m2 <- mean(z^2)
  b2 <- mean(z^4) / m2^2
  lag <- drop(m %*% z)
  ii <- z / m2 * lag
  wi <- rowSums(m)
  wi2 <- rowSums(m^2)
  e <- -wi / (n - 1)
  v <- wi2 * (n - b2) / (n - 1) +
    (wi^2 - wi2) * (2 * b2 - n) / ((n - 1) * (n - 2)) - e^2
  r <- lmorn(x, w)
  expect_equal(r$ii, ii, tolerance = 1e-12)
  expect_equal(r$e, e, tolerance = 1e-12)
  expect_equal(r$v, v, tolerance = 1e-12)
  expect_equal(r$p, 2 * pnorm(-abs((ii - e) / sqrt(v))), tolerance = 1e-12)
  q <- numeric(length(z))
  q[z > 0 & lag < 0] <- 4
  q[z < 0 & lag > 0] <- 3
  q[z < 0 & lag < 0] <- 2
  q[z > 0 & lag > 0] <- 1
  expect_equal(r$quad, q, tolerance = testthat_tolerance())
})

test_that("locgi() z values are those of its help", {
  set.seed(5)
  p <- cbind(x = runif(20), y = runif(20))
  x <- rpois(20, 3) + 0.5
  w <- spwt(p, type = "band", d = 0.35, style = "raw")
  m <- pg4wm(w)
  n <- 20
  g <- locgi(x, w, star = FALSE)
  gs <- locgi(x, w, star = TRUE)
  ms <- m
  diag(ms) <- 1
  s <- sqrt(mean(x^2) - mean(x)^2)
  for (i in which(rowSums(m) > 0)[1:5]) {
    xo <- x[-i]
    so <- sqrt(mean(xo^2) - mean(xo)^2)
    W <- sum(m[i, ])
    S1 <- sum(m[i, ]^2)
    expect_equal(g[i], (sum(m[i, ] * x) - W * mean(xo)) /
                   (so * sqrt(((n - 1) * S1 - W^2) / (n - 2))),
                 tolerance = 1e-12)
    W <- sum(ms[i, ])
    S1 <- sum(ms[i, ]^2)
    expect_equal(gs[i], (sum(ms[i, ] * x) - W * mean(x)) /
                   (s * sqrt((n * S1 - W^2) / (n - 1))), tolerance = 1e-12)
  }
})

test_that("dirmn() is the weighted circular mean of its help", {
  th <- c(0.1, 0.5, 6.0, 1.2)
  w <- c(1, 2, 1, 0.5)
  r <- dirmn(angle = th, w = w)
  cb <- sum(w * cos(th)) / sum(w)
  sb <- sum(w * sin(th)) / sum(w)
  rr <- sqrt(cb^2 + sb^2)
  expect_equal(r[["theta"]], atan2(sb, cb) %% (2 * pi), tolerance = 1e-12)
  expect_equal(r[["r"]], rr, tolerance = 1e-12)
  expect_equal(r[["var"]], 1 - rr, tolerance = 1e-12)
  expect_equal(r[["sd"]], sqrt(-2 * log(rr)), tolerance = 1e-12)
  expect_equal(r[["bearing"]], (90 - 180 * r[["theta"]] / pi) %% 360,
               tolerance = 1e-10)
  q <- dirmn(c(1, 0, -1), c(1, 1, 0), origin = c(0, 0))
  a <- atan2(c(1, 1, 0), c(1, 0, -1))
  expect_equal(q[["theta"]], atan2(mean(sin(a)), mean(cos(a))) %% (2 * pi),
               tolerance = 1e-12)
})
