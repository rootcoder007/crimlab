# idwint(), gtwreg() and asrule() recomputed in R from their help pages.

test_that("idwint() is the weighted mean of its help", {
  set.seed(1)
  mx <- runif(12)
  my <- runif(12)
  mv <- rnorm(12)
  mv[4] <- NA
  tx <- c(runif(5), mx[2])
  ty <- c(runif(5), my[2])
  r <- idwint(mx, my, mv, tx, ty, p = 1.5, k = 3, rad = 0.5)
  for (t in 1:6) {
    d <- sqrt((mx - tx[t])^2 + (my - ty[t])^2)
    ok <- !is.na(mv)
    if (any(d[ok] == 0)) {
      ex <- mean(mv[ok & d == 0])
    } else {
      j <- which(ok & d <= 0.5)
      j <- j[order(d[j], j)][seq_len(min(3, length(j)))]
      ex <- if (length(j)) sum(d[j]^-1.5 * mv[j]) / sum(d[j]^-1.5) else NA
    }
    expect_equal(r$val[t], ex, tolerance = 1e-12)
  }
  # haversine distances on the sphere of radius 6371.0088 km
  hv <- function(x0, y0, x1, y1) {
    p0 <- y0 * pi / 180
    p1 <- y1 * pi / 180
    h <- sin((p1 - p0) / 2)^2 + cos(p0) * cos(p1) *
      sin((x1 - x0) * pi / 360)^2
    2 * 6371.0088 * asin(sqrt(pmin(1, h)))
  }
  lx <- c(-79.4, -79.3, -79.5)
  ly <- c(43.6, 43.7, 43.65)
  v <- c(1, 2, 4)
  q <- idwint(lx, ly, v, -79.41, 43.66, p = 2, lonlat = TRUE)
  d <- hv(-79.41, 43.66, lx, ly)
  expect_equal(q$val, sum(v / d^2) / sum(1 / d^2), tolerance = 1e-12)
  z <- idwint(mx, my, mv, tx, ty, zone = c(1, 1, 2, 2, 2, 1))
  a <- idwint(mx, my, mv, tx, ty)$val
  expect_equal(z$val, c(mean(a[c(1, 2, 6)]), mean(a[3:5])),
               tolerance = 1e-12)
})

test_that("gtwreg() local fits and scores are those of its help", {
  set.seed(2)
  d <- expand.grid(u = 1:5, v = 1:4, t = 1:3)
  n <- nrow(d)
  d$x <- rnorm(n)
  d$y <- 1 + (0.3 + 0.1 * d$u) * d$x + rnorm(n, 0, 0.3)
  h <- 2.5
  tau <- 0.7
  r <- gtwreg(d$y, d["x"], d$u, d$v, d$t, h = h, tau = tau)
  X <- cbind(1, d$x)
  dd <- as.matrix(dist(d[, c("u", "v")]))^2 +
    tau * as.matrix(dist(d$t))^2
  W <- exp(-dd / h^2)
  S <- matrix(0, n, n)
  b <- se0 <- matrix(0, n, 2)
  for (i in 1:n) {
    a <- solve(crossprod(X, W[i, ] * X))
    b[i, ] <- a %*% crossprod(X, W[i, ] * d$y)
    S[i, ] <- drop(X[i, ] %*% a %*% t(W[i, ] * X))
    se0[i, ] <- diag(a %*% crossprod(X, W[i, ]^2 * X) %*% a)
  }
  e <- d$y - rowSums(X * b)
  rss <- sum(e^2)
  trs <- sum(diag(S))
  edf <- n - 2 * trs + sum(S^2)
  s2 <- rss / edf
  expect_equal(unname(r$coef), b, tolerance = 1e-10)
  expect_equal(unname(r$se), sqrt(s2 * se0), tolerance = 1e-10)
  expect_equal(r$hat, diag(S), tolerance = 1e-10)
  expect_equal(r$stat[["cv"]], sum((e / (1 - diag(S)))^2), tolerance = 1e-10)
  expect_equal(r$stat[["aicc"]], n * log(rss / n) + n * log(2 * pi) +
                 n * (n + trs) / (n - 2 - trs), tolerance = 1e-10)
  expect_equal(r$stat[["edf"]], edf, tolerance = 1e-10)
  # the loo residual is the residual of the fit at i without i
  i <- 7
  w <- W[i, ]
  w[i] <- 0
  bi <- solve(crossprod(X, w * X), crossprod(X, w * d$y))
  expect_equal(r$loo[i], d$y[i] - sum(X[i, ] * bi), tolerance = 1e-10)
})

test_that("asrule() measures are those of its help", {
  set.seed(3)
  x <- factor(sample(c("a", "b", "c"), 80, TRUE))
  y <- factor(sample(c("p", "q"), 80, TRUE, prob = c(0.7, 0.3)))
  r <- asrule(x, y, minsup = 0.1, minconf = 0.3, nm = c("x", "y"))
  tb <- table(x, y)
  n <- 80
  ex <- NULL
  for (a in rownames(tb)) for (b in colnames(tb)) {
    nab <- tb[a, b]
    na <- sum(tb[a, ])
    nb <- sum(tb[, b])
    ex <- rbind(ex,
                data.frame(lhs = paste0("x=", a), rhs = paste0("y=", b),
                           s = nab / n, cf = nab / na, l = nab * n / (na * nb)),
                data.frame(lhs = paste0("y=", b), rhs = paste0("x=", a),
                           s = nab / n, cf = nab / nb, l = nab * n / (na * nb)))
  }
  mg <- c(table(x), table(y)) / n
  ex <- rbind(ex, data.frame(lhs = "", rhs = c(paste0("x=", levels(x)),
                                                paste0("y=", levels(y))),
                             s = mg, cf = mg, l = 1))
  ex <- ex[ex$s >= 0.1 & ex$cf >= 0.3, ]
  k1 <- paste(r$lhs, r$rhs)
  k2 <- paste(ex$lhs, ex$rhs)
  expect_setequal(k1, k2)
  m <- match(k1, k2)
  expect_equal(r$support, ex$s[m], tolerance = 1e-14)
  expect_equal(r$confidence, ex$cf[m], tolerance = 1e-14)
  expect_equal(r$lift, ex$l[m], tolerance = 1e-12)
})
