# The formulas of the wsctst and ccepnl pages, from their definitions.

test_that("wsctst: residuals of the differenced fit on their lag", {
  set.seed(23)
  d <- expand.grid(t = 1:6, i = 1:15)
  d$x <- rnorm(nrow(d))
  d$y <- rep(rnorm(15), each = 6) + d$x + rnorm(nrow(d))
  r <- wsctst(d$y, d$x, d$i, d$t)
  dy <- ave(d$y, d$i, FUN = function(v) c(NA, diff(v)))
  dx <- ave(d$x, d$i, FUN = function(v) c(NA, diff(v)))
  ok <- !is.na(dy)
  b <- sum(dx[ok] * dy[ok]) / sum(dx[ok]^2)
  e <- rep(NA, nrow(d))
  e[ok] <- dy[ok] - b * dx[ok]
  el <- ave(e, d$i, FUN = function(v) c(NA, v[-length(v)]))
  k <- !is.na(e) & !is.na(el)
  rho <- sum(el[k] * e[k]) / sum(el[k]^2)
  u <- e[k] - rho * el[k]
  sg <- tapply(el[k] * u, d$i[k], sum)
  n <- sum(k)
  v <- 15 / 14 * (n - 1) / (n - 1) * sum(sg^2) / sum(el[k]^2)^2
  expect_equal(unname(r$stat["coef"]), rho, tolerance = 1e-12)
  expect_equal(unname(r$stat["F"]), ((rho + 0.5) / sqrt(v))^2,
               tolerance = 1e-8)
})

test_that("ccepnl: mean group of the unit fits on the averages", {
  set.seed(24)
  N <- 10
  Tt <- 12
  d <- expand.grid(t = 1:Tt, i = 1:N)
  f <- rnorm(Tt)
  d$x <- f[d$t] + rnorm(nrow(d))
  d$y <- 1 + 0.5 * d$x + f[d$t] + rnorm(nrow(d))
  r <- ccepnl(d$y, data.frame(x = d$x), d$i, d$t)
  yb <- tapply(d$y, d$t, mean)
  xb <- tapply(d$x, d$t, mean)
  bi <- vapply(1:N, function(i) {
    s <- d$i == i
    H <- cbind(1, yb[d$t[s]], xb[d$t[s]])
    M <- diag(Tt) - H %*% solve(crossprod(H)) %*% t(H)
    xx <- d$x[s]
    sum(xx * (M %*% d$y[s])) / sum(xx * (M %*% xx))
  }, 0)
  expect_equal(r$mg$est[r$mg$term == "x"], mean(bi), tolerance = 1e-8)
  expect_equal(r$mg$se[r$mg$term == "x"], sqrt(var(bi) / N),
               tolerance = 1e-8)
})
