# The formulas of the help pages of R/evtst.R and R/ewacc.R, computed from
# their definitions in plain R and compared with the functions.

test_that("evtst() coefficients, pre-trend F and bounds follow the page", {
  d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
  i <- match(d$town, LETTERS)
  d$first <- c(2019, 2019, 2019, 2019, 2021, 2021, 2021, 2021,
               NA, NA, NA, NA)[i]
  on <- !is.na(d$first) & d$year >= d$first
  d$rate <- 30 + i + 0.5 * (d$year - 2015) - 4 * on + sin(seq_len(120))
  e <- evtst(d$rate, d$town, d$year, d$first, leads = 3, lags = 3,
             mbar = 1, seed = 1, draws = 200)
  k <- pmin(pmax(d$year - d$first, -3), 3)
  ks <- setdiff(-3:3, -1)
  x <- vapply(ks, function(v) as.numeric(!is.na(k) & k == v), numeric(120))
  colnames(x) <- paste0("k", seq_along(ks))
  f <- stats::lm(d$rate ~ x + factor(d$town) + factor(d$year))
  g <- unname(stats::coef(f)[paste0("x", colnames(x))])
  est <- e$est$est[e$est$evtm != -1]
  expect_equal(est, g, tolerance = 1e-9)
  vp <- e$vcov[1:2, 1:2]
  w <- drop(t(g[1:2]) %*% solve(vp, g[1:2]))
  expect_equal(e$pre$f, w / 2, tolerance = 1e-9)
  expect_identical(e$pre$df1, 2)
  expect_identical(e$pre$df2, 11)
  dd <- max(abs(diff(c(g[1:2], 0))))
  half <- mean((0:3 + 1) * 1 * dd)
  expect_equal(e$sens$lob, mean(g[3:6]) - half, tolerance = 1e-9)
  expect_equal(e$sens$upb, mean(g[3:6]) + half, tolerance = 1e-9)
})

test_that("ewacc() maximises the stated likelihood", {
  x <- c(rep(1, 30), rep(0, 20))
  p1 <- rep(c(0.6, 0.5), 25)
  p2 <- 0.1
  a1 <- rep(c(0.7, 0.8), each = 25)
  r <- ewacc(x == 1, p1, p2, a1)
  a <- 1 - a1
  b <- p1 + p2 + a1 - 1
  ll <- function(t) sum(x * log(a + b * t) + (1 - x) * log(1 - a - b * t))
  o <- stats::optimize(ll, c(0, 1), maximum = TRUE, tol = 1e-12)
  expect_equal(r$theta, o$maximum, tolerance = 1e-7)
  expect_equal(r$loglik, ll(r$theta), tolerance = 1e-12)
  t <- r$theta
  info <- sum(b^2 * (x / (a + b * t)^2 + (1 - x) / (1 - a - b * t)^2))
  expect_equal(r$se, 1 / sqrt(info), tolerance = 1e-10)
  expect_equal(r$acc, p1 * t + a1 * (1 - t), tolerance = 1e-12)
  q <- stats::qchisq(0.95, 1)
  expect_equal(2 * (r$loglik - ll(r$ci[["lo"]])), q, tolerance = 1e-8)
  hi <- r$ci[["hi"]]
  if (hi < 1) {
    expect_equal(2 * (r$loglik - ll(hi)), q, tolerance = 1e-8)
  } else {
    expect_lte(2 * (r$loglik - ll(1)), q)
  }
})
