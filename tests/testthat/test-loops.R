# Long kernels poll for an interrupt and do not scan where they can
# bracket: blfeat()'s shifts (direct sums, or the FFT for large inputs) and
# erlstf()'s staffing search (src/frak.h, src/erk.h).

test_that("blfeat: the FFT sums agree with the direct ones, maxlag is capped", {
  set.seed(5)
  s <- cumsum(rnorm(9000))
  a <- s[1:4000] + rnorm(4000, 0, 0.2)
  b <- s[201:4200] + rnorm(4000, 0, 0.2)
  b[c(3, 50, 999)] <- NA
  # 4000 x 2501 > 1e7: the FFT; the direct sums at a few shifts by hand
  r <- blfeat(a, b, maxlag = 1250)
  for (l in c(-1250, -7, 0, 200, 1250)) {
    i <- 1:4000
    j <- i - l
    ok <- j >= 1 & j <= 4000
    x <- a[i[ok]]
    y <- b[j[ok]]
    k <- !is.na(y)
    expect_equal(r$prof$ccf[r$prof$lag == l], cor(x[k], y[k]),
                 tolerance = 1e-10)
    expect_identical(r$prof$n[r$prof$lag == l], sum(k))
  }
  expect_identical(r$lag, 200L)
  expect_error(blfeat(1:10 + 0, 1:12 + 0, maxlag = 12), "maxlag")
})

test_that("erlstf: the staffing search is the first c that meets the target", {
  # the unit-step scan it replaced, for small loads
  scan <- function(lam, mu, tgt, t) {
    cc <- floor(lam / mu) + 1
    repeat {
      r <- erlq(lam, mu, cc, t = t)$tab
      if (r$sl >= tgt) return(cc)
      cc <- cc + 1
    }
  }
  for (lam in c(3, 17.5, 140)) {
    r <- erlstf(lam, 1, tgt = 0.8, t = 0.1)
    expect_identical(as.numeric(r$tab$c), scan(lam, 1, 0.8, 0.1))
  }
  # a load of a million: seconds, not minutes
  tm <- system.time(r <- erlstf(1e6, 1, tgt = 0.8, t = 0.1))[["elapsed"]]
  expect_lt(tm, 20)
  expect_true(r$tab$c > 1e6)
  expect_gte(r$tab$sl, 0.8)
  expect_lt(erlq(1e6, 1, r$tab$c - 1, t = 0.1)$tab$sl, 0.8)
})
