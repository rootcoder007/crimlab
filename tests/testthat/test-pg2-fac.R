# The formulas of the help pages of R/fac.R, computed from their
# definitions in plain R and compared with the functions.

test_that("altz() is the weighted sum of the five ratios, zones by cut", {
  r <- altz(120, 300, 90, 800, 1000, 400, 1100)
  z <- 1.2 * 0.12 + 1.4 * 0.3 + 3.3 * 0.09 + 0.6 * 2 + 1.0 * 1.1
  expect_equal(r$z, z, tolerance = 1e-14)
  expect_identical(r$zone, "safe")
  p <- altz(120, 300, 90, 800, 1000, 400, 1100, model = "private")
  expect_equal(p$z, 0.717 * 0.12 + 0.847 * 0.3 + 3.107 * 0.09 +
                 0.420 * 2 + 0.998 * 1.1, tolerance = 1e-14)
  q <- altz(120, 300, 90, 800, 1000, 400, model = "nonmfg")
  expect_equal(q$z, 6.56 * 0.12 + 3.26 * 0.3 + 6.72 * 0.09 + 1.05 * 2,
               tolerance = 1e-14)
  # a score at a cut-off is grey: Z'' = 1.10 exactly with X_4 alone
  g <- altz(0, 0, 0, 1.10, 1, 1.05, model = "nonmfg")
  expect_identical(g$zone, "grey")
  expect_true(is.na(altz(1, 1, 1, 1, 0, 1, 1)$z))
})

test_that("benm() indices and score are the stated ratios", {
  a <- list(rec = c(100, 130), sales = c(1000, 1150), cogs = c(600, 700),
            ca = c(400, 450), ppe = c(300, 320), ta = c(900, 1000),
            dep = c(30, 31), sga = c(150, 170), debt = c(350, 400),
            ni = c(80, 95), cfo = c(85, 80))
  r <- do.call(benm, a)
  with(a, {
    dsri <- (rec[2] / sales[2]) / (rec[1] / sales[1])
    gm <- (sales - cogs) / sales
    gmi <- gm[1] / gm[2]
    q <- 1 - (ca + ppe) / ta
    aqi <- q[2] / q[1]
    sgi <- sales[2] / sales[1]
    rr <- dep / (dep + ppe)
    depi <- rr[1] / rr[2]
    sgai <- (sga[2] / sales[2]) / (sga[1] / sales[1])
    lvgi <- (debt[2] / ta[2]) / (debt[1] / ta[1])
    tata <- (ni[2] - cfo[2]) / ta[2]
    m <- -4.84 + 0.920 * dsri + 0.528 * gmi + 0.404 * aqi + 0.892 * sgi +
      0.115 * depi - 0.172 * sgai + 4.679 * tata - 0.327 * lvgi
    expect_equal(r$m, m, tolerance = 1e-13)
    expect_equal(c(r$dsri, r$gmi, r$aqi, r$depi, r$tata),
                 c(dsri, gmi, aqi, depi, tata), tolerance = 1e-14)
    expect_identical(r$flag, m > -1.78)
  })
})
