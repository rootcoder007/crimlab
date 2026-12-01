test_that("spfprd takes one CMF per site and prints its table", {
  r <- spfprd(c(2, 4), cmf = c(0.5, 2), obs = c(1, 9))
  expect_equal(r$tab$cmf, c(0.5, 2))
  expect_identical(r$tab$npred, c(1, 8))
  expect_identical(r$chat, 10 / 9)
  expect_output(v <- print(r), "predicted crashes of 2 sites")
  expect_identical(v, r)
  expect_output(print(r), "calibration factor of these sites")
  expect_output(print(spfprd(3)), "C = 1")
})

test_that("spfprd with proj checks `obs` and `k`", {
  expect_error(spfprd(c(1, 2), obs = c(1, 2), k = 1, proj = TRUE),
               "`obs` must be a single number")
  expect_error(spfprd(c(1, 2, 3), obs = 4, k = c(1, 2), proj = TRUE),
               "`k` must be one number or one per site, 3")
})

test_that("srfac refuses zero cover and prints both forms", {
  expect_error(srfac(off = 10, cover = 0), "`cover` must be positive")
  r <- srfac(len = 8, off = 800)
  expect_output(v <- print(r), "Wilson and Weiss")
  expect_identical(v, r)
  p <- srfac(len = 8, off = 100, aww = 40)
  expect_identical(p$form, "pam")
  expect_output(print(p), "Police Allocation Manual")
  expect_output(print(p), "365 days a year")
})

test_that("trfgr checks `year` and forecasts nothing without a trend", {
  expect_error(trfgr(c(100, 200), 2020),
               "`year` must have one value per volume, 2")
  r <- trfgr(100, 2020, h = 2025)
  expect_identical(nrow(r$fc), 0L)
  expect_named(r$fc, c("grp", "year", "fit", "lo", "hi"))
  expect_output(v <- print(r), "growth of 1 stations")
  expect_identical(v, r)
})

test_that("trfx needs a road description and gives seasonal ratios", {
  expect_error(trfx(), "give `aadt` and `len`")
  expect_error(trfx(aadt = 100), "give `aadt` and `len`")
  expect_error(trfx(aadt = "a", len = 1), "`aadt` must be numbers")
  r <- trfx(aadt = 100, len = 2, sadt = 120, sawdt = 110, wadt = 90)
  expect_equal(r$rsadt, 1.2)
  expect_equal(r$rsawdt, 1.1)
  expect_equal(r$rwadt, 0.9)
  expect_identical(r$vkt, 100 * 2 * 365)
})

test_that("ttcpet checks PET lengths, prints and plots", {
  expect_error(ttcpet(tout = c(1, 2), tin = 3),
               "`tin` must have one value per value of `tout`, 2")
  r <- ttcpet(c(10, 4, 2), c(12, 12, 12), c(10, 10, 10), dt = 1, thr = 1.5,
              tout = 1, tin = 2.5)
  expect_output(v <- print(r), "minimum TTC 1; below 1.5")
  expect_identical(v, r)
  expect_output(print(r), "PET of 1 events: 1.5")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(r), r)
  expect_error(plot(ttcpet(tout = 1, tin = 2)), "not a complete ttcpet")
})
