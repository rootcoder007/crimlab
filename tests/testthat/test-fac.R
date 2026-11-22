# altz() and benm() (R/fac.R). The expected values are the published
# formulas written out by hand on round figures.

test_that("altz() gives the three published models and their zones", {
  # X1 = 0.12, X2 = 0.3, X3 = 0.09, X4 = 2, X5 = 1.1
  z <- altz(120, 300, 90, 800, 1000, 400, 1100)
  expect_named(z, c("z", "zone"))
  expect_equal(
    z[["z"]],
    1.2 * 0.12 + 1.4 * 0.3 + 3.3 * 0.09 + 0.6 * 2 + 1.1,
    tolerance = 1e-12
  )
  expect_identical(z[["zone"]], "safe")
  p <- altz(120, 300, 90, 800, 1000, 400, 1100, model = "private")
  expect_equal(
    p[["z"]],
    0.717 * 0.12 + 0.847 * 0.3 + 3.107 * 0.09 + 0.42 * 2 + 0.998 * 1.1,
    tolerance = 1e-12
  )
  n <- altz(120, 300, 90, 800, 1000, 400, model = "nonmfg")
  expect_equal(
    n[["z"]],
    6.56 * 0.12 + 3.26 * 0.3 + 6.72 * 0.09 + 1.05 * 2,
    tolerance = 1e-12
  )
  # sales play no part in the third model
  expect_identical(altz(120, 300, 90, 800, 1000, 400, 5, model = "nonmfg"), n)
})

test_that("altz() puts the cut-offs in the grey zone", {
  # with every other ratio 0, Z = X5 = sales / ta
  z <- altz(0, 0, 0, 0, 100, 50, c(180, 181, 299, 300))
  expect_identical(z[["zone"]], c("distress", "grey", "grey", "safe"))
  z <- altz(40, 180, -15, 150, 950, 700, 900)
  expect_identical(z[["zone"]], "distress")
})

test_that("altz() gives NA for a missing input or an empty denominator", {
  z <- altz(c(1, NA, 1, 1), 1, 1, 1, c(10, 10, 0, 10), c(5, 5, 5, -1), 1)
  expect_false(is.na(z[["z"]][[1L]]))
  expect_true(all(is.na(z[["z"]][-1L])))
  expect_true(all(is.na(z[["zone"]][-1L])))
})

test_that("altz() refuses what it cannot score", {
  expect_error(altz(1, 1, 1, 1, 1, 1), "`sales` is needed")
  expect_error(altz("a", 1, 1, 1, 1, 1, 1), "`wc` must be numeric")
  expect_error(altz(1:2, 1:3, 1, 1, 1, 1, 1), "one length, or length 1")
  expect_error(altz(1, 1, 1, 1, 1, 1, 1, model = "bank"), "model")
})

test_that("benm() gives the eight indices and the score", {
  b <- benm(
    rec = c(100, 130), sales = c(1000, 1150), cogs = c(600, 700),
    ca = c(400, 450), ppe = c(300, 320), ta = c(900, 1000),
    dep = c(30, 31), sga = c(150, 170), debt = c(350, 400),
    ni = c(80, 95), cfo = c(85, 80)
  )
  ix <- c(
    dsri = (130 / 1150) / (100 / 1000),
    gmi = (400 / 1000) / (450 / 1150),
    aqi = (1 - 770 / 1000) / (1 - 700 / 900),
    sgi = 1150 / 1000,
    depi = (30 / 330) / (31 / 351),
    sgai = (170 / 1150) / (150 / 1000),
    tata = (95 - 80) / 1000,
    lvgi = (400 / 1000) / (350 / 900)
  )
  expect_identical(nrow(b), 1L)
  expect_named(b, c("m", "flag", names(ix)))
  expect_equal(unlist(b[names(ix)]), ix, tolerance = 1e-12)
  w <- c(0.920, 0.528, 0.404, 0.892, 0.115, -0.172, 4.679, -0.327)
  expect_equal(b[["m"]], -4.84 + sum(w * ix), tolerance = 1e-12)
  expect_false(b[["flag"]])
  expect_true(benm(
    c(100, 130), c(1000, 1150), c(600, 700), c(400, 450), c(300, 320),
    c(900, 1000), c(30, 31), c(150, 170), c(350, 400), c(80, 95),
    c(85, 80),
    cut = -3
  )[["flag"]])
})

test_that("benm() with every index at 1 and no accruals is the constant", {
  one <- c(5, 5, 5)
  b <- benm(one, one * 4, one, one, one, one * 9, one, one, one, one, one)
  expect_equal(
    b[["m"]],
    rep(-4.84 + 0.920 + 0.528 + 0.404 + 0.892 + 0.115 - 0.172 - 0.327, 2L),
    tolerance = 1e-12
  )
})

test_that("benm() gives NA where a ratio does not exist", {
  b <- benm(
    c(100, 130, 210), c(1000, 0, 1500), c(600, 700, 980), c(400, 450, 620),
    c(300, 320, 330), c(900, 1000, 1300), c(30, NA, 28), c(150, 170, 200),
    c(350, 400, 600), c(80, 95, 160), c(85, 80, 40)
  )
  expect_true(all(is.na(b[["m"]])))
  expect_true(all(is.na(b[["flag"]])))
  expect_equal(b[["tata"]], c(0.015, 120 / 1300), tolerance = 1e-12)
  expect_equal(b[["lvgi"]][[2L]], (600 / 1300) / 0.4, tolerance = 1e-12)
})

test_that("benm() refuses what it cannot score", {
  expect_error(benm(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1), "two years")
  expect_error(
    benm(1:2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
    "must have one length"
  )
  expect_error(
    benm("a", 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
    "`rec` must be numeric"
  )
  expect_error(
    benm(1:2, 1:2, 1:2, 1:2, 1:2, 1:2, 1:2, 1:2, 1:2, 1:2, 1:2, cut = NA),
    "`cut` must be one number"
  )
})
