# cnscwb() components and cnsstd() weights from the formulas of their help.

test_that("cnscwb() and cnsstd() follow their help", {
  nm <- c(
    "Total - Age groups of the population - 100% data",
    paste("Number of total income recipients aged 15 years and over in",
          "private households in 2020 - 25% sample data"),
    "Average total income in 2020 among recipients ($)",
    paste("Total - Highest certificate, diploma or degree for the population",
          "aged 25 years and over in private households - 25% sample data"),
    "  No certificate, diploma or degree",
    "  Bachelor's degree or higher",
    "Participation rate",
    "Unemployment rate"
  )
  x <- data.frame(
    GEO_NAME = "Lakeside", DGUID = "X0001", GENDER = "Total - Gender",
    AGE_GROUP = c(rep("Total - Age groups", 3), rep("25 years and over", 3),
                  rep("25 to 64 years", 2)),
    RESIDENCE = "Total - Residence on or off reserve",
    CHARACTERISTIC_ID = 1:8, CHARACTERISTIC_NAME = nm,
    `IND_IDENT (2)` = c(1200, 900, 38000, 700, 150, 120, 62, 14),
    SYMBOL_IND_IDENT = "",
    NON_IND = c(5000, 4000, 52000, 3500, 400, 900, 66, 6),
    SYMBOL_NON_IND = "",
    check.names = FALSE
  )
  r <- cnscwb(cnsprof(x), groups = c("Indigenous identity", "Non-Indigenous"),
              minpop = 0)
  y <- 900 * 38000 / 1200
  inc <- 100 * (log(y) - log(2650)) / (log(75000) - log(2650))
  i1 <- r$group == "Indigenous identity"
  expect_equal(r$incpercap[i1], y, tolerance = 1e-12)
  expect_equal(r$income[i1], inc, tolerance = 1e-10)
  expect_equal(r$education[i1], 2 / 3 * 100 * 550 / 700 + 1 / 3 * 100 *
                 120 / 700, tolerance = 1e-10)
  expect_equal(r$labour[i1], 0.5 * 62 + 0.5 * (100 - 14), tolerance = 1e-12)
  expect_true(is.na(r$cwb[i1]))
  ages <- c("0 to 14 years", "15 to 64 years", "65 years and over")
  z <- data.frame(
    GEO_NAME = "Lakeside", DGUID = "X0001", GENDER = "Total - Gender",
    AGE_GROUP = c("Total - Age groups", ages),
    RESIDENCE = "Total - Residence on or off reserve",
    CHARACTERISTIC_ID = 1,
    CHARACTERISTIC_NAME = "Total - Age groups of the population - 100% data",
    `IND_IDENT (2)` = c(1200, 400, 700, 100), SYMBOL_IND_IDENT = "",
    NON_IND = c(5000, 800, 3300, 900), SYMBOL_NON_IND = "",
    check.names = FALSE
  )
  s <- cnsstd(cnsprof(z), geo = "Lakeside", ages = ages)
  expect_equal(s$weight, c(400, 700, 100) / 1200, tolerance = 1e-12)
})
