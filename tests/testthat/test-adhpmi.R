# adhpmi(): degree hours by hand, and growth reconstructions whose lengths
# follow in closed form from piecewise-linear curves.

test_that("adhpmi degree hours by hand", {
  r <- adhpmi(rep(16, 240), ldt = 1, req = c(3600, 1800))
  expect_equal(r$adh$adh[240], 3600, tolerance = testthat_tolerance())
  expect_equal(r$start, c(240, 120), tolerance = 1e-12)
  # steps of 2 h at 5, 10, 20 with ldt 4: g = 1, 6, 16; backwards 32, 44, 46
  r <- adhpmi(c(5, 10, 20), dt = 2, ldt = 4, req = c(40, 50, 32))
  expect_equal(r$adh$adh, c(32, 44, 46), tolerance = testthat_tolerance())
  expect_equal(r$adh$before, c(2, 4, 6), tolerance = testthat_tolerance())
  expect_equal(r$start, c(2 + 8 / 6, NA, 2), tolerance = 1e-12)
  # the upper threshold caps the temperature: (25 - 1) per hour
  expect_equal(adhpmi(rep(30, 3), ldt = 1, udt = 25)$adh$adh, c(24, 48, 72),
      tolerance = testthat_tolerance())
  expect_null(adhpmi(1:3, ldt = 0)$start)
})

lin <- function() {
  tg <- seq(0, 200, by = 10)
  list(tg = tg, cv = cbind(0.1 * tg, 0.2 * tg))
}

test_that("adhpmi reconstruction interpolates rates in temperature", {
  g <- lin()
  tmp <- c(rep(12, 30), rep(18, 20))
  r <- adhpmi(tmp, method = "curve", curv = g$cv, tc = c(10, 20), tg = g$tg,
              y = c(4, 4.2))
  j <- 1:50
  # rates 0.12 at 12 degrees and 0.18 at 18, the last 20 hours at 18
  len <- ifelse(j <= 20, 0.18 * j, 0.18 * 20 + 0.12 * (j - 20))
  expect_equal(r$prof$len, len, tolerance = 1e-12)
  expect_equal(r$prof$crit, (len - 4)^2 + (len - 4.2)^2, tolerance = 1e-12)
  expect_identical(r$start, j[which.min(r$prof$crit)] * 1)
  # mean length 4.1: 3.6 + 0.12 (j - 20) = 4.1 at j = 24.2
  expect_equal(r$start, 24, tolerance = testthat_tolerance())
  r2 <- adhpmi(tmp, method = "curve", curv = g$cv, tc = c(10, 20),
               tg = g$tg, y = c(4, 4.2), nmax = 10)
  expect_identical(nrow(r2$prof), 10L)
  expect_equal(r2$prof$len, len[1:10], tolerance = 1e-12)
})

test_that("adhpmi post-feeding phase restricts the starts", {
  tg <- seq(0, 200, by = 10)
  c1 <- ifelse(tg <= 100, 0.1 * tg, pmax(8, 10 - 0.04 * (tg - 100)))
  cv <- cbind(c1, c1)
  tmp <- rep(15, 180)
  a <- function(p) {
    adhpmi(tmp, method = "curve", curv = cv, tc = c(10, 20), tg = tg,
           y = c(8.9, 9.1), post = p)
  }
  r <- a(TRUE)
  j <- 1:180
  len <- ifelse(j <= 100, 0.1 * j, pmax(8, 10 - 0.04 * (j - 100)))
  expect_equal(r$prof$len, len, tolerance = 1e-9)
  expect_identical(r$prof$post, j > 100)
  expect_equal(r$start, 125, tolerance = testthat_tolerance())
  expect_equal(r$len, 9, tolerance = 1e-9)
  expect_equal(a(FALSE)$start, 90, tolerance = testthat_tolerance())
  # both fit exactly: the latest start wins
  expect_equal(a(NA)$start, 90, tolerance = testthat_tolerance())
  # no admissible start: NA
  r <- adhpmi(rep(15, 50), method = "curve", curv = cv, tc = c(10, 20),
              tg = tg, y = 3, post = TRUE)
  expect_true(is.na(r$start))
})

test_that("adhpmi refusals", {
  g <- lin()
  e <- function(m, ...) expect_error(adhpmi(...), m, fixed = TRUE)
  e("adhpmi: `ldt` must be given for method = \"adh\".", 1:3)
  e("adhpmi: `udt` must be one number above `ldt`.", 1:3, ldt = 5, udt = 5)
  e("adhpmi: `temp` must be finite, with no missing values.", c(1, NA),
    ldt = 0)
  e("adhpmi: `req` must be positive.", 1:3, ldt = 0, req = 0)
  e("adhpmi: every temperature must lie within `tc` (10 to 20).", c(5, 12),
    method = "curve", curv = g$cv, tc = c(10, 20), tg = g$tg, y = 1)
  e("adhpmi: `curv` must be a 21 by 2 numeric matrix (`tg` by `tc`).", 12,
    method = "curve", curv = g$cv[-1, ], tc = c(10, 20), tg = g$tg, y = 1)
  e("adhpmi: `tc` must be increasing.", 12, method = "curve", curv = g$cv,
    tc = c(20, 10), tg = g$tg, y = 1)
  e("adhpmi: `post` must be TRUE, FALSE or NA.", 12, method = "curve",
    curv = g$cv, tc = c(10, 20), tg = g$tg, y = 1, post = "x")
  e("adhpmi: `curv`, `tc` and `tg` must be given for method = \"curve\".",
    12, method = "curve")
})
