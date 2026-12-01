# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# adhpmi(), bnet() and glsmch(): the checks not reached elsewhere, one
# temperature column, the growth-rate edges, and the print and plot
# methods of frplot

cvlin <- function() {
  tg <- seq(0, 200, by = 10)
  list(tg = tg, cv = cbind(0.1 * tg, 0.2 * tg))
}

test_that("adhpmi() checks the grid and takes a single temperature", {
  g <- cvlin()
  expect_error(adhpmi(12, method = "curve", curv = g$cv, tc = c(10, 20),
                      tg = rev(g$tg), y = 1),
               "`tg` must be at least two increasing times", fixed = TRUE)
  r <- adhpmi(rep(15, 30), method = "curve", curv = g$cv[, 1L, drop = FALSE],
              tc = 15, tg = g$tg, y = 2)
  expect_equal(r$prof$len, 0.1 * (1:30), tolerance = 1e-12)
})

test_that("the growth rate at the edges of a curve", {
  # below the first point: the first slope
  expect_identical(.adrate(c(1, 2, 3), c(0, 1, 2), 0.5, FALSE),
                   list(r = 1, f = FALSE))
  # at the top of a curve that does not fall: no growth, phase kept
  expect_identical(.adrate(c(1, 2, 3), c(0, 1, 2), 3, FALSE),
                   list(r = 0, f = FALSE))
  expect_identical(.adrate(c(1, 2, 3), c(0, 1, 2), 3, TRUE),
                   list(r = 0, f = TRUE))
})

test_that("print and plot of a growth reconstruction", {
  g <- cvlin()
  r <- adhpmi(c(rep(12, 30), rep(18, 20)), method = "curve", curv = g$cv,
              tc = c(10, 20), tg = g$tg, y = c(4, 4.2))
  expect_identical(capture.output(print(r)),
                   capture.output(print(unclass(r))))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- plot(r)
  expect_identical(d$y, r$prof$crit)
})

cvcab <- function() {
  st <- c("white", "blue")
  list(cab = c(white = 0.62, blue = 0.38),
       witness = array(c(0.8, 0.2, 0.3, 0.7), c(2, 2),
                       list(witness = st, cab = st)))
}

test_that("bnet() refuses unnamed evidence and malformed tables", {
  n <- cvcab()
  expect_error(bnet(n, ev = "blue"),
               "`ev` must be a named list or vector from node to state",
               fixed = TRUE)
  b <- n
  b$cab[["blue"]] <- 1.5
  expect_error(bnet(b), "the table of cab must hold probabilities",
               fixed = TRUE)
  b <- n
  dimnames(b$witness) <- list(cab = c("white", "blue"),
                              witness = c("white", "blue"))
  expect_error(bnet(b), paste("the table of witness must have named",
                              "dimnames, the first dimension named witness"),
               fixed = TRUE)
  r <- bnet(n)
  expect_identical(capture.output(print(r)),
                   capture.output(print(unclass(r))))
})

test_that("glsmch() checks level and sim, and draws without a seed", {
  set.seed(1)
  k <- matrix(rnorm(15, 5, 0.1), 5)
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(glsmch(k, k[1:3, ] + 0.01, level = 1),
    "`level` must be one number strictly between 0 and 1")
  e(glsmch(k, k[1:3, ] + 0.01, sim = list(nsim = 5)),
    "`sim` must be a list holding `v`, a covariance matrix")
  set.seed(4)
  s <- glsmch(k, k[1:3, ] + 0.01,
              sim = list(v = diag(0.01, 3), nsim = 20, delta = c(0, 0.3)))
  expect_identical(s$rate$delta, c(0, 0.3))
  expect_true(all(s$rate$rate >= 0 & s$rate$rate <= 1))
  expect_identical(capture.output(print(s)),
                   capture.output(print(unclass(s))))
})
