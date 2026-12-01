# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# locqt(), gform(), erlstf(), curepl() and adlas(): the prints and plots
# not reached elsewhere, and the argument checks in their own words

cvlm3 <- function() {
  matrix(c(30, 10, 5, 20, 40, 15, 10, 10, 60), 3, byrow = TRUE,
         dimnames = list(c("A", "B", "C"), c("theft", "assault", "burg")))
}

test_that("print.locqt names its base and the events left out", {
  m <- cvlm3()
  r <- locqt(m, ref = c(0.5, 0.3, 0.2))
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "; reference shares from `ref`$")
  p <- locqt(m, pop = c(100, 200, 300))
  expect_match(capture.output(print(p))[1L], "shares of `pop`$")
  a <- c("A", "A", "B", NA, "B")
  k <- locqt(a, type = c("x", "y", "x", "y", "y"))
  out <- capture.output(print(k))
  expect_match(out[1L], "events$")
  expect_identical(out[2L], "1 events left out for a missing label")
})

test_that("locqt() reads a numeric data frame and refuses the rest", {
  m <- cvlm3()
  d <- as.data.frame(m)
  expect_identical(unname(locqt(d)$lq), unname(locqt(m)$lq))
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(locqt(data.frame(a = c("x", "y"))),
    "`area` as a data frame must hold numeric columns only")
  e(locqt(c(NA, NA), type = c("x", "y")), "there are no events")
})

test_that("gform() checks its data and prints refused bootstraps", {
  set.seed(2)
  x <- matrix(rnorm(40), 20)
  d <- rep(0:1, 10) == 1
  y <- x[, 1] + d + rnorm(20)
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(gform(as.character(y), d, x), "`y` must be numbers")
  e(gform(y, d[-1L], x), "`d` must be 0 and 1, one per `y`, 20")
  e(gform(replace(y, 1L, Inf), d, x), "`y` and `x` must be finite")
  r <- gform(y, d, as.data.frame(x), reps = 0)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^gform: parametric g-formula, gauss outcome model$")
  g <- gform(y, d, x, est = "gest", int = TRUE, reps = 0)
  r$fail <- 3
  expect_output(print(r), "3 bootstrap samples refused")
  expect_output(print(g), "structural nested mean model, with products")
})

test_that("print.erlstf shows the target by service level or delay", {
  lam <- c(20, 40, 30)
  s <- erlstf(lam, mu = 15, tgt = 0.8, t = 0.1)
  out <- capture.output(v <- print(s))
  expect_identical(v, s)
  expect_match(out[1L], "target sl >= 0.8 within t = 0.1; ")
  p <- erlstf(lam, mu = 15, tgt = 0.2, by = "pw")
  expect_match(capture.output(print(p))[1L], "target pw <= 0.2; ")
})

test_that("curepl() checks x, adjusts a constant x, and plots", {
  y <- c(3, 5, 4, 6, 2)
  mu <- c(4, 4, 4, 4, 4)
  expect_error(curepl(y, mu, x = 1:3),
               "`x` must have one value per value of `y`, 5", fixed = TRUE)
  r <- curepl(y, mu, x = rep(1, 5), adj = TRUE)
  expect_identical(r$cum, cumsum(y - mu) - (y - mu)[1L])
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  k <- curepl(y, mu)
  expect_identical(plot(k), k)
})

test_that("adlas() checks x, warns without convergence, prints and plots", {
  set.seed(3)
  x <- matrix(rnorm(200), 50)
  y <- x[, 1] - x[, 2] + rnorm(50)
  expect_error(adlas(matrix("a", 5, 2), 1:5), "`x` must be numeric",
               fixed = TRUE)
  expect_warning(adlas(x, y, nlam = 5, fold = 0, maxit = 1),
                 "adlas: no convergence in 1 passes", fixed = TRUE)
  f <- adlas(as.data.frame(x), y, nlam = 10, fold = 5)
  expect_output(expect_invisible(print(f)), "; CV minimum at lambda ")
  expect_error(predict(f, x[, 1:2]), "`newx` must have the 4 columns of `x`",
               fixed = TRUE)
  g <- adlas(x, y, nlam = 10, fold = 0)
  expect_false(grepl("CV minimum", capture.output(print(g)), fixed = TRUE))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(f), f)
  expect_identical(plot(g), g)
})
