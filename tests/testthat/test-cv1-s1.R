# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# mcnnm(), jdgdm(), co2fp(), the helpers of esta.R, the cyclic Erlang
# plot and dstfit(): checks, branches and print arms not reached elsewhere

test_that("mcnnm() refuses small or empty panels, takes logical trt", {
  p <- expand.grid(unit = 1:2, time = 1:2)
  expect_error(mcnnm(1:4, p$unit, p$time, c(0, 0, 0, 1)),
               "3 untreated cells cannot make 5 folds", fixed = TRUE)
  p <- expand.grid(unit = 1:4, time = 1:4)
  tr <- p$unit == 1 & p$time == 4
  expect_error(mcnnm(rep(0, 16), p$unit, p$time, tr, nfold = 2),
               "the untreated cells leave nothing to fit", fixed = TRUE)
  expect_error(mcnnm(rep(0, 16), replace(p$unit, 2, NA), p$time, tr),
               "`unit` and `time` must not be missing", fixed = TRUE)
  set.seed(1)
  y <- rnorm(16)
  expect_identical(mcnnm(y, p$unit, p$time, tr, lam = 0.1),
               mcnnm(y, p$unit, p$time, tr + 0, lam = 0.1))
})

test_that("jdgdm() takes imp, rmax and decision makers", {
  set.seed(12)
  n <- 300
  x <- runif(n)
  jh <- plogis(1 - 2 * x + rnorm(n, sd = 0.3))
  dm <- sample(letters[1:3], n, TRUE)
  rel <- runif(n) < jh
  y <- ifelse(rel, rbinom(n, 1, x), NA)
  r0 <- jdgdm(y, rel, x, jh, cells = 10, bins = 5)
  expect_identical(jdgdm(y, rel, x, jh, imp = x, cells = 10, bins = 5), r0)
  expect_error(jdgdm(y, rel, x, jh, cells = 10, bins = 5, rmax = c(1, 1)),
               "`rmax` must give one rate per bin", fixed = TRUE)
  r2 <- jdgdm(y, rel, x, jh, cells = 10, bins = 2, rmax = c(0.5, 0.6))
  expect_named(r2$c, c("cj", "cJ", "cG", "cd"))
  r3 <- jdgdm(y, rel, x, jh, cells = 10, bins = 5, dm = dm)
  expect_true(all(is.finite(r3$c)))
})

test_that("print.co2fp() shows RAPL, devices and the year", {
  fp <- co2fp(1 + 1, loc = "CA-ON", cpupwrw = 45, memgb = 8, usage = 0.5,
              mthd = "model")
  fp$method <- "rapl"
  expect_output(print(fp), "(measured, RAPL)", fixed = TRUE)
  expect_output(print(fp), "Ontario, 2024)", fixed = TRUE)
  dev <- data.frame(kind = "gpu", vendor = "example", name = "card 0",
                    watts = 120, energy = NA, how = "simulated reading")
  f2 <- co2fp(1 + 1, loc = 30, cpupwrw = 45, memgb = 8, mthd = "model",
              devices = dev)
  expect_output(print(f2), ", devices ", fixed = TRUE)
  expect_output(print(f2), "(user-supplied)", fixed = TRUE)
  expect_error(co2fp(1, loc = 30, cpupwrw = -1, memgb = 8, mthd = "model"),
               "`cpupwrw` must be a single positive number", fixed = TRUE)
  expect_error(co2fp(1, loc = 30, cpupwrw = 4, memgb = -8, mthd = "model"),
               "`memgb` must be a single non-negative number", fixed = TRUE)
})

test_that("the helpers of esta.R reach their rarer branches", {
  # a == 0: the one root -cc / b = 0.5
  r <- .estip(list(e = 1, c = 1, q = 1, v = 2), 1, 0)
  expect_identical(r, c(down = NA_real_, up = 0.5))
  expect_error(.esfit(cbind(a = 1:10, b = 2 * (1:10)), as.numeric(1:10),
                      rep(TRUE, 10), "gaussian", "f"),
               "`x` has columns that the others explain", fixed = TRUE)
  expect_error(.esnbm(cbind(1, 1:3), c(0, 1000), 0, "f"),
               "no fit: the estimates leave the finite range", fixed = TRUE)
  set.seed(2)
  y <- rnbinom(30, 2, mu = 3)
  mu <- rep(mean(y), 30)
  # curvature not negative: a unit step in the direction of the gradient
  expect_gte(.esnbg(-6, y, mu)[[2L]], 0)
  expect_identical(.esnbt(-6, y, mu), -5)
  # a Newton step of about -315 from t = 8 overshoots and is halved
  g <- .esnbg(8, y, mu)
  st <- .esnbt(8, y, mu) - 8
  expect_lt(abs(st), abs(g[[1L]] / g[[2L]]))
  expect_gte(.esnbll(8 + st, y, mu), .esnbll(8, y, mu))
})

test_that("plot.erlcyc() draws the target arrow and long hour axes", {
  e <- erlcyc(lam = c(10, 30, 20, 5), mu = 4, tgt = 0.2, cyc = 8)
  e$tgt <- 0.001
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- plot(e)
  expect_identical(dim(d), c(289L, 2L))
  # the lowest stretch stays far above a target of 0.001: the label sits
  # high and an arrow points down to the line
  w <- .erlcyl(d$t, d$pd, e$cyc, e$tgt)
  expect_gt(w[2L], e$tgt + 0.02 * max(pretty(c(0, d$pd))))
  graphics::plot.new()
  expect_null(.erlcyx(30))
  expect_null(.erlcyx(60))
  # no stretch below the target: the lowest one
  expect_identical(.erlcyl(0:9, rep(0.5, 10), 10, 0.1), c(0, 0.5))
})

test_that("dstfit() reports a family whose fit fails", {
  r <- dstfit(c(0, 1, 1, 1, 1, 0, 2), fams = "t", nboot = 0)
  expect_false(r$table$converged[r$table$family == "t"])
  o <- .dfone("t", c(0, 1, 1, 1, 1, 0, 2), .dfams())
  expect_null(o$p)
  expect_true(is.na(o$row$loglik))
})
