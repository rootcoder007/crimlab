# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# exposure and crime (R/apx.R): the prints of each kind of fit, the
# default clusters of two-way errors, the Driscoll-Kraay lag, the
# small-sample factors, a draw without a generator state, the refusals

cvpan <- function() {
  set.seed(11)
  nu <- 10L
  nt <- 12L
  n <- nu * nt
  d <- data.frame(unit = rep(seq_len(nu), each = nt),
                  day = rep(seq_len(nt), nu))
  a <- rnorm(nu, 0, 0.5)
  d$z1 <- rnorm(n)
  d$z2 <- rnorm(n)
  d$w <- rnorm(n)
  d$x <- 0.8 * d$z1 - 0.5 * d$z2 + 0.3 * d$w + a[d$unit] + rnorm(n, 0, 0.5)
  d$pop <- round(runif(nu, 500, 5000))[d$unit]
  d$y <- rpois(n, d$pop / 1000 * exp(0.2 * d$x + 0.1 * d$w + a[d$unit]))
  d$yl <- 1 + 0.5 * d$x + 0.2 * d$w + a[d$unit] + rnorm(n)
  d
}

test_that("print.ivfe names least squares and two-stage least squares", {
  d <- cvpan()
  f <- ivfe(d, "yl", x = "w", fe = c("unit", "day"))
  out <- capture.output(v <- print(f))
  expect_identical(v, f)
  expect_match(out[1L], "^ivfe: least squares, ")
  g <- ivfe(d, "yl", endo = "x", inst = "z1", x = "w", fe = c("unit", "day"))
  expect_output(print(g), "^ivfe: two-stage least squares, ")
})

test_that("print.ppmlcf names the family and the method", {
  d <- cvpan()
  f <- ppmlcf(d, "y", endo = "x", inst = "z1", x = "w", fe = "unit",
              expo = "pop", se = "naive")
  expect_output(expect_invisible(print(f)), "^ppmlcf: Poisson control")
  set.seed(4)
  d$y <- stats::rnbinom(nrow(d), size = 0.8, mu = 3)
  g <- suppressWarnings(ppmlcf(d, "y", endo = "x", inst = "z1", x = "w",
                               fe = "unit", se = "naive", family = "nb"))
  expect_output(print(g), "^ppmlcf: negative binomial control function")
  h <- ppmlcf(d, "y", endo = "x", inst = "z1", x = "w", fe = "unit",
              expo = "pop", se = "naive", how = "plug")
  expect_output(print(h), "^ppmlcf: Poisson plug-in")
})

test_that("expgmm: either residual, one or two effects, either factor", {
  d <- cvpan()
  f <- expgmm(d, "y", endo = "x", inst = c("z1", "z2"), x = "w",
              fe = c("unit", "day"), se = "hc1")
  expect_output(print(f), "multiplicative residual")
  g <- expgmm(d, "y", endo = "x", inst = c("z1", "z2"), x = "w",
              fe = "unit", err = "add", se = "hc1", ssc = "none")
  expect_output(expect_invisible(print(g)), "additive residual")
  h <- expgmm(d, "y", endo = "x", inst = c("z1", "z2"), x = "w",
              fe = "unit", err = "add", se = "hc1", ssc = "G")
  expect_identical(g$coef$est, h$coef$est)
  expect_true(all(h$coef$se > g$coef$se))
})

test_that("two-way errors cluster by the effects when `clus` is not given", {
  d <- cvpan()
  f <- ppmlfe(d, "y", "x", fe = c("unit", "day"), expo = "pop",
              se = "twoway")
  g <- ppmlfe(d, "y", "x", fe = c("unit", "day"), expo = "pop",
              se = "twoway", clus = c("unit", "day"))
  expect_identical(f$coef$se, g$coef$se)
  h <- ivfe(d, "yl", x = "w", fe = c("unit", "day"), se = "twoway")
  k <- ivfe(d, "yl", x = "w", fe = c("unit", "day"), se = "twoway",
            clus = c("unit", "day"))
  expect_identical(h$coef$se, k$coef$se)
  for (s in c("nk", "none")) {
    e <- ppmlfe(d, "y", "x", fe = c("unit", "day"), expo = "pop",
                se = "twoway", twc = "each", ssc = s)
    expect_true(all(is.finite(e$coef$se)))
  }
})

test_that("Driscoll-Kraay errors choose their own lag", {
  d <- cvpan()
  f <- ivfe(d, "yl", x = "w", fe = "unit", se = "dk", time = "day")
  expect_true(is.finite(f$coef$se))
  expect_gt(f$coef$se, 0)
})

test_that("a seeded bootstrap leaves no generator state behind", {
  d <- cvpan()
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = env, inherits = FALSE)
  # the generator state as it was, whatever the test does
  on.exit(if (had) {
    assign(".Random.seed", old, envir = env)
  } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
    rm(".Random.seed", envir = env)
  })
  if (had) rm(".Random.seed", envir = env)
  f <- ivfe(d, "yl", x = "w", fe = "unit", se = "boot", nboot = 5, seed = 3)
  expect_false(exists(".Random.seed", envir = env, inherits = FALSE))
  expect_true(is.finite(f$coef$se))
})

test_that("plcday() refuses shifts that are not numbers", {
  expect_error(plcday(cvpan(), "x", "unit", "day", shifts = "a", y = "y",
                      x = "x", fe = "unit"),
               "`shifts` must be distinct whole numbers of days other than 0",
               fixed = TRUE)
})

test_that("updwn() keys its cells by area when `area` is given", {
  set.seed(5)
  a <- data.frame(area = 1:20, ax = runif(20, 0, 5000),
                  ay = rep(c(-800, 800), 10))
  d <- merge(a, data.frame(day = 1:40))
  d$wind <- runif(40, 0, 360)[d$day]
  d$crimes <- rpois(nrow(d), 3)
  road <- data.frame(x0 = 0, y0 = 0, x1 = 5000, y1 = 0)
  r <- updwn(d, "crimes", "ax", "ay", "day", "wind", road, area = "area")
  s <- updwn(d, "crimes", "ax", "ay", "day", "wind", road)
  expect_identical(r$coef$est, s$coef$est)
  k <- updwn(d, "crimes", "ax", "ay", "day", "wind", road, area = "area",
             agg = FALSE)
  expect_true(is.finite(k$coef$est))
  expect_gt(k$n, r$n)
})
