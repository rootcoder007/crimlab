# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# bayord(), gaopt() and gasel(), fmreg() and clgt(): prints, plots and
# the checks not reached elsewhere; the neighbour pairs of R/lan.R

test_that("print.bayord names the family and divergent draws", {
  b <- structure(list(fit = c(chains = 2, iter = 10, warm = 5, acc = 0.5,
                              div = 3),
                      fam = "cum", n = 12, lev = c("a", "b", "c"),
                      coef = data.frame(term = "x", est = 1)),
                 class = "bayord")
  out <- capture.output(v <- print(b))
  expect_identical(v, b)
  expect_match(out[1L], "^bayord: cumulative logit, 12 rows, 3 levels; ")
  expect_match(out[1L], ", 3 divergent$")
  b$fam <- "acat"
  b$fit[["div"]] <- 0
  out <- capture.output(print(b))
  expect_match(out[1L], "^bayord: adjacent-category logit, .*acceptance 0.5$")
})

test_that("a unit cannot be its own neighbour", {
  w <- list(n = 3, i = c(1, 2), j = c(1, 3), w = c(1, 1))
  expect_error(.lanw(w, 3L, "f"),
               "a unit cannot be its own neighbour in `w`", fixed = TRUE)
})

test_that("gaopt() needs one number from `f`; prints of both searches", {
  expect_error(gaopt(function(c) c, 2, maxgen = 2, popsize = 4),
               "`f` must return one number", fixed = TRUE)
  g <- gaopt(function(c) -sum((c - 0.3)^2), 2, "real", lo = c(0, 0),
             hi = c(1, 1), popsize = 10, maxgen = 3, seed = 1)
  out <- capture.output(v <- print(g))
  expect_identical(v, g)
  expect_match(out, "^Genetic algorithm: best .* after 3 generations$")
  set.seed(4)
  x <- matrix(rnorm(120), 40)
  y <- x[, 1] + rnorm(40, sd = 0.1)
  expect_error(gasel(matrix("a", 4, 2), 1:4), "`x` must be numeric",
               fixed = TRUE)
  s <- gasel(as.data.frame(x), y, popsize = 6, maxgen = 3, stall = 2,
             seed = 4)
  expect_output(print(s), "^Genetic selection: ")
  s$sel <- stats::setNames(integer(0), character(0))
  expect_output(print(s), "0 predictors \\(none\\)")
})

test_that("fmreg() refuses images above 4096 and plots three panels", {
  expect_error(fmreg(matrix(0, 4097, 2), matrix(0, 4097, 2)),
               "the images are too large (side above 4096)", fixed = TRUE)
  a <- outer(1:16, 1:16, function(i, j) sin(i / 3) + cos(j / 4))
  r <- fmreg(a, a, na = 16, nr = 16)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(r), r)
})

test_that("clgt() needs a data frame, warns without convergence, prints", {
  set.seed(1)
  d <- expand.grid(alt = 1:3, case = 1:40)
  d$dist <- runif(nrow(d), 0, 5)
  u <- -0.8 * d$dist - log(-log(runif(nrow(d))))
  d$y <- as.numeric(ave(u, d$case, FUN = function(v) v == max(v)))
  expect_error(clgt(as.list(d), "y", "dist", "case"),
               "`data` must be a data frame.", fixed = TRUE)
  expect_warning(clgt(d, "y", "dist", "case", maxit = 1),
                 "clgt: no convergence in 1 steps.", fixed = TRUE)
  r <- clgt(d, "y", "dist", "case")
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^Conditional logit: 40 cases, 120 alternatives; ")
})
