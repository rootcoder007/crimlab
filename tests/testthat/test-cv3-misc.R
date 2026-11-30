test_that("gtwreg refuses a grid with no finite criterion", {
  set.seed(2)
  u <- c(0, 1, 2, 0, 1, 2)
  v <- c(0, 0, 0, 1, 1, 1)
  x <- cbind(x = rnorm(6))
  y <- rnorm(6)
  # with h = 0.8 each local fit has too few effective rows for the AICc
  expect_error(gtwreg(y, x, u, v, h = 0.8, crit = "aicc"),
               "no bandwidth gives a finite `aicc`")
  r <- gtwreg(y, x, u, v, h = c(0.8, 3), crit = "aicc")
  expect_true(is.nan(r$grid$aicc[1L]))
  expect_true(is.finite(r$grid$aicc[2L]))
})

test_that("gtwreg checks `x`, the constant and `t`", {
  u <- c(0, 1, 2, 0, 1, 2)
  v <- c(0, 0, 0, 1, 1, 1)
  y <- c(1, 3, 2, 5, 4, 6)
  expect_error(gtwreg(y, cbind(c(1, NA, 3, 4, 5, 6)), u, v, h = 3),
               "`x` must be finite numbers, one row per value of `y`")
  expect_error(gtwreg(y, NULL, u, v, h = 3, cons = FALSE),
               "the model needs `x` or `cons = TRUE`")
  expect_error(gtwreg(y, cbind(1:6), u, v, t = 1:3, h = 3),
               "`t` must have one value per value of `y`")
})

test_that("lftab gives an infinite median when half never fails", {
  f <- lftab(c(0, 1, 2, 3), q = c(0.1, 0.1, 0.1))
  expect_identical(f$median, Inf)
  expect_true(all(f$tab$surv > 0.5))
})

test_that("rndtst gives a one-sided rank interval open above", {
  z <- rep(0:1, 6)
  y <- c(3, 5, 1, 6, 2, 8, 4, 9, 0, 7, 2.5, 6.5)
  r <- rndtst(y, z, stat = "rank", alt = "greater", nperm = 500, seed = 1)
  expect_identical(r$tab$hi, Inf)
  expect_true(is.finite(r$tab$lo))
})

test_that("tabrpt prints the group check and short trends", {
  d <- data.frame(year = c(2019:2023, 2022:2023),
                  svc = rep(c("A", "B"), c(5, 2)),
                  n = c(120, 131, 98, 105, 140, 30, 28))
  r <- tabrpt(d, "n", "year", by = "svc")
  expect_output(v <- print(r), "groups: ")
  expect_identical(v, r)
  expect_output(print(r), "trend B: too short to test")
})

set.seed(9)
n <- 80
td <- data.frame(age = rnorm(n, 35, 10))
td$s <- rep(0:1, n / 2)
td$t <- ifelse(td$s == 1, rep(0:1, each = 2, length.out = n), NA)
td$y <- ifelse(td$s == 1, 0.5 * td$t + rnorm(n), NA)
td$lab <- "a"

test_that("trnsp checks the columns it reads in the trial", {
  expect_error(trnsp(td, NULL, "t", "s", "age"),
               "`y` must name columns of `data`, got NULL")
  expect_error(trnsp(td, 1, "t", "s", "age"), "`y` must name columns")
  expect_error(trnsp(td, c("y", "t"), "t", "s", "age"),
               "`y` must name 1 column\\(s\\)")
  expect_error(trnsp(td, "lab", "t", "s", "age"),
               "column `lab` must be numeric, got character")
  e <- td
  e$s <- e$s * 2
  expect_error(trnsp(e, "y", "t", "s", "age"),
               "column `s` must hold 0 or 1")
  e <- td
  e$t[e$s == 1][1L] <- 2
  expect_error(trnsp(e, "y", "t", "s", "age"),
               "column `t` must hold 0 or 1 in the trial")
  expect_error(trnsp(td, "y", "t", "s", "age", trim = 0.5),
               "`trim` must be below 0.5")
})

test_that("trnsp prints the generalised effect", {
  r <- trnsp(td, "y", "t", "s", "age", target = "generalize", nboot = 5,
             seed = 1)
  expect_output(v <- print(r), "generalised to all rows, 5 bootstrap")
  expect_identical(v, r)
})
