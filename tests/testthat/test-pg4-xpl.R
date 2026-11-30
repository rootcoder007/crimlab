# The explanation, crosswalk and summary pages recomputed in R.

pg4f <- function(m) 1 + 2 * m[, 1] - m[, 2] + 0.5 * m[, 1] * m[, 3]

test_that("xppdp() and xpcp() are the averages and profiles of their help", {
  set.seed(1)
  x <- matrix(rnorm(60), 20)
  p <- xppdp(x, pg4f, v = 1, grid = 5)
  expect_output(print(p))
  expect_no_error(drw(plot(p)))
  pd <- vapply(p$pd$grid, function(g) {
    m <- x
    m[, 1] <- g
    mean(pg4f(m))
  }, FUN.VALUE = 0)
  expect_equal(p$pd$pd, pd, tolerance = 1e-12)
  cp <- xpcp(x, pg4f, v = 2, newx = x[3:4, ], grid = 4)
  pr <- vapply(cp$grid, function(g) {
    m <- x[3:4, ]
    m[, 2] <- g
    pg4f(m)
  }, FUN.VALUE = numeric(2))
  expect_equal(unname(cp$prof), unname(pr), tolerance = 1e-12)
  expect_equal(cp$pred, pg4f(x[3:4, ]), tolerance = 1e-12)
})

test_that("xpale() bin effects, xpimp() and xpshap() on an unused input", {
  set.seed(2)
  x <- matrix(rnorm(90), 30)
  a <- xpale(x, pg4f, v = 2, nbin = 4)
  expect_output(print(a))
  # f is linear in input 2 with slope -1: each bin's effect is -(width)
  expect_equal(a$bins$eff, -(a$bins$hi - a$bins$lo), tolerance = 1e-12)
  f2 <- function(m) 3 * m[, 1]
  y <- f2(x) + rnorm(30)
  im <- xpimp(x, f2, y, nrep = 3, seed = 1)
  expect_output(print(im))
  expect_equal(im$imp$imp[2:3], c(0, 0), tolerance = testthat_tolerance())
  expect_equal(im$base, mean((y - f2(x))^2), tolerance = 1e-12)
  sh <- xpshap(x, f2, newx = x[1, , drop = FALSE], nsamp = 50, seed = 1)
  expect_output(print(sh))
  expect_equal(unname(sh$phi[1, 2:3]), c(0, 0),
      tolerance = testthat_tolerance())
  expect_equal(sh$base, mean(f2(x)), tolerance = 1e-12)
})

test_that("bndxw() and synexp() follow their formulas", {
  r <- bndxw(from = c("a", "a", "b"), to = c("X", "Y", "Y"),
             x = c(10, 5, 4, 1), unit = c("a", "b", "a", "z"),
             w = c(0.7, 0.3, 1))
  ex <- c(X = 0.7 * 14, Y = 0.3 * 14 + 5)
  expect_equal(r$tab$value[match(names(ex), r$tab$to)], unname(ex),
               tolerance = 1e-12)
  expect_equal(r$lost, 1, tolerance = testthat_tolerance())
  set.seed(3)
  x <- matrix(rnorm(200), 100)
  y <- rbinom(100, 1, plogis(0.3 + x[, 1]))
  ax <- matrix(c(0, 0.5, -0.2, 0.1), 2)
  s <- synexp(y, x, ax, pop = c(1000, 500))
  f <- glm(y ~ x, family = binomial)
  rt <- plogis(drop(cbind(1, ax) %*% coef(f)))
  expect_equal(s$areas$rate, rt, tolerance = 1e-8)
  expect_equal(s$total, sum(rt * c(1000, 500)), tolerance = 1e-6)
})

test_that("yoysmry() total and compound growth are those of its help", {
  n <- c(812, 845, 790, 901, 954, 120, 131, 98, 105, 140)
  d <- data.frame(year = rep(2019:2023, 2),
                  offence = rep(c("Assault", "Robbery"), each = 5), n = n)
  s <- yoysmry(yoypx(d$n, d$year, d$offence))
  expect_equal(s$totalpct, 100 * (c(954 / 812, 140 / 120) - 1),
               tolerance = 1e-12)
  expect_equal(s$cagrpct, 100 * (c(954 / 812, 140 / 120)^(1 / 4) - 1),
               tolerance = 1e-12)
  expect_equal(s$up, c(3, 3), tolerance = testthat_tolerance())
})
