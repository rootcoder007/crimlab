test_that("ccepnl names a period left with one unit by the adjustment", {
  set.seed(9)
  g <- expand.grid(time = seq_len(30), unit = seq_len(12))
  f <- rnorm(30)
  g$x <- rnorm(nrow(g)) + f[g$time]
  g$y <- 0.5 * g$x + f[g$time] * rnorm(12)[g$unit] + rnorm(nrow(g))
  # unit 2 starts in period 2, the only other unit there; its first
  # period drops in the recursive mean adjustment
  h <- g[!((g$time == 1 & g$unit == 2) | (g$time == 2 & g$unit > 2)), ]
  expect_error(ccepnl(h$y, h["x"], h$unit, h$time, bias = "rma", ylag = 1),
               "after the recursive mean adjustment period 2 has fewer")
})

test_that("ccepnl with pvar bsw refuses a factor equal to an average", {
  set.seed(9)
  g <- expand.grid(time = seq_len(15), unit = seq_len(12))
  f <- rnorm(15)
  g$x <- rnorm(nrow(g)) + f[g$time]
  g$y <- 0.5 * g$x + f[g$time] * rnorm(12)[g$unit] + rnorm(nrow(g))
  fc <- cbind(fc = 2 * ave(g$y, g$time) + 1)
  expect_error(ccepnl(g$y, g["x"], g$unit, g$time, fac = fc, pool = TRUE,
                      pvar = "bsw"),
               "the columns of the averages and observed factors")
})

test_that("ppmlcf nb refuses counts without overdispersion", {
  set.seed(62)
  n <- 240
  d <- data.frame(city = rep(1:80, 3), yr = rep(1:3, each = 80))
  d$dist <- runif(80, 0, 5)[d$city]
  d$lead <- 1.5 - 0.3 * d$dist + rnorm(n, 0, 0.3)
  d$hom <- rbinom(n, 1, 0.5)
  # the few-clusters warning comes first; the refusal is the point
  expect_error(suppressWarnings(
    ppmlcf(d, "hom", "lead", "dist", fe = "yr", family = "nb",
           se = "naive")
  ),
               "theta has no finite estimate")
})

test_that("dirsim refuses a draw past the cell limit before making it", {
  expect_error(dirsim(5e7, c(1, 1)),
               "`n` times the number of parts must be at most 67108864")
})

test_that("krrfit checks newx, sigma and degree in the kernel", {
  set.seed(2)
  x <- matrix(runif(10))
  y <- rnorm(10)
  expect_error(krrfit(x, y, lambda = 1, newx = matrix(1, 2, 2)),
               "`newx` must have the 1 columns of `x`")
  expect_error(krrfit(x, y, lambda = 1, sigma = -1),
               "`sigma` must be one number of at least 0")
  expect_error(krrfit(x, y, lambda = 1, degree = 0, kern = "anova"),
               "`degree` must be one whole number of at least 1")
})

test_that("marsfit takes a penalty and refuses a negative one", {
  set.seed(1)
  x <- matrix(runif(60), 30)
  y <- x[, 1] + rnorm(30, sd = 0.1)
  m2 <- marsfit(x, y, penalty = 2)
  m9 <- marsfit(x, y, penalty = 1e6)
  expect_s3_class(m2, "marsfit")
  # a huge penalty per knot keeps no more terms than penalty 2
  expect_lte(length(coef(m9)), length(coef(m2)))
  expect_error(marsfit(x, y, penalty = -2),
               "`penalty` must be one number of at least 0")
})

test_that("trcprog wants whole counts; limfrom reads text with NA", {
  expect_error(trcprog(done = c(2.5, 6, 9, 13), yearend = 2016:2019),
               "`done` must be whole numbers")
  r <- limfrom(est = c("10", NA), se = 1)
  expect_identical(r$estimate, c(10, NA))
  # computed in C++ and in R: a compiler that fuses a product and a sum
  # (arm64) changes the last bit, so to 4 eps, not identical
  expect_equal(r$lower[1], 10 - stats::qnorm(0.975),
               tolerance = 4 * .Machine$double.eps)
  expect_true(is.na(r$lower[2]))
})
