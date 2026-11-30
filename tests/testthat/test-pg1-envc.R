# The formulas of the envc pages, from their definitions.

test_that("lmdix: the logarithmic-mean contributions add to the change", {
  q <- cbind(p = c(100, 110, 80, 90), s = c(50, 50, 40, 44))
  r <- lmdix(c(20, 26, 10, 12), q, unit = rep(c("u", "v"), each = 2),
             time = c(1, 2, 1, 2))
  f0 <- c(20 / 100, 100 / 50, 50)
  f1 <- c(26 / 110, 110 / 50, 50)
  L <- (26 - 20) / (log(26) - log(20))
  d <- r$dec
  ct <- unlist(d[1, setdiff(names(d), c("unit", "from", "to", "y0", "y1",
                                        "dy"))])
  expect_equal(unname(ct), L * log(f1 / f0), tolerance = 1e-12)
  expect_equal(sum(ct), 6, tolerance = 1e-12)
})

test_that("fepnl: the within slope and the Jarque-Bera statistic", {
  set.seed(31)
  d <- expand.grid(t = 1:5, i = 1:10)
  d$x <- rnorm(50)
  d$y <- d$i + d$x * 0.8 + rnorm(50)
  r <- fepnl(d$y, data.frame(x = d$x), d$i, d$t)
  f <- lm(y ~ x + factor(i) + factor(t), data = d)
  expect_equal(r$coef$est, unname(coef(f)["x"]), tolerance = 1e-10)
  e <- r$resid
  m2 <- mean((e - mean(e))^2)
  sk <- mean((e - mean(e))^3) / m2^1.5
  ku <- mean((e - mean(e))^4) / m2^2
  expect_equal(unname(r$jb[["jb"]]), 50 / 6 * (sk^2 + (ku - 3)^2 / 4),
               tolerance = 1e-10)
})

test_that("pcdtst: CD of a balanced panel", {
  set.seed(32)
  m <- matrix(rnorm(40), 8, 5)
  x <- as.vector(m)
  r <- pcdtst(x, rep(1:5, each = 8), rep(1:8, 5))
  rh <- cor(m)
  s <- sum(rh[upper.tri(rh)])
  expect_equal(unname(r[["cd"]]), sqrt(2 * 8 / (5 * 4)) * s,
               tolerance = 1e-12)
})

test_that("olsdx: Durbin-Watson, studentised residuals, Cook, prediction", {
  set.seed(33)
  x <- data.frame(a = rnorm(25), b = rnorm(25))
  y <- 1 + x$a - x$b + rnorm(25)
  r <- olsdx(y, x, at = data.frame(a = 0.5, b = -1))
  f <- lm(y ~ a + b, data = x)
  e <- resid(f)
  expect_equal(unname(r$fit$dw), sum(diff(e)^2) / sum(e^2), tolerance = 1e-12)
  expect_equal(r$cases$sres, unname(rstandard(f)), tolerance = 1e-12)
  expect_equal(r$cases$cook, unname(cooks.distance(f)), tolerance = 1e-12)
  p <- predict(f, data.frame(a = 0.5, b = -1), se.fit = TRUE)
  expect_equal(r$pred$se, unname(p$se.fit), tolerance = 1e-12)
})
