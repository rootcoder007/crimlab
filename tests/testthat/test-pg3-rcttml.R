# The TMLE of the rcttml() help page by an independent glm() route.

test_that("rcttml() fluctuation, effect and IC follow the help", {
  set.seed(3)
  n <- 80
  dd <- data.frame(x = rnorm(n), d = rbinom(n, 1, 0.5))
  dd$y <- 1 + dd$x + 0.7 * dd$d + rnorm(n)
  r <- rcttml(dd, "y", "d", "x")
  m <- lm(y ~ d + x, dd)
  q1 <- predict(m, transform(dd, d = 1))
  q0 <- predict(m, transform(dd, d = 0))
  expect_equal(r$tab$est[2], mean(q1 - q0), tolerance = 1e-10)
  l <- min(dd$y)
  u <- max(dd$y)
  ys <- (dd$y - l) / (u - l)
  cl <- function(q) pmin(1 - 0.005, pmax(0.005, (q - l) / (u - l)))
  s1 <- cl(q1)
  s0 <- cl(q0)
  g <- mean(dd$d)
  H <- dd$d / g - (1 - dd$d) / (1 - g)
  qd <- ifelse(dd$d == 1, s1, s0)
  fit <- suppressWarnings(glm(ys ~ -1 + H, offset = qlogis(qd),
                              family = binomial(), control =
                                glm.control(epsilon = 1e-14, maxit = 100)))
  eps <- unname(coef(fit))
  expect_equal(r$eps, eps, tolerance = 1e-8)
  t1 <- plogis(qlogis(s1) + eps / g)
  t0 <- plogis(qlogis(s0) - eps / (1 - g))
  psi <- mean(t1 - t0)
  ic <- H * (ys - ifelse(dd$d == 1, t1, t0)) + t1 - t0 - psi
  expect_equal(r$tab$est[1], (u - l) * psi, tolerance = 1e-8)
  expect_equal(r$tab$se[1], (u - l) * sd(ic) / sqrt(n), tolerance = 1e-8)
  a <- dd$d == 1
  expect_equal(r$tab$se[3], sqrt(var(dd$y[a]) / sum(a) +
                                   var(dd$y[!a]) / sum(!a)), tolerance = 1e-12)
})
