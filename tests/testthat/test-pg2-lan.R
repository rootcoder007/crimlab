# The formulas of the help pages of R/lan.R and R/learn.R, computed from
# their definitions in plain R and compared with the functions.

test_that("lgtreg() is the logistic maximum likelihood fit; goprob() on it", {
  set.seed(3)
  x <- cbind(a = rnorm(200), b = rbinom(200, 1, 0.5))
  y <- rbinom(200, 1, plogis(-0.3 + 0.8 * x[, 1] + 0.5 * x[, 2]))
  f <- lgtreg(x, y)
  g <- stats::glm(y ~ x, family = binomial)
  expect_equal(unname(f$coef), unname(stats::coef(g)), tolerance = 1e-8)
  expect_equal(unname(f$se), unname(sqrt(diag(stats::vcov(g)))),
               tolerance = 1e-6)
  at <- data.frame(a = c(0, 1), b = c(0, 1))
  p <- goprob(f, at, x = x)
  eta <- stats::coef(g)[1] + c(0, sum(stats::coef(g)[2:3]))
  pr <- p$prob$p[p$prob$lev == "1"]
  expect_equal(pr, unname(plogis(eta)), tolerance = 1e-8)
})

test_that("acatlg() has the estimates of gologt(fam = 'acat')", {
  set.seed(8)
  n <- 300
  d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
  d$risk <- sample(1:3, n, TRUE)
  a <- acatlg(d, "risk", c("race", "age"))
  g <- gologt(d, "risk", c("race", "age"), fam = "acat")
  expect_equal(a$coef$est, g$coef$est, tolerance = 1e-6)
})

test_that("lmspd() LM error statistic", {
  set.seed(4)
  n <- 30
  x <- rnorm(n)
  y <- 1 + x + rnorm(n)
  w <- matrix(0, n, n)
  for (i in 1:(n - 1)) w[i, i + 1] <- w[i + 1, i] <- 1
  w <- w / rowSums(w)
  r <- lmspd(y, x, w)
  e <- stats::residuals(stats::lm(y ~ x))
  s2 <- sum(e^2) / n
  tt <- sum(diag(crossprod(w) + w %*% w))
  de <- drop(t(e) %*% w %*% e) / s2
  expect_equal(r$lm$stat[r$lm$test == "lmerr"], de^2 / tt, tolerance = 1e-10)
})

test_that("enpath() with no penalty is least squares", {
  set.seed(5)
  x <- matrix(rnorm(300), 100, 3)
  y <- drop(x %*% c(1, -1, 0.5)) + rnorm(100)
  e <- enpath(x, y, lambda = 0, tol = 1e-14, maxit = 1e5)
  expect_error(drw(plot(e)), "no positive `lambda`")
  b <- stats::coef(stats::lm(y ~ x))
  expect_equal(unname(drop(e$beta)), unname(b[-1]), tolerance = 1e-6)
})
