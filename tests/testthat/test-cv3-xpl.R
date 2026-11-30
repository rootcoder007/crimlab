set.seed(41)
n <- 30
x <- cbind(a = rnorm(n), b = runif(n))
f <- function(m) drop(m %*% c(1.5, -2))
y <- f(x) + rnorm(n, sd = 0.3)

test_that("the explainers print a header and return invisibly", {
  r <- xpimp(x, f, y, nrep = 2, ratio = TRUE)
  expect_output(v <- print(r), "2 shuffles per column; loss se \\(ratio\\)")
  expect_identical(v, r)
  expect_output(print(xpimp(x, f, y, nrep = 2)), "\\(increase\\)")
  p <- xppdp(x, f, "a", grid = 3)
  expect_output(v <- print(p), "partial dependence on a, averaged over 30")
  expect_identical(v, p)
  cp <- xpcp(x, f, "b", grid = 4)
  expect_output(v <- print(cp), "profiles of 1 row\\(s\\) over 4 values of b")
  expect_identical(v, cp)
  al <- xpale(x, f, "a", nbin = 3)
  expect_output(v <- print(al), "accumulated local effects of a over 3")
  expect_identical(v, al)
  sh <- xpshap(x, f, nsamp = 5)
  expect_output(v <- print(sh), "sampling Shapley values, 5 samples each")
  expect_identical(v, sh)
})

test_that("xpale refuses too many bins", {
  expect_error(xpale(x, f, "a", nbin = 67108865),
               "`nbin` must be at most 67108864")
})

test_that("xpimp by group orders a factor by its levels", {
  g <- factor(rep(c("hi", "lo"), length.out = n), levels = c("lo", "hi"))
  r <- xpimp(x, f, y, nrep = 2, by = g)
  expect_identical(unique(r$byimp$grp), c("lo", "hi"))
})

test_that("xgbst checks `y` and plots its loss", {
  expect_error(xgbst(x, y[-1L], ntree = 2),
               "`y` must have one value per row of `x`, 30")
  b <- xgbst(x, y, ntree = 3)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(b), b)
})

test_that("svmkr takes `gamma` and warns when it stops early", {
  k <- factor(ifelse(x[, 1L] + rnorm(n) > 0, "u", "v"))
  a <- svmkr(x, k, gamma = 0.5)
  expect_identical(a$gamma, 0.5)
  expect_warning(svmkr(x, k, cost = 100, maxit = 1), "did not converge in 1")
})

test_that("svrfit takes a data frame and predicts with each kernel", {
  d <- as.data.frame(x)
  expect_error(svrfit(matrix("a", 3, 1), 1:3), "`x` must be numeric")
  for (k in c("linear", "polynomial")) {
    s <- svrfit(d, y, kern = k, newx = x[1:3, ])
    expect_equal(predict(s, x[1:3, ]), s$pred, tolerance = 1e-8)
  }
  expect_null(svrfit(x, y)$pred)
})
