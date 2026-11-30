# Reference values of tests/testthat/test-lrnk.R: e1071::svm() (radial,
# gamma 0.5, cost 2, unscaled, two class weightings) on kdat() of the
# test file (taken from it unchanged): decision values, rho and support
# vectors; and nnet::nnet() (3 hidden units, decay 0.05, 200 iterations)
# from two stored starting weights on the data of the test "mlpfit: the
# objective, its gradient and nnet". From the package root:
#   Rscript dev/ref/lrnk.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- c("e1071", "nnet")
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-lrnk.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("kdat"))) eval(e)
}
d <- kdat()
svm <- lapply(list(c(a = 1, b = 1), c(a = 1, b = 4)), function(cw) {
  e <- e1071::svm(d$x, d$y, scale = FALSE, kernel = "radial", gamma = 0.5,
                  cost = 2, tolerance = 1e-8, class.weights = cw)
  de <- attr(predict(e, d$x, decision.values = TRUE), "decision.values")
  list(dec = unname(de[, 1]), rho = e$rho, sv = sort(as.integer(e$index)))
})
set.seed(1)
n <- 80
x <- matrix(round(rnorm(n * 3), 3), n)
yb <- rbinom(n, 1, plogis(x[, 1] - x[, 2]^2))
yc <- round(sin(x[, 1]) + x[, 2] + rnorm(n, sd = 0.2), 3)
W <- rep(c(1, 2), n / 2)
invisible(runif(16, -0.5, 0.5))
mlp <- lapply(1:2, function(s) {
  w0 <- runif(16, -0.5, 0.5)
  e <- nnet::nnet(x, yb, size = 3, Wts = w0, decay = 0.05, entropy = TRUE,
                  trace = FALSE, weights = W, maxit = 200)
  ec <- nnet::nnet(x, yc, size = 3, Wts = w0, decay = 0.05, linout = TRUE,
                   trace = FALSE, maxit = 200)
  list(w0 = w0, wts = e$wts, fit = drop(fitted(e)), value = ec$value)
})
put(list(inp = c(sum(d$x), sum(x), sum(yb)), svm = svm, mlp = mlp),
    "lrnk", need)
