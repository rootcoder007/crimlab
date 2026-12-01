set.seed(12)
kx <- cbind(a = runif(60), b = runif(60))
ky <- sin(3 * kx[, 1L]) + kx[, 2L] + rnorm(60, sd = 0.1)
kc <- factor(ifelse(kx[, 1L] + rnorm(60, sd = 0.2) > 0.5, "p", "q"))
gm <- gamfit(kx, ky, nseg = 5)
km <- knnfit(kx, kc, k = 3)
lm2 <- ldafit(kx, kc)

test_that("lrpk refuses kept models of another format", {
  g <- gm
  g$mdl$fmt <- "other"
  expect_error(predict(g, kx[1:2, ]), "`mdl` must be a kept model")
  g <- gm
  g$mdl$ver <- 2
  expect_error(predict(g, kx[1:2, ]), "format version 2; this crimlab reads")
  g <- gm
  g$mdl$kind <- "knnfit"
  expect_error(predict(g, kx[1:2, ]), "`mdl\\$kind` must be \"gamfit\"")
  g <- gm
  g$mdl$p <- 3
  expect_error(predict(g, kx[1:2, ]), "`newx` must have the 3 columns of `x`")
})

test_that("a kept gamfit is checked and refuses points out of range", {
  expect_identical(lrprd(gm$mdl, kx[1:3, ])$pred, predict(gm, kx[1:3, ]))
  expect_error(lrprd(gm$mdl, cbind(a = 2, b = 0.5)),
               "column 1 of `newx` lies outside the range of `x`")
  g <- gm$mdl
  g$nseg <- 200
  expect_error(lrprd(g, kx[1:2, ]), "do not agree")
  g <- gm$mdl
  g$Z <- NULL
  expect_error(lrprd(g, kx[1:2, ]))
})

test_that("a kept knnfit and ldafit check their parts", {
  k <- km$mdl
  k$K <- 1
  expect_error(lrprd(k, kx[1:2, ]), "`x`, `y`, `ctr`, `scl`, `k` and `K`")
  k <- km$mdl
  k$ctr <- NULL
  expect_error(lrprd(k, kx[1:2, ]))
  d <- lm2$mdl
  d$prior <- c(0.2, 0.3, 0.5)
  expect_error(lrprd(d, kx[1:2, ]), "do not match its classes and columns")
  d <- lm2$mdl
  d$ch <- NULL
  expect_error(lrprd(d, kx[1:2, ]))
})

test_that("gamfit stops when the penalised fit cannot converge", {
  x <- cbind(v = seq(0, 1, length.out = 40))
  y <- rep(c(0, 1000), each = 20)
  expect_error(gamfit(x, y, fam = "poisson", nseg = 4, lambda = 0),
               "did not converge")
})
