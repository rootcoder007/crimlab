# The shared argument readers of the kernels (src/svla.cpp getch()) and the
# escaping of invalid UTF-8 in their messages (src/rchk.cpp u8esc()), and
# the kept-model checks of xgbst() and svmkr() (src/xgbst.cpp,
# src/svmkr.cpp), called as the R front ends call the kernels.

dat <- function() {
  set.seed(1)
  x <- matrix(rnorm(40), 20)
  list(x = x, y = x[, 1] + rnorm(20))
}
kk <- function(...) {
  d <- dat()
  a <- list(x = d$x, y = d$y, sigma = 1, degree = 2, lambda = 1, df = NULL)
  m <- list(...)
  a[names(m)] <- m
  crimlab:::.sv("krrfit", a, "list")
}

test_that("a choice is the first when left out and a unique prefix", {
  expect_identical(kk(kern = "lin")$fit, kk(kern = "linear")$fit)
  expect_identical(kk()$fit, kk(kern = "radial")$fit)
})

test_that("a wrong choice is named in the message, else called that", {
  expect_error(kk(kern = "bad"),
               "must be one of \"radial\", \"anova\", \"linear\", not \"bad\"")
  expect_error(kk(kern = c("a", "b")), "\"linear\", not that\\.")
})

test_that("invalid UTF-8 in a message is written as <xx> escapes", {
  bad <- rawToChar(as.raw(c(0x61, 0xff, 0x62)))
  expect_error(kk(kern = bad), "not \"a<ff>b\"", fixed = TRUE)
  # a UTF-16 surrogate and an overlong form are not UTF-8 either
  sur <- rawToChar(as.raw(c(0xed, 0xa0, 0x80, 0xe0, 0x80, 0x80)))
  expect_error(kk(kern = sur), "not \"<ed><a0><80><e0><80><80>\"",
               fixed = TRUE)
})

test_that("a kept xgbst model is checked before it predicts", {
  d <- dat()
  p <- xgbst(d$x, d$y, ntree = 3)$port
  p1 <- p
  p1$cut <- NULL
  expect_error(lrprd(p1, d$x[1:2, ]), "`mdl\\$cut` must have")
  p2 <- p
  p2$f0 <- c(0, 0)
  expect_error(lrprd(p2, d$x[1:2, ]), "`mdl\\$f0` must hold one value")
  p3 <- p
  p3$lft <- rep(0, length(p$lft))
  p3$var[] <- 0
  expect_error(lrprd(p3, d$x[1:2, ]), "tree 1 is not a tree of the 2")
  p4 <- p
  p4$fam <- "bad"
  expect_error(lrprd(p4, d$x[1:2, ]), "`fam` must be one of")
})

test_that("the xgbst kernel checks eta, depth and y", {
  d <- dat()
  a <- list(x = d$x, y = d$y, fam = "gaussian", ntree = 3, eta = 0,
            depth = 3, lambda = 1, alpha = 0, gamma = 0, minchild = 1,
            subsample = 1, colsample = 1, nm = c("a", "b"), seed = 1)
  kx <- function(a) crimlab:::.sv("xgbst", a, "list")
  expect_error(kx(a), "must be in \\(0, 1\\] and `depth` at most 20")
  a$eta <- 0.3
  a$depth <- "a"
  expect_error(kx(a), "`depth` must be one whole number")
  a$depth <- 3
  a$y <- d$y[1:3]
  expect_error(kx(a), "`y` must have one value per row of `x`, 20")
})

test_that("a kept svmkr model is checked before it predicts", {
  d <- dat()
  q <- svmkr(d$x, ifelse(d$y > 0, "a", "b"))$port
  q1 <- q
  q1$lev <- "a"
  expect_error(lrprd(q1, d$x[1:2, ]), "must name at least two classes")
  q2 <- q
  q2$rho <- NULL
  expect_error(lrprd(q2, d$x[1:2, ]), "`mdl\\$rho` must have 1 values")
  q3 <- q
  q3$nsv <- q$nsv + 1
  expect_error(lrprd(q3, d$x[1:2, ]), "support vectors that `mdl\\$nsv`")
})

test_that("the svmkr kernel checks maxit and a constant y", {
  d <- dat()
  a <- list(x = d$x, y = rep("a", 20), kernel = "radial", gamma = 0.5,
            coef0 = 0, degree = 3, cost = 1, eps = 0.001, maxit = 100,
            lev = "a", nm = c("a", "b"))
  ks <- function(a) crimlab:::.sv("svmkr", a, "list")
  expect_error(ks(a), "`y` is constant")
  a$maxit <- 0
  expect_error(ks(a), "`maxit` must be one whole number")
})
