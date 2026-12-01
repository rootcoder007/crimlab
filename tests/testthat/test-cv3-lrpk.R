set.seed(8)
lx <- cbind(a = rnorm(30), b = rnorm(30))
ly <- lx[, 1L] - lx[, 2L] + rnorm(30, sd = 0.2)
lb <- xgbst(lx, ly, ntree = 3, depth = 2)

test_that("a kept model reads as the fit predicts", {
  expect_identical(lrprd(lb$port, lx[1:3, ])$pred, predict(lb, lx[1:3, ]))
})

test_that("the model reader refuses ports that are not kept models", {
  m <- lb
  m$port$fmt <- "other"
  expect_error(predict(m, lx), "`mdl` must be a kept model")
  m <- lb
  m$port$ver <- 2
  expect_error(predict(m, lx), "model of another format version")
  m <- lb
  m$port$ver <- NaN
  expect_error(predict(m, lx), "model of another format version")
  m <- lb
  m$port$p <- 1.5
  expect_error(predict(m, lx), "`mdl\\$p` must be one whole number")
  m <- lb
  m$port$nm <- "a"
  expect_error(predict(m, lx), "`mdl\\$nm` must name the 2 columns")
  m <- lb
  m$port$p <- 3
  m$port$nm <- c("a", "b", "c")
  expect_error(predict(m, lx), "`newx` must have the 3 columns of the model")
  m <- lb
  m$port$kind <- "tree"
  expect_error(predict(m, lx),
               "`mdl\\$kind` must be \"rsfor\", \"xgbst\", \"dnnfit\"")
})

test_that("the model reader wants one string as `type`", {
  expect_error(lrprd(lb$port, lx[1:2, ], type = 1),
               "`type` must be one string")
})
