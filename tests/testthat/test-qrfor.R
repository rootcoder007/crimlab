# qrfor(): quantile regression forests against the weights of
# Meinshausen (2006) on a forest written out by hand.

# two stumps in the portable form of rfor(): tree 1 splits column 1 at
# 0.5, tree 2 at 0.25
qm <- list(off = c(0L, 3L, 6L), var = c(0L, -1L, -1L, 0L, -1L, -1L),
           cut = c(0.5, 0, 0, 0.25, 0, 0), lft = c(1L, -1L, -1L, 4L, -1L, -1L),
           rgt = c(2L, -1L, -1L, 5L, -1L, -1L), val = rep(0, 6), p = 1L)
qx <- cbind(c(0.1, 0.3, 0.6, 0.8, 0.9))
qy <- c(1, 2, 3, 4, 5)

test_that("weights and quantiles follow Meinshausen (2006)", {
  # every row once in each bag: the weights of all rows
  lx <- .rfwalk(qm, qx)$node
  m <- c(list(fmt = "crimlab model", ver = 1L, kind = "qrfor", p = 1L,
              nm = "V1", tau = c(0.25, 0.5, 0.9)),
         qm[c("off", "var", "cut", "lft", "rgt", "val")],
         list(y = qy, lx = lx, inb = matrix(1L, 5, 2)))
  r <- .l2k("qrfor", list(mdl = m, newx = cbind(0.4)))
  # tree 1: left leaf {1, 2}; tree 2: right leaf {2, 3, 4, 5}
  w <- (c(1, 1, 0, 0, 0) / 2 + c(0, 1, 1, 1, 1) / 4) / 2
  expect_equal(r$mean, sum(w * qy), tolerance = testthat_tolerance())
  Fy <- cumsum(w)
  expect_equal(unname(r$q[1, ]),
               vapply(c(0.25, 0.5, 0.9), function(t) qy[which(Fy >= t)[1]],
                   FUN.VALUE = 0),
                   tolerance = testthat_tolerance())
})

test_that("qrfor() fits a forest and gives ordered quantiles", {
  set.seed(15)
  x <- matrix(runif(200), 200)
  y <- rnorm(200, 10 * x[, 1])
  f <- qrfor(x, y, newx = cbind(c(0.2, 0.8)), ntree = 50)
  expect_true(all(f$q[, 1] <= f$q[, 2] & f$q[, 2] <= f$q[, 3]))
  expect_true(all(f$q %in% y))
  expect_equal(predict(f, cbind(c(0.2, 0.8))), f$q,
      tolerance = testthat_tolerance())
  expect_error(qrfor(x, y, tau = 1), "strictly between")
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(plot(f), f)
})

test_that("the forest is rfor()'s, the weights use its bags", {
  set.seed(16)
  x <- matrix(runif(120), 60)
  y <- rnorm(60, 5 * x[, 1])
  te <- matrix(runif(8), 4)
  f <- qrfor(x, y, newx = te, ntree = 20, minnode = 3, seed = 4)
  g <- rfor(x, y, newx = te, ntree = 20, minnode = 3, seed = 4, keep = TRUE)
  expect_identical(f$forest$mdl, g$mdl)
  expect_equal(f$forest$pred, g$pred, tolerance = 0)
  # each bag holds n draws; the leaf weights of bag rows give rfor's mean
  expect_equal(colSums(f$inb), rep(60, 20), tolerance = testthat_tolerance())
  expect_equal(f$mean, g$pred, tolerance = 1e-12)
  expect_equal(lrprd(f, te)$pred, f$q, tolerance = 0)
  expect_equal(lrprd(lrmdl(f), te)$pred, f$q, tolerance = 0)
  h <- qrfor(x, y, newx = te, ntree = 20, hon = TRUE, frac = 0.5,
             repl = FALSE, seed = 4)
  expect_equal(colSums(h$inb), rep(15, 20), tolerance = testthat_tolerance())
  expect_error(qrfor(x, y, ntree = 5, nope = 1), "settings of rfor")
})
