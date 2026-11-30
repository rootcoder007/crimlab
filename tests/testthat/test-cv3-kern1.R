test_that("grvty checks attractions and impedances", {
  o <- c(40, 10)
  d <- c(20, 30)
  im <- rbind(c(1, 0.5), c(0.2, 1))
  expect_error(grvty(o, c(-1, 5), imp = im), "`d` must hold attractions from 0")
  expect_error(grvty(o, d, imp = im[1L, , drop = FALSE]),
               "`imp` must be 2 by 2 \\(origins by destinations\\)")
  expect_error(grvty(o, d, imp = -im), "`imp` must hold impedances from 0")
})

test_that("grvty names the zone that no flow can reach", {
  o <- c(40, 10)
  d <- c(20, 30)
  im <- rbind(c(1, 0), c(1, 0))
  expect_error(grvty(o, d, imp = im, cons = "dest"),
               "destination 2 is reached by no production: its impedances")
  expect_error(grvty(o, d, imp = t(im), cons = "origin"),
               "origin 2 reaches no attraction")
  expect_error(grvty(o, d, imp = im),
               "destination 2 is reached by no production: the totals")
})

test_that("kdsurf2 checks its window", {
  x <- cbind(c(1, 2, 3), c(1, 3, 2))
  x2 <- cbind(c(2, 2.5), c(2, 1.5))
  expect_error(kdsurf2(x, x2 = x2, h = 1, win = c(0, 4, 4, 0)),
               "`win` must be c\\(xmin, xmax, ymin, ymax\\)")
  expect_error(kdsurf2(x, x2 = x2, h = 0.01, win = c(10, 11, 10, 11),
                       edge = "diggle", nx = 5),
               "a point lies where the window holds none of its kernel")
})

test_that("AdaBoost.M1 stops when the first stump errs on half the weight", {
  x <- cbind(v = rep(1:4, each = 5))
  y <- factor(rep(c("a", "b", "c", "d"), 5))
  expect_error(sgbst(x, y, fam = "adam1", nsplit = 1, minnode = 1),
               "no boosting is possible")
})
