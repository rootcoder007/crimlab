# The definitions of the pinpl() and arwt() help pages.

test_that("pinpl() is the even-odd rule with edges inside", {
  sq <- function(x0, id, s = 1) {
    data.frame(x = x0 + c(0, s, s, 0), y = c(0, 0, s, s), id = id)
  }
  hole <- data.frame(x = c(0.2, 0.8, 0.8, 0.2), y = c(0.2, 0.2, 0.8, 0.8),
                     id = "A")
  pl <- rbind(sq(0, "A"), hole, sq(1, "B"))
  pl$ring <- rep(c(1, 2, 1), each = 4)
  pts <- cbind(x = c(0.1, 0.5, 1, 1.5, 3), y = c(0.1, 0.5, 0.5, 0.5, 3))
  r <- pinpl(pts, poly = pl, pop = c(100, 300))
  expect_equal(r$reg, c("A", NA, "A", "B", NA),
      tolerance = testthat_tolerance())
  expect_equal(r$nreg, c(1, 0, 2, 1, 0), tolerance = testthat_tolerance())
  expect_equal(unname(r$cov["covshr"]), 1, tolerance = testthat_tolerance())
  expect_equal(r$regs$popshr, c(0.25, 0.75))
})

test_that("arwt() shares, Gini and top share are those of its help", {
  x <- c(a = 120, b = 40, c = 60, d = 100)
  r <- arwt(x, from = c("a", "b", "c", "d", "d"),
            to = c("N1", "N1", "N2", "N2", "N3"), area = c(1, 1, 1, 7, 3),
            top = 1)
  y <- c(N1 = 160, N2 = 60 + 70, N3 = 30)
  expect_equal(r$out$value, unname(y), tolerance = testthat_tolerance())
  v <- sort(y)
  cs <- cumsum(v)
  n <- 3
  gi <- unname((n + 1 - 2 * sum(cs) / cs[n]) / n)
  expect_equal(unname(r$conc["gini"]), gi,
               tolerance = 1e-14)
  expect_equal(unname(r$conc["top1"]), 160 / 320,
      tolerance = testthat_tolerance())
  expect_false(r$exact)
  expect_identical(r$map$to[r$map$from == "d"], "N2")
})
