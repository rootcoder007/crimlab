# gmmpnl: the exactly identified case has a closed form.

test_that("gmmpnl: three periods, one lag, one instrument: Anderson-Hsiao", {
  set.seed(41)
  g <- 30
  y1 <- rnorm(g)
  y2 <- 0.5 * y1 + rnorm(g)
  y3 <- 0.5 * y2 + rnorm(g)
  y <- c(rbind(y1, y2, y3))
  u <- rep(seq_len(g), each = 3)
  tt <- rep(1:3, g)
  r <- gmmpnl(y, unit = u, time = tt, type = "diff", tdum = FALSE,
              cons = FALSE, lagmax = 2)
  b <- sum(y1 * (y3 - y2)) / sum(y1 * (y2 - y1))
  expect_equal(r$coef$est[[1L]], b, tolerance = 1e-10)
})
