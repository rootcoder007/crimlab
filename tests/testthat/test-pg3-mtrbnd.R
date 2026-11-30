# The bounds of the mtrbnd() help page, computed from their definitions.

test_that("mtrbnd() bounds are the plug-in Manski-Pepper bounds", {
  y <- c(0, 1, 0, 1, 1, 0, 1, 1, 0.5, 0)
  z <- factor(c("a", "a", "b", "b", "b", "c", "c", "c", "c", "a"),
              levels = c("a", "b", "c"))
  w <- c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1)
  P <- tapply(w, z, sum) / sum(w)
  m <- tapply(w * y, z, sum) / tapply(w, z, sum)
  lo <- 0
  hi <- 1
  bd <- function(as) {
    t(vapply(1:3, function(t) {
      b <- sum(P[seq_len(t - 1)])
      a <- sum(P[-seq_len(t)])
      mb <- sum((m * P)[seq_len(t - 1)])
      ma <- sum((m * P)[-seq_len(t)])
      switch(as,
        none = c(m[t] * P[t] + lo * (1 - P[t]),
                 m[t] * P[t] + hi * (1 - P[t])),
        mtr = c(mb + m[t] * P[t] + lo * a, hi * b + m[t] * P[t] + ma),
        mts = c(lo * b + m[t] * (P[t] + a), m[t] * (b + P[t]) + hi * a),
        both = c(mb + m[t] * (P[t] + a), m[t] * (b + P[t]) + ma))
    }, FUN.VALUE = numeric(2)))
  }
  for (as in c("none", "mtr", "mts", "both")) {
    r <- mtrbnd(y, z, assume = as, w = w)$bnd
    b <- bd(as)
    expect_equal(r$share, unname(c(P)), tolerance = 1e-14)
    expect_equal(r$mean, unname(c(m)), tolerance = 1e-14)
    expect_equal(r$lower, b[, 1], tolerance = 1e-14)
    expect_equal(r$upper, b[, 2], tolerance = 1e-14)
    al <- b[-1, 1] - b[1, 2]
    if (as %in% c("mtr", "both")) al <- pmax(al, 0)
    expect_equal(r$atelo[-1], al, tolerance = 1e-14)
    expect_equal(r$atehi[-1], b[-1, 2] - b[1, 1], tolerance = 1e-14)
    expect_true(is.na(r$atelo[1]))
    # each narrowed bound lies inside the no-assumption bound
    n0 <- bd("none")
    expect_true(all(b[, 1] >= n0[, 1] - 1e-15 & b[, 2] <= n0[, 2] + 1e-15))
  }
})
