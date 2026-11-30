# The aperiodic synthetic tread of the tests: 40 Gaussian blobs placed by
# a linear congruential generator from `seed`, on a pattern of bars.
wp7blobs <- function(seed) {
  s <- seed
  u <- numeric(160)
  for (i in seq_along(u)) {  # (1103515245 s + 12345) mod 2^31, exact
    s <- ((1103515245 %/% 65536 * s) %% 2^31 * 65536 +
            (1103515245 %% 65536) * s + 12345) %% 2^31
    u[i] <- s / 2^31
  }
  m <- matrix(u, 4)
  t(rbind(10 + 108 * m[1, ], 10 + 108 * m[2, ], 2 + 5 * m[3, ], m[4, ] - 0.5))
}

# b(p) = b0(p - t), b0 the tread rotated by th degrees and scaled by s
# about the centre (64, 64) of a 128-pixel grid; analytic, no resampling.
wp7fm <- function(th, s, tr = 0, tc = 0, seed = 7) {
  B <- wp7blobs(seed)
  f <- function(x, y) {
    v <- 0.3 * ((floor(x / 7) + floor(y / 11) + 1000) %% 2)
    for (k in 1:40) {
      v <- v + B[k, 4] * exp(-((x - B[k, 1])^2 + (y - B[k, 2])^2) /
                                (2 * B[k, 3]^2))
    }
    v
  }
  t <- th * pi / 180
  outer(0:127 - tr, 0:127 - tc, function(r, c) {
    x <- c - 64
    y <- r - 64
    f((cos(t) * x + sin(t) * y) / s + 64, (-sin(t) * x + cos(t) * y) / s + 64)
  })
}

test_that("fmreg recovers rotation and scale, and no shift when none", {
  a <- wp7fm(0, 1)
  for (cs in list(c(10, 1), c(30, 1.2), c(-50, 0.8), c(100, 1), c(10, 1.5))) {
    g <- fmreg(a, wp7fm(cs[1], cs[2]))
    d <- (g$angle - cs[1] + 180) %% 360 - 180
    expect_lt(abs(d), g$res[["angle"]])
    expect_lt(abs(log(g$scale / cs[2])), log(g$res[["scale"]]))
    expect_true(all(abs(g$shift) < 1))
    expect_gt(g$qual, 0.85)
  }
  expect_output(print(g), "Fourier-Mellin: rotation")
})

test_that("fmreg recovers a shift applied with rotation and scale", {
  a <- wp7fm(0, 1)
  for (cs in list(c(0, 1), c(30, 1.2), c(-50, 0.8), c(100, 1), c(10, 1.5))) {
    g <- fmreg(a, wp7fm(cs[1], cs[2], 5, -7))
    expect_lt(abs((g$angle - cs[1] + 180) %% 360 - 180), 1)
    expect_true(all(abs(g$shift - c(5, -7)) < 1.5))
  }
})

test_that("fmreg flags an unrelated image and refuses bad input", {
  g <- fmreg(wp7fm(0, 1), wp7fm(25, 1, seed = 11))
  expect_no_error(drw(plot(g)))
  expect_lt(g$qual, 0.85)
  a <- matrix(runif(64), 8)
  expect_error(fmreg(a, a[, 1:7]), "same size")
  expect_error(fmreg(a, a, na = 100), "power of 2")
  expect_error(fmreg(a, matrix(1, 8, 8)), "constant")
})
