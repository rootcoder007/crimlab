# optsqr() recomputed from the coverage, POD and mass of its help.

test_that("optsqr() first search maximises the success of its help", {
  e0 <- sqrt(2 * log(2))
  pods <- list(random = function(c) 1 - exp(-c),
               invcube = function(c) 2 * pnorm(sqrt(pi) * c / 2 * sqrt(2)) - 1)
  for (md in names(pods)) {
    fn <- function(f) (2 * pnorm(f * e0) - 1)^2 * pods[[md]](4 / (2 * f)^2)
    o <- optimize(fn, c(0.3, 3), maximum = TRUE, tol = 1e-12)
    r <- optsqr(16, model = md, E = 2)
    expect_equal(r$factor, o$maximum, tolerance = 1e-6)
    expect_equal(r$pos, o$objective, tolerance = 1e-10)
    expect_equal(r$side, 2 * r$factor * 2, tolerance = testthat_tolerance())
    expect_equal(r$coverage, 4 / (2 * r$factor)^2, tolerance = 1e-12)
  }
  # a second search: the density inside the first square is scaled
  r <- optsqr(c(4, 4))
  a1 <- r$factor[1] * e0
  p1 <- r$pod[1]
  g2 <- function(h) {
    m <- function(u) (2 * pnorm(u) - 1)^2
    if (h <= a1) m(h) * (1 - p1) else m(a1) * (1 - p1) + m(h) - m(a1)
  }
  left <- 1 - r$pos[1]
  expect_equal(r$poc[2], g2(r$factor[2] * e0) / left, tolerance = 1e-10)
  expect_equal(r$cumpos[2], 1 - (left - g2(r$factor[2] * e0) * r$pod[2]),
               tolerance = 1e-10)
})
