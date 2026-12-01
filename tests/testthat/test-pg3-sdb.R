# The steady state and determinant of sdbthr(); the decay of sdbsim().

test_that("sdbthr() and sdbsim() follow their formulas", {
  a0 <- 1 / 30
  om <- 1 / 15
  ep <- 2
  D <- 1
  g <- 0.02
  et <- 0.03
  r <- sdbthr(a0, om, ep, D, g, et, z = 1)
  B <- ep * D * g / om
  A <- a0 + B
  rh <- g / A
  expect_equal(unname(unlist(r$steady)), c(B, A, rh), tolerance = 1e-14)
  expect_equal(c(r$p, r$q, r$r), c(et * D^2, D * (3 * ep * D * rh - om -
                                                     et * A), om * A),
               tolerance = 1e-14)
  s <- sdbsim(5, 3, a0 = a0, omega = om, eta = et, gam = 0, theta = 0.5,
              b = matrix(1:25 / 10, 5), seed = 1)
  expect_equal(s$meanb, mean(1:25 / 10) * (1 - om)^(1:3), tolerance = 1e-12)
})
