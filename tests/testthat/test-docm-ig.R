# genexpo(), frmaud() and mhcont() from the formulas of their help.

test_that("genexpo() is the sum of known answers", {
  p <- c(TRUE, FALSE, TRUE, NA, FALSE, NA, TRUE)
  g <- c(TRUE, FALSE, NA, TRUE, NA, NA, FALSE)
  expect_identical(genexpo(p, g), c(2L, 0L, NA, NA, NA, NA, 1L))
  expect_identical(genexpo(p, g, partial = "lowerbnd"),
                   c(2L, 0L, 1L, 1L, NA, NA, 1L))
})

test_that("mhcont() levels and frmaud() shares follow their help", {
  d <- data.frame(
    g = rep(c("A", "B"), each = 3),
    i = rep(c("h1", "b1", "b2"), 2),
    e = c(60, 70, 50, 55, 65, 45),
    l = c(55, 66, 44, 50, 60, 40),
    u = c(65, 74, 56, 60, 70, 50)
  )
  m <- mhcont(d, "g", "i", "e", "l", "u", hope = "h1",
              belong = c("b1", "b2"), meaning = NULL, purp = NULL)
  z <- qnorm(0.975)
  r <- m[m$group == "A" & m$domain == "b1; b2", ]
  s <- sqrt(((74 - 66) / (2 * z))^2 + ((56 - 44) / (2 * z))^2) / 2
  expect_equal(r$estimate, 60, tolerance = 1e-12)
  expect_equal(r$upper - r$estimate, z * s, tolerance = 1e-10)
  w <- welprof(d, "g", "i", "e", "l", "u", well = c("h1", "b1"),
               distress = "b2")
  f <- frmaud(w)
  expect_equal(f$bygrp$shrdef, c(1 / 3, 1 / 3),
      tolerance = testthat_tolerance())
  expect_equal(f$shrdef, 2 / 6, tolerance = testthat_tolerance())
  expect_length(f$defonly, 0)
})
