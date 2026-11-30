# hitscr(), mmshr() and polbrdarea() from the formulas of their help.

test_that("hitscr() and mmshr() follow their help", {
  s <- c(5, 3, 3, 9, 1, 3)
  h <- hitscr(s, home = c(2, 4))
  expect_equal(h$hit, 100 * c(2, 0) / 6, tolerance = testthat_tolerance())
  expect_equal(h$hitt, 100 * c(5, 1) / 6, tolerance = testthat_tolerance())
  sent <- c(12, 12, 6, 18, 24, 12)
  m <- mmshr(sent, 12, grp = c("a", "a", "b", "b", "b", "a"))
  a <- m[m$group == "all", ]
  e <- sent - 12
  expect_equal(c(a$at, a$below, a$above), c(3, 1, 2) / 6,
      tolerance = testthat_tolerance())
  expect_equal(a$mexcess, mean(e[e > 0]), tolerance = testthat_tolerance())
})

test_that("polbrdarea() is the PAF of everyone exposed", {
  d <- data.frame(fsa = c("A", "B"), exposure = c(20, 35),
                  population = c(1e4, 2e4), brate = c(0.008, 0.007))
  r <- polbrdarea(d)
  r <- r[order(r$fsa), ]
  expect_equal(r$paf, 1 - 1 / r$rr, tolerance = 1e-12)
  expect_equal(r$basecases, d$brate * d$population, tolerance = 1e-12)
  expect_equal(r$attrcases, r$paf * r$basecases, tolerance = 1e-12)
})
