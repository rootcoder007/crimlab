# pwrsim() with no spread in either arm (src/pws.cpp welch()) and the
# bootstrap interval of no estimates (src/plr.cpp clab_bootci()).

test_that("with no spread, Welch's p is 0 or 1 by the direction tested", {
  # control all 0, treated all 1: the difference is +1 in every run
  g <- pwrsim(10, 1, fam = "binary", p0 = 0, alt = "greater", nsim = 20,
              seed = 1)
  expect_identical(g$tab$power, 1)
  expect_identical(g$tab$rej, 20)
  l <- pwrsim(10, 1, fam = "binary", p0 = 0, alt = "less", nsim = 20,
              seed = 1)
  expect_identical(l$tab$power, 0)
})

test_that("the bootstrap interval of no estimates is NaN", {
  r <- .Call(crimlab:::C_clab_r_bootci, numeric(0), c(0.025, 0.975))
  expect_true(all(is.nan(r)))
  expect_length(r, 3L)
})
