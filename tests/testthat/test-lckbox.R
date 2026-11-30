test_that("lckbox holds whole clusters, later cases and a share", {
  j <- rep(paste0("j", 1:10), each = 20)
  t <- rep(1:20, 10)
  r <- lckbox(clus = j, hold = c(clus = 0.2, case = 0), seed = 3)
  expect_output(print(r))
  # exactly two judges wholly in the lock-box, none in part
  inl <- tapply(r$part == "lock", j, mean)
  expect_equal(sort(as.numeric(inl)), c(rep(0, 8), 1, 1),
      tolerance = testthat_tolerance())
  expect_equal(sort(names(inl)[inl == 1]), r$held,
      tolerance = testthat_tolerance())
  expect_length(r$held, 2L)
  # the rest: 160 cases into 0.4, 0.4, 0.2 exactly
  expect_equal(r$tab$n, c(40, 64, 64, 32), tolerance = testthat_tolerance())
  # the held clusters are the two of smallest uniform, in sorted order
  u <- cunif(10 + 400, 3)
  lev <- sort(unique(j))
  expect_equal(r$held, sort(lev[order(u[1:10])][1:2]),
      tolerance = testthat_tolerance())
  s <- lckbox(clus = j, time = t, after = 18, seed = 3)
  expect_true(all(s$part[t > 18] == "lock"))
  # 1 judge (round(1)), then 10% of the 162 left = 16 (floor(16.2 + .5))
  left <- 200 - 20 - 2 * 9
  expect_equal(s$tab$n[1], 20 + 2 * 9 + floor(0.1 * left + 0.5),
      tolerance = testthat_tolerance())
  rest <- 200 - s$tab$n[1]
  e <- c(0.4, 0.4, 0.2) * rest
  expect_true(all(abs(s$tab$n[-1] - e) < 1))
  expect_equal(sum(s$tab$n), 200, tolerance = testthat_tolerance())
  expect_identical(lckbox(clus = j, time = t, after = 18, seed = 3), s)
  expect_false(identical(lckbox(clus = j, time = t, after = 18,
                                seed = 4)$part, s$part))
})

test_that("lckbox: sizes by largest remainder, dates, n, refusals", {
  expect_equal(.j2size(c(a = 1, b = 1, c = 1) / 3, 10), c(4, 3, 3),
      tolerance = testthat_tolerance())
  expect_equal(.j2size(c(0.5, 0.3, 0.2), 7), c(4, 2, 1),
      tolerance = testthat_tolerance())
  r <- lckbox(11, hold = c(case = 0), parts = c(a = 1, b = 1), seed = 0)
  expect_equal(r$tab$n, c(0, 6, 5), tolerance = testthat_tolerance())
  d <- as.Date("2024-01-01") + 0:9
  r <- lckbox(time = d, after = as.Date("2024-01-08"), hold = c(case = 0),
              seed = 1)
  expect_equal(which(r$part == "lock"), 9:10, tolerance = testthat_tolerance())
  expect_error(lckbox(), "lckbox: `n`, `clus` or `time` must be given")
  expect_error(lckbox(5, clus = 1:4), "lckbox: `clus` and `time` must have")
  expect_error(lckbox(time = 1:5), "`time` and `after` must be given")
  expect_error(lckbox(time = d, after = 3),
               "lckbox: `time` must be numbers or dates")
  expect_error(lckbox(5, hold = c(x = 0.1)), "lckbox: `hold` must be shares")
  expect_error(lckbox(5, parts = c(lock = 1)), "lckbox: `parts` must be")
  expect_error(lckbox(5, parts = c(a = 0)), "lckbox: `parts` must be")
  # missing cluster labels: held only by time or at random
  r <- lckbox(clus = c(NA, "a", "a", "b"), hold = c(clus = 0.5, case = 0),
              seed = 2)
  expect_length(r$held, 1L)
  expect_false(r$part[1] == "lock")
  expect_output(print(r), "lckbox: 4 cases; 1 clusters held")
})
