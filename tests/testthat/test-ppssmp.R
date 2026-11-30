# ppssmp(): inclusion probabilities, the draws from the same uniforms by
# independent code, and the designs' properties over many seeds.

test_that("inclusion probabilities: proportional, certainties capped", {
  s <- ppssmp(c(100, 1, 1, 1, 1), 2, seed = 1)
  expect_output(print(s))
  expect_equal(s$pik$pik, c(1, 0.25, 0.25, 0.25, 0.25))
  a <- c(3, 0, 5, 2, 10, 4)
  s <- ppssmp(a, 3, seed = 2)
  # 10 is taken whole (3 x 10 / 24 > 1); the rest share 2 by size
  expect_equal(s$pik$pik, c(6, 0, 10, 4, 14, 8) / 14, tolerance = 1e-14)
  expect_equal(sum(s$pik$pik), 3, tolerance = testthat_tolerance())
  # inclusionprobabilities(a, 3) of sampling, stored in ref/ppssmp.txt
  # by dev/ref/ppssmp.R
  expect_equal(s$pik$pik, refget("ppssmp")$pik, tolerance = 1e-14)
})

test_that("systematic: the units at u + 0, 1, ... by findInterval", {
  a <- c(4, 7, 1, 9, 3, 6, 2, 8)
  for (sd in c(1, 17, 400)) {
    s <- ppssmp(a, 3, seed = sd)
    pik <- 3 * a / sum(a)
    u <- cunif(1, sd)
    want <- findInterval(u + 0:2, c(0, cumsum(pik)))
    expect_equal(s$draw$row, want, tolerance = testthat_tolerance())
    expect_equal(s$draw$w, 1 / pik[want], tolerance = testthat_tolerance())
  }
})

test_that("pivotal on two units: one duel with the first uniform", {
  for (sd in 1:20) {
    s <- ppssmp(c(1, 1), 1, "pivot", seed = sd)
    expect_equal(s$draw$row, if (cunif(1, sd) < 0.5) 1 else 2,
        tolerance = testthat_tolerance())
  }
  # s < 1: the first unit takes the sum with probability pi_a / s
  for (sd in 1:20) {
    s <- ppssmp(c(1, 2, 7), 1, "pivot", seed = sd)
    u <- cunif(2, sd)
    a <- if (u[1] < 1 / 3) 1 else 2
    want <- if (u[2] < (1 - 0.7) / (2 - 1)) a else 3
    expect_equal(s$draw$row, want, tolerance = testthat_tolerance())
  }
})

test_that("every design keeps the inclusion probabilities and the size", {
  a <- c(1, 3, 2, 5, 1, 4, 2, 6)
  xy <- cbind(e = c(0, 1, 2, 3, 0, 1, 2, 3), n = rep(0:1, each = 4))
  pik <- 3 * a / sum(a)
  B <- 2000
  for (m in c("sys", "pivot", "lpm", "cube")) {
    hit <- numeric(8)
    for (sd in seq_len(B)) {
      s <- ppssmp(a, 3, m, x = if (m %in% c("lpm", "cube")) xy, seed = sd)
      expect_equal(nrow(s$draw), 3, tolerance = testthat_tolerance())
      hit[s$draw$row] <- hit[s$draw$row] + 1
    }
    se <- sqrt(pik * (1 - pik) / B)
    expect_true(all(abs(hit / B - pik) < 4.5 * se + 1e-9), info = m)
  }
})

test_that("cube: balanced on x; the null vector solves the constraints", {
  b <- matrix(c(1, 2, 3, 1, 0, 1, 2, 5), 2)
  v <- .ppnull(b)
  expect_equal(c(b %*% v), c(0, 0), tolerance = 1e-12)
  expect_true(any(v != 0))
  set.seed(5)
  x <- cbind(calls = rpois(120, 30) + 1, area = runif(120, 1, 3))
  s <- ppssmp(rep(1, 120), 24, "cube", x = x, seed = 9)
  expect_identical(s$bal$var, c("pik", "calls", "area"))
  expect_equal(s$bal$ht[1], 24, tolerance = testthat_tolerance())
  expect_true(all(abs(s$bal$rel) < 0.02))
  ht <- colSums(x[s$draw$row, ] / s$draw$pik)
  expect_equal(unname(s$bal$ht[-1]), unname(ht), tolerance = 1e-12)
})

test_that("lpm: neighbours rarely both drawn", {
  # pairs of points at one place: a spread design takes about one of each
  x <- cbind(rep(1:10, each = 2), 0)
  both <- 0
  for (sd in 1:200) {
    r <- ppssmp(rep(1, 20), 10, "lpm", x = x, seed = sd)$draw$row
    both <- both + sum(table((r + 1) %/% 2) == 2)
  }
  # under simple random sampling about 2.4 of the 10 pairs per sample
  expect_lt(both / 200, 0.5)
})

test_that("same seed, same sample; refusals; plot", {
  a <- runif(30) + 0.1
  expect_identical(ppssmp(a, 5, "pivot", seed = 3)$draw,
                   ppssmp(a, 5, "pivot", seed = 3)$draw)
  expect_error(ppssmp(c(1, 0, 0), 2, seed = 1), "positive")
  expect_error(ppssmp(c(1, -1), 1, seed = 1), "at least 0")
  expect_error(ppssmp(1:5, 1.5, seed = 1), "whole")
  expect_error(ppssmp(1:5, 2, "lpm", seed = 1), "`x` is needed")
  expect_error(ppssmp(1:5, 2, x = 1:5, seed = 1), "only for")
  expect_error(ppssmp(1:5, 2, "cube", x = 1:4, seed = 1), "one row per")
  expect_error(ppssmp(1:5, 2, "cube", x = c(1, NA, 2, 3, 4), seed = 1),
               "finite")
  expect_error(ppssmp(1:5, 2, seed = -1), "seed")
  expect_output(print(ppssmp(1:5, 2, seed = 1)), "ppssmp")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_silent(plot(ppssmp(1:5, 2, seed = 1)))
  expect_silent(plot(ppssmp(1:6, 2, "lpm", x = cbind(1:6, 6:1), seed = 1)))
  grDevices::dev.off()
  unlink(f)
})
