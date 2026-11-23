# alfreq(): the plug-in value by hand, the posterior mean and quantile
# against the exact beta and Dirichlet results.

test_that("alfreq: heterozygote ab, counts 20 and 40 of 200", {
  prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
  cnt <- data.frame(locus = "L", allele = c("a", "b", "c"),
                    n = c(20, 40, 140))
  r <- alfreq(prof, cnt, nsim = 20000, seed = 7)
  expect_equal(r$mp, 2 * 0.1 * 0.2, tolerance = 1e-14)
  expect_equal(r$log10lr, -log10(0.04), tolerance = 1e-14)
  # exact posterior mean 2 alpha_a alpha_b / (alpha_0 (alpha_0 + 1))
  a0 <- 200 + 3 * 0.5
  m <- 2 * 20.5 * 40.5 / (a0 * (a0 + 1))
  expect_lt(abs(r$mean - m), 0.01 * m)
  # the 99% point near 0.0657 (the specification's run, another generator)
  expect_lt(abs(r$up - 0.0657), 0.003)
})

test_that("alfreq: the homozygote quantile is a beta quantile squared", {
  prof <- data.frame(locus = "L", a1 = "a", a2 = "a")
  cnt <- data.frame(locus = "L", allele = c("a", "b", "c", "d"),
                    n = c(15, 30, 35, 20))
  r <- alfreq(prof, cnt, a = 1, q = 0.95, nsim = 20000, seed = 2)
  want <- stats::qbeta(0.95, 16, 100 + 4 - 16)^2
  expect_lt(abs(r$up - want), 0.03 * want)
  a0 <- 104
  expect_lt(abs(r$mean - 16 * 17 / (a0 * (a0 + 1))), 0.01 * r$mean)
})

test_that("alfreq: an unseen allele, coancestry, two markers, the seed", {
  prof <- data.frame(locus = c("L", "M"), a1 = c("a", "x"), a2 = c("z", "x"))
  cnt <- data.frame(locus = c("L", "L", "M", "M"), allele = c("a", "b", "x",
                                                                "y"),
                    n = c(10, 90, 30, 70))
  r <- alfreq(prof, cnt, theta = 0.02, nsim = 1000, seed = 1)
  th <- 0.02
  d <- (1 + th) * (1 + 2 * th)
  expect_equal(r$locus$mp[1], 2 * (th + (1 - th) * 0.1) * th / d,
               tolerance = 1e-14)
  expect_identical(alfreq(prof, cnt, nsim = 100, seed = 1)$mp, 0)
  expect_true(r$up > 0)
  expect_equal(r$locus$mp[2],
               (2 * th + (1 - th) * 0.3) * (3 * th + (1 - th) * 0.3) /
                 ((1 + th) * (1 + 2 * th)), tolerance = 1e-14)
  expect_identical(alfreq(prof, cnt, nsim = 500, seed = 4),
                   alfreq(prof, cnt, nsim = 500, seed = 4))
})

test_that("alfreq refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
  cnt <- data.frame(locus = "L", allele = c("a", "b"), n = c(1, 2))
  e(alfreq(prof, data.frame(locus = "M", allele = "a", n = 1)),
    "alfreq: marker L of `prof` is not in `cnt`.")
  e(alfreq(rbind(prof, prof), cnt), "give each marker once")
  e(alfreq(prof, transform(cnt, n = c(1.5, 2))), "whole numbers from 0")
  e(alfreq(prof, cnt, q = 1), "alfreq: `q` must be in (0, 1).")
  e(alfreq(prof, cnt, nsim = 10), "alfreq: `nsim` must be between 100")
})
