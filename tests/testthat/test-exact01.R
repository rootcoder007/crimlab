# Interval ends that are exact by construction stay exact on every platform:
# a Wilson interval of 0 successes starts at 0 and one of n at n ends at 1,
# also where a compiler fuses a product and a sum (arm64), which left the
# lower end of svypci() at 1.6e-18 on r-universe (src/kutil.h wilson()).

test_that("svypci(), smlci() and grprr() put Wilson's ends at 0 and 1", {
  wl <- svypci(c(0, 1), 0.02, 100, df = 20, method = "wilson")
  expect_identical(wl[["lo"]][1L], 0)
  expect_identical(wl[["hi"]][2L], 1)
  for (n in c(1, 7, 100, 12345)) {
    r <- smlci(c(0, n), c(n, n), method = "wilson")
    expect_identical(r$lo[1L], 0)
    expect_identical(r$hi[2L], 1)
  }
  g <- grprr(c(0, 5), c(5, 5), grp = c("a", "b"), type = "prop")
  lo <- grepl("lo", names(g$rates), fixed = TRUE)
  expect_identical(min(unlist(g$rates[, lo])), 0)
})

test_that("the exact form agrees with the textbook one inside (0, 1)", {
  # (p + z^2 / 2n -+ z sqrt(p (1 - p) / n + z^2 / 4n^2)) / (1 + z^2 / n)
  z <- stats::qnorm(0.975)
  for (x in c(1, 3, 17)) {
    n <- 40
    p <- x / n
    mid <- p + z^2 / (2 * n)
    half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
    r <- smlci(x, n, method = "wilson")
    expect_equal(c(r$lo, r$hi), c(mid - half, mid + half) / (1 + z^2 / n),
                 tolerance = 1e-14)
  }
})
