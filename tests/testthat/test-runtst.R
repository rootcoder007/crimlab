# runtst(): the runs test against its worked examples and against counts
# of every arrangement.

test_that("Gibbons and Chakraborti Example 3.2.1", {
  x <- c("A", "A", "B", "A", "B", "B", "A", "A", "A", "B")
  r <- runtst(x, alt = "greater")
  expect_output(print(r))
  expect_equal(r$stat, 6, tolerance = testthat_tolerance())
  expect_equal(c(r$n1, r$n2), c(6, 4), tolerance = testthat_tolerance())
  expect_equal(r$mean, 5.8)
  expect_equal(r$sd, 1.424, tolerance = 5e-4 / 1.424)
  expect_equal(round(r$p, 4), 0.5952)
  expect_equal(round(r$dist$prob[r$dist$r == 6], 4), 0.2857)
  expect_equal(round(r$pz, 3), 0.583)
  expect_equal(round(abs(r$z), 4), 0.2107)
  expect_equal(runtst(x)$p, 1, tolerance = testthat_tolerance())
  # P(R <= 2) = 0.010 and P(R >= 9) = 0.024 (Table D)
  d <- r$dist
  expect_equal(round(sum(d$prob[d$r <= 2]), 3), 0.010)
  expect_equal(round(sum(d$prob[d$r >= 9]), 3), 0.024)
})

test_that("Example 3.4.1: runs up and down of the tourist counts", {
  x <- c(12362, 12739, 13057, 13955, 14123, 15698, 17523, 18610, 19842,
         20310, 22500, 23080, 21916)
  r <- runtst(x, type = "ud", alt = "less")
  expect_equal(r$stat, 2, tolerance = testthat_tolerance())
  expect_equal(r$n, 13, tolerance = testthat_tolerance())
  d <- r$dist
  expect_equal(round(sum(d$prob[d$r <= 4]), 4), 0.0026)
  expect_equal(r$p, sum(d$prob[d$r <= 2]), tolerance = testthat_tolerance())
  expect_equal(r$mean, 25 / 3, tolerance = testthat_tolerance())
  expect_equal(r$sd, sqrt((16 * 13 - 29) / 90),
      tolerance = testthat_tolerance())
})

test_that("the exact law of R equals the count of all arrangements", {
  for (nn in list(c(3, 4), c(5, 5), c(2, 7))) {
    n <- sum(nn)
    pos <- utils::combn(n, nn[1L])
    runs <- apply(pos, 2L, function(k) {
      a <- seq_len(n) %in% k
      1 + sum(a[-1L] != a[-n])
    })
    want <- table(runs) / ncol(pos)
    x <- rep(c("a", "b"), nn)
    d <- runtst(x)$dist
    expect_equal(d$prob[match(as.numeric(names(want)), d$r)],
                 as.vector(want), tolerance = 1e-12)
    expect_equal(sum(d$prob), 1, tolerance = 1e-12)
    # the moments of the definition
    expect_equal(sum(d$r * d$prob), 1 + 2 * prod(nn) / n, tolerance = 1e-12)
  }
})

test_that("runs up and down: the recursion equals all permutations", {
  perm <- function(v) {
    if (length(v) == 1L) return(list(v))
    do.call(c, lapply(seq_along(v), function(i) {
      lapply(perm(v[-i]), function(p) c(v[i], p))
    }))
  }
  for (m in 3:6) {
    rr <- vapply(perm(seq_len(m)), function(p) {
      s <- diff(p) > 0
      1 + sum(s[-1L] != s[-length(s)])
    }, 0)
    want <- tabulate(rr, m - 1) / length(rr)
    d <- runtst(c(seq_len(m - 1), 0), type = "ud")$dist
    expect_equal(d$prob, want, tolerance = 1e-12)
    ev <- sum(d$r * d$prob)
    expect_equal(ev, (2 * m - 1) / 3, tolerance = 1e-12)
    expect_equal(sum((d$r - ev)^2 * d$prob),
                 if (m == 3) 2 / 9 else (16 * m - 29) / 90, tolerance = 1e-12)
    expect_equal(runtst(c(seq_len(m - 1), 0), type = "ud")$sd^2,
                 sum((d$r - ev)^2 * d$prob), tolerance = 1e-12)
  }
})

test_that("numbers are split at the median, ties to it dropped", {
  x <- c(5, 1, 7, 3, 3, 9, 2, 8)
  r <- runtst(x)
  # median 4: below/above = 0 1 0 1 1 0 ... computed by hand
  a <- x[x != 4] > 4
  expect_equal(r$thr, 4, tolerance = testthat_tolerance())
  expect_equal(r$stat, 1 + sum(a[-1] != a[-length(a)]),
      tolerance = testthat_tolerance())
  r2 <- runtst(c(1, 5, 3, 5, 9), thr = 5)
  expect_equal(c(r2$n1, r2$n2), c(2, 1), tolerance = testthat_tolerance())
  expect_equal(r2$stat, 2, tolerance = testthat_tolerance())
  # a two-valued numeric sequence is used as it is
  expect_equal(runtst(c(0, 0, 1, 1, 0))$stat, 3,
      tolerance = testthat_tolerance())
  expect_identical(runtst(c(TRUE, FALSE, TRUE))$lab, c("FALSE", "TRUE"))
})

test_that("normal approximation as eq. 3.2.11", {
  set.seed(4)
  x <- rbinom(40, 1, 0.5)
  r <- runtst(x, alt = "less")
  n1 <- sum(x == 0)
  n2 <- sum(x == 1)
  n <- 40
  mu <- 1 + 2 * n1 * n2 / n
  s <- sqrt(2 * n1 * n2 * (2 * n1 * n2 - n) / (n^2 * (n - 1)))
  expect_equal(r$pz, pnorm((r$stat + 0.5 - mu) / s), tolerance = 1e-12)
  # runs.test() of tseries (no continuity correction), stored in
  # ref/runtst.txt by dev/ref/runtst.R
  tr <- refget("runtst")
  expect_equal(sum(x), tr$inp, info = "inputs changed")
  expect_equal(tr$z, (r$stat - mu) / s, tolerance = 1e-10)
})

test_that("missing values, refusals, invariance", {
  expect_error(runtst(c(1, NA, 2, 3)), "narm")
  expect_equal(runtst(c(1, NA, 0, 1), narm = TRUE)$stat, 3,
      tolerance = testthat_tolerance())
  expect_error(runtst(c("a", "b", "c")), "two kinds")
  expect_error(runtst(c(1, 1, 1)), "two kinds")
  expect_error(runtst(c(1, 2, 3), thr = 5), "both kinds")
  expect_error(runtst(c(1, 2, 3, 4), type = "ud", thr = 2), "thr")
  expect_error(runtst(c("a", "b"), type = "ud"), "numbers")
  expect_error(runtst(c(1, 1, 2)), NA)
  expect_error(runtst(c(1, 2, 2), type = "ud"), "three values")
  expect_error(runtst(list(1, 2)), "must be numbers")
  expect_error(runtst(1:5, alt = "up"), "alt")
  # swapping the kinds changes nothing
  x <- c("a", "b", "b", "a", "a", "a", "b")
  y <- ifelse(x == "a", "b", "a")
  expect_equal(runtst(x)$p, runtst(y)$p, tolerance = testthat_tolerance())
  expect_output(print(runtst(x)), "runs above and below")
})
