test_that("jdgdm shares reproduce the specification's numbers", {
  s <- .j2dmsh(c(cj = 0.113, cJ = 0.105, cG = 0.102, cd = 0.085))
  expect_equal(unname(round(s, 4)), c(0.2857, 0.1071, 0.6071))
  expect_equal(sum(s), 1, tolerance = 1e-15)
})

test_that("jdgdm reproduces a hand example", {
  # six cases, the judges release 1-3 (rate 0.5) with one failure (case 1)
  y <- c(1, 0, 0, NA, NA, NA)
  rel <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  risk <- c(0.6, 0.1, 0.2, 0.3, 0.4, 0.5)
  jhat <- c(0.8, 0.3, 0.6, 0.5, 0.4, 0.7)
  r <- jdgdm(y, rel, risk, jhat, cells = 2, bins = 1)
  # C_J: release the highest jhat: 1 (fails), 6 (0.5), 3 (0): 1.5 / 6;
  # C_G: cells {1, 3, 6} (mean risk 0.4333) and {2, 4, 5} (0.2667): the
  # second first: 0 + 0.3 + 0.4; C_d: 2, 3, 4: 0.3
  expect_equal(unname(r$c), c(1, 1.5, 0.7, 0.3) / 6, tolerance = 1e-15)
  expect_equal(unname(r$share), c(-5, 8, 4) / 7, tolerance = 1e-14)
  expect_equal(r$rj, 0.5)
  # the same rates through rernkr()
  expect_equal(rernkr(y, rel, -jhat, imp = risk, alpha = 1, bins = 1)$tab$crel,
               r$c[["cJ"]], tolerance = 1e-15)
  # spread: two bins of risk, weighted sd of jhat
  sp <- jdgdm(y, rel, risk, jhat, cells = 2, bins = 1, nq = 2)$spread
  lo <- jhat[risk <= 0.3]
  hi <- jhat[risk > 0.3]
  sdp <- function(v) sqrt(mean((v - mean(v))^2))
  expect_equal(sp$mean, c(mean(lo), mean(hi)), tolerance = 1e-15)
  expect_equal(sp$sd, c(sdp(lo), sdp(hi)), tolerance = 1e-15)
  expect_equal(sp$n, c(3, 3), tolerance = testthat_tolerance())
})

test_that("jdgdm: alpha, weights, order, refusals", {
  set.seed(12)
  n <- 300
  x <- runif(n)
  jh <- plogis(1 - 2 * x + rnorm(n, sd = 0.3))
  rel <- runif(n) < jh
  y <- ifelse(rel, rbinom(n, 1, x), NA)
  r <- jdgdm(y, rel, x, jh, alpha = 2, cells = 10, bins = 5)
  for (sc in list(-jh, x)) {
    expect_true(any(abs(rernkr(y, rel, sc, imp = x, alpha = 2,
                               bins = 5)$tab$crel - r$c) < 1e-14))
  }
  o <- sample(n)
  expect_equal(jdgdm(y[o], rel[o], x[o], jh[o], alpha = 2, cells = 10,
                     bins = 5)$c, r$c, tolerance = testthat_tolerance())
  w <- sample(1:3, n, TRUE)
  i <- rep(seq_len(n), w)
  expect_equal(jdgdm(y, rel, x, jh, w = w, cells = 10, bins = 5)$c,
               jdgdm(y[i], rel[i], x[i], jh[i], cells = 10, bins = 5)$c,
               tolerance = 1e-12)
  expect_error(jdgdm(y, rel, x, jh, alpha = 0.5), "jdgdm: `alpha` must be")
  expect_error(jdgdm(y, rel, x, jh[-1]), "jdgdm: `jhat` must be numbers")
  expect_error(jdgdm(cbind(a = y, b = y), rel, x, jh),
               "jdgdm: `y` and `imp` must be one outcome")
  expect_output(print(r), "jdgdm: at release rate")
})
