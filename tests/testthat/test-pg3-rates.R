# The formulas of the grprr(), dastd() and sirex() help pages.

test_that("grprr() intervals are those of its help", {
  x <- c(a = 120, b = 95)
  n <- c(a = 60000, b = 21000)
  r <- grprr(x, n)
  z <- qnorm(0.975)
  rt <- x / n
  expect_equal(r$rates$lo, unname(rt * exp(-z / sqrt(x))), tolerance = 1e-12)
  expect_equal(r$rates$elo, unname(qgamma(0.025, x) / n), tolerance = 1e-10)
  R <- rt[2] / rt[1]
  expect_equal(r$cmp$lo, unname(R * exp(-z * sqrt(1 / 95 + 1 / 120))),
               tolerance = 1e-12)
  pl <- qbeta(0.025, 95, 120 + 1)
  expect_equal(r$cmp$elo, unname(pl * n[1] / ((1 - pl) * n[2])),
               tolerance = 1e-10)
  dv <- sqrt(95 / n[2]^2 + 120 / n[1]^2)
  expect_equal(r$cmp$dlo, unname(rt[2] - rt[1] - z * dv), tolerance = 1e-12)
  expect_equal(r$rates$rep, unname((x / sum(x)) / (n / sum(n))),
      tolerance = testthat_tolerance())
})

test_that("dastd() rate, variance and gamma interval follow Fay-Feuer", {
  d <- data.frame(s = rep(c("u", "v", "w"), 2), g = rep(c("A", "B"), each = 3),
                  x = c(30, 22, 5, 41, 30, 12),
                  n = c(5000, 9000, 6000, 3000, 8000, 7000))
  sd <- c(u = 2, v = 5, w = 3)
  r <- dastd(d$x, d$n, d$s, grp = d$g, std = sd)
  w <- sd / sum(sd)
  a <- d$g == "A"
  y <- sum(w / d$n[a] * d$x[a])
  v <- sum((w / d$n[a])^2 * d$x[a])
  m <- max(w / d$n[a])
  expect_equal(r$rates$rate[1], y, tolerance = 1e-12)
  expect_equal(r$rates$var[1], v, tolerance = 1e-12)
  expect_equal(r$rates$lo[1], v / (2 * y) * qchisq(0.025, 2 * y^2 / v),
               tolerance = 1e-10)
  expect_equal(r$rates$hi[1], (v + m^2) / (2 * (y + m)) *
                 qchisq(0.975, 2 * (y + m)^2 / (v + m^2)), tolerance = 1e-10)
})

test_that("sirex() expected counts and Marshall shrinkage follow its help", {
  d <- data.frame(area = rep(c("N", "S", "E"), each = 2),
                  age = rep(c("y", "o"), 3), x = c(12, 3, 30, 9, 4, 1),
                  n = c(4000, 2000, 8000, 3000, 1500, 900))
  r <- sirex(d$x, d$n, d$age, d$area)
  rho <- tapply(d$x, d$age, sum) / tapply(d$n, d$age, sum)
  E <- c(tapply(d$n * rho[d$age], d$area, sum))
  O <- c(tapply(d$x, d$area, sum))
  o <- match(r$sir$group, names(E))
  E <- E[o]
  O <- O[o]
  s <- O / E
  mu <- sum(O) / sum(E)
  s2 <- sum(E * (s - mu)^2) / sum(E) - mu / mean(E)
  expect_equal(r$sir$expd, unname(E), tolerance = 1e-12)
  expect_equal(r$sir$sir, unname(s), tolerance = 1e-12)
  if (s2 > 0) {
    a <- mu / s2
    nu <- mu^2 / s2
    expect_equal(r$sir$eb, unname((O + nu) / (E + a)), tolerance = 1e-12)
  } else {
    expect_equal(r$sir$eb, rep(mu, 3), tolerance = 1e-12)
  }
  expect_equal(r$sir$flo, unname(qpois(0.025, E) / E), tolerance = 1e-12)
})
