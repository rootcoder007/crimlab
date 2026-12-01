# sndcmp(): references stats::decompose() and stats::stl() (base R,
# independent code: Fortran for STL), the values of the specification, and
# the strength formula typed out.

sx <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)

test_that("sndcmp: the classical decomposition is decompose()'s", {
  d <- sndcmp(sx, per = 4)
  expect_equal(d$figure$effect, c(-0.53125, 3.46875, -3.447917, 0.510417),
               tolerance = 1e-6)
  expect_equal(d$comp$trend[3:14],
               c(11.125, 11.375, 11.625, 11.875, 12.25, 12.75, 13.125, 13.5,
                 13.875, 14.25, 14.75, 15.125))
  expect_equal(d$comp$remainder[3:6], c(0.3229, 0.1146, -0.0938, -0.3438),
               tolerance = 1e-3)
  m <- sndcmp(sx, per = 4, type = "mult")
  expect_equal(m$figure$effect, c(0.964674, 1.263098, 0.726887, 1.045341),
               tolerance = 1e-6)
  expect_equal(d$strength[["seasonal"]], 0.9871101, tolerance = 1e-7)
  for (ty in c("add", "mult")) {
    for (y in list(ts(sx, frequency = 4), AirPassengers, nottem,
                   ts(c(sx, 11, 16, 9), frequency = 5))) {
      r <- sndcmp(y, type = ty)
      ref <- decompose(y, if (ty == "add") "additive" else "multiplicative")
      expect_equal(r$comp$trend, as.vector(ref$trend), tolerance = 1e-12)
      expect_equal(r$comp$seasonal, as.vector(ref$seasonal),
                   tolerance = 1e-12)
      expect_equal(r$comp$remainder, as.vector(ref$random),
                   tolerance = 1e-12)
      expect_equal(r$figure$effect[r$comp$season[seq_len(r$per)]],
                   as.vector(ref$figure), tolerance = 1e-12)
    }
  }
  # the strength typed out
  ok <- !is.na(d$comp$remainder)
  rr <- d$comp$remainder[ok]
  expect_equal(d$strength[["trend"]],
               max(0, 1 - var(rr) / var(d$comp$trend[ok] + rr)),
                   tolerance = testthat_tolerance())
  expect_equal(d$comp$adjusted, sx - d$comp$seasonal,
      tolerance = testthat_tolerance())
  # missing values inside the series (which decompose() refuses): the
  # trend is missing where its window holds one, the figure averages what
  # is left
  y <- AirPassengers
  y[c(30, 31, 77)] <- NA
  r <- sndcmp(y)
  tr <- as.vector(stats::filter(y, c(0.5, rep(1, 11), 0.5) / 12))
  expect_equal(r$comp$trend, tr, tolerance = 1e-12)
  dt <- as.vector(y) - tr
  fg <- tapply(dt, (seq_along(dt) - 1) %% 12, mean, na.rm = TRUE)
  expect_equal(r$figure$effect, as.vector(fg - mean(fg)), tolerance = 1e-12)
  # missing values at the ends only, as decompose() takes them
  y <- ts(c(NA, NA, as.vector(nottem)[-(1:2)]), frequency = 12)
  expect_equal(sndcmp(y)$comp$seasonal, as.vector(decompose(y)$seasonal),
               tolerance = 1e-12)
  # a ts that starts in the third season labels the seasons so
  r <- sndcmp(ts(sx, frequency = 4, start = c(2000, 3)))
  expect_identical(r$comp$season[1:3], c(3, 4, 1))
})

test_that("sndcmp: STL equals stl() step for step", {
  cfg <- list(
    list(y = nottem, a = list(), b = list(s.window = "periodic")),
    list(y = nottem, a = list(ns = 7), b = list(s.window = 7)),
    list(y = log(AirPassengers), a = list(ns = 13, robust = TRUE),
         b = list(s.window = 13, robust = TRUE)),
    list(y = co2, a = list(ns = 21, sdeg = 1, tdeg = 0),
         b = list(s.window = 21, s.degree = 1, t.degree = 0)),
    list(y = co2, a = list(ns = 9, nt = 41, nl = 15, sjump = 1, tjump = 3,
                           ljump = 7),
         b = list(s.window = 9, t.window = 41, l.window = 15, s.jump = 1,
                  t.jump = 3, l.jump = 7)),
    list(y = UKDriverDeaths, a = list(ns = 11, ni = 3, no = 4),
         b = list(s.window = 11, inner = 3, outer = 4)),
    list(y = ts(sx, frequency = 4), a = list(ns = 7), b = list(s.window = 7)),
    list(y = ts(c(sx, 18), frequency = 4), a = list(ns = 7, robust = TRUE),
         b = list(s.window = 7, robust = TRUE)),
    list(y = ldeaths, a = list(ns = 8, nt = 10),
         b = list(s.window = 8, t.window = 10))
  )
  # stl() of the current R, stored (dev/ref/sndstl.R): per component its
  # sum, sum of squares and five values (stl() of R 4.1 differs)
  ref <- refget("sndstl")
  dg <- function(v) {
    n <- length(v)
    c(sum(v), sum(v^2), v[c(1L, 2L, n %/% 2L, n - 1L, n)])
  }
  for (k in seq_along(cfg)) {
    g <- cfg[[k]]
    r <- do.call(sndcmp, c(list(g$y, mthd = "stl"), g$a))
    s <- ref$cases[[k]]
    expect_equal(dg(r$comp$trend), s$trend, tolerance = 1e-12,
                 info = paste("case", k))
    expect_equal(dg(r$comp$seasonal), s$seasonal, tolerance = 1e-12,
                 info = paste("case", k))
    expect_equal(dg(r$comp$remainder), s$remainder, tolerance = 1e-10,
                 info = paste("case", k))
    expect_equal(dg(r$rw), s$rw, tolerance = 1e-12, info = paste("case", k))
    expect_equal(unname(r$par[c("ns", "nt", "nl", "sdeg", "tdeg", "ldeg",
                                "sjump", "tjump", "ljump", "ni", "no")]),
                 s$par, info = paste("case", k))
  }
  # multiplicative STL: the decomposition of the logarithm, as factors
  m <- sndcmp(AirPassengers, mthd = "stl", type = "mult", ns = 13)
  expect_equal(dg(m$comp$trend), ref$mult$trend,
               tolerance = testthat_tolerance())
  expect_equal(dg(m$comp$remainder), ref$mult$remainder, tolerance = 1e-10)
  expect_equal(m$comp$adjusted, as.vector(AirPassengers) / m$comp$seasonal,
      tolerance = testthat_tolerance())
})

test_that("sndcmp: constants, row order of seasons, print, plot, errors", {
  c0 <- sndcmp(rep(5, 12), per = 4)
  expect_true(all(is.na(c0$strength)))
  expect_equal(c0$figure$effect, rep(0, 4), tolerance = testthat_tolerance())
  s0 <- sndcmp(rep(5, 12), per = 4, mthd = "stl", ns = 7)
  expect_equal(s0$comp$trend, rep(5, 12), tolerance = testthat_tolerance())
  expect_output(print(sndcmp(sx, per = 4)), "sndcmp: 16 periods")
  pdf(NULL)
  p <- plot(sndcmp(nottem, mthd = "stl"))
  dev.off()
  expect_named(p, c("t", "y", "trend", "seasonal", "remainder"))
  errs("sndcmp", list(
    list("`y`", "a", per = 4),
    list("`per`", sx, per = 1),
    list("`per`", sx),
    list("two periods", sx[1:7], per = 4),
    list("more than two periods", sx[1:8], per = 4, mthd = "stl"),
    list("positive", c(0, sx), per = 4, type = "mult"),
    list("`y`", c(NA, sx), per = 4, mthd = "stl"),
    list("`ns`", sx, per = 4, mthd = "stl", ns = "weekly"),
    list("`sdeg`", sx, per = 4, mthd = "stl", ns = 7, sdeg = 2),
    list("`ni`", sx, per = 4, mthd = "stl", ni = 0),
    list("`sjump`", sx, per = 4, mthd = "stl", sjump = 0.5),
    list("`start`", sx, per = 4, start = 5),
    list("a season has no value", replace(c(sx, sx[1:8]), c(9, 17), NA),
         per = 8)
  ))
})
