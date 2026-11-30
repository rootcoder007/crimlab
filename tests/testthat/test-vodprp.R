# vodprp(): solar times, the inter-twilight window, the raw and the
# adjusted odds ratios. References: the Meeus/NOAA equations typed from
# the help page, published-method values of the specification (computed
# by hand with the NOAA fractional-year equations), glm() with a natural
# spline (nsb() of helper.R: the space of the splines package's ns()), and
# the cluster sandwich written out (sandwich's vcovCL(), HC0, cadjust).

nash <- c(36.1627, -86.7816)

test_that("vodprp: the solar position is the Meeus/NOAA formula", {
  jd <- as.numeric(as.Date("2018-06-21")) + 2440587.5 + 1200 / 1440
  tc <- (jd - 2451545) / 36525
  rd <- pi / 180
  l0 <- (280.46646 + tc * (36000.76983 + 0.0003032 * tc)) %% 360
  m <- 357.52911 + tc * (35999.05029 - 0.0001537 * tc)
  e <- 0.016708634 - tc * (0.000042037 + 0.0000001267 * tc)
  cc <- (1.914602 - tc * (0.004817 + 0.000014 * tc)) * sin(m * rd) +
    (0.019993 - 0.000101 * tc) * sin(2 * m * rd) + 0.000289 * sin(3 * m * rd)
  om <- 125.04 - 1934.136 * tc
  lam <- l0 + cc - 0.00569 - 0.00478 * sin(om * rd)
  eps <- 23 + (26 + (21.448 - tc * (46.815 + tc * (0.00059 -
                                                     0.001813 * tc))) / 60) /
    60 + 0.00256 * cos(om * rd)
  y <- tan(eps / 2 * rd)^2
  ee <- 4 / rd * (y * sin(2 * l0 * rd) - 2 * e * sin(m * rd) +
                    4 * e * y * sin(m * rd) * cos(2 * l0 * rd) -
                    y^2 * sin(4 * l0 * rd) / 2 - 5 * e^2 * sin(2 * m * rd) / 4)
  p <- .vdpos(jd)
  expect_equal(p$dec, asin(sin(eps * rd) * sin(lam * rd)), tolerance = 1e-13)
  expect_equal(p$eq, ee, tolerance = 1e-12)
  # the event solves m = 720 - 4 (lon - H) - E at the sun of time m
  j0 <- as.numeric(as.Date("2018-06-21")) + 2440587.5
  s <- .vdsun(j0, nash[1], nash[2], 96)
  q <- .vdpos(j0 + s$dusk / 1440)
  h <- acos(cos(96 * rd) / (cos(nash[1] * rd) * cos(q$dec)) -
              tan(nash[1] * rd) * tan(q$dec)) / rd
  expect_equal(s$dusk, 720 - 4 * (nash[2] - h) - q$eq, tolerance = 1e-8)
})

test_that("vodprp: sunrise, sunset and dusk agree with the hand values", {
  d <- c("2018-06-21", "2018-12-21", "2018-03-20")
  v <- vodprp(d, rep(12, 3), rep("a", 3), nash[1], nash[2])$stops
  # UTC hours by the NOAA fractional-year equations (the specification);
  # the two methods differ by up to 1.5 minutes, the published accuracy
  expect_lt(max(abs(v$set - c(25.1203, 22.5994, 23.9714))), 2 / 60)
  expect_lt(max(abs(v$dusk - c(25.6267, 23.0773, 24.3984))), 2 / 60)
  expect_lt(max(abs(v$rise - c(10.4967, 12.9030, 11.8691))), 2 / 60)
  # local clock time is UTC plus the offset
  w <- vodprp(d, rep(12, 3), rep("a", 3), nash[1], nash[2], tz = -5)$stops
  expect_equal(w$set, v$set - 5, tolerance = testthat_tolerance())
  # polar day at Tromso: no sunset, no dusk
  p <- vodprp("2018-06-21", 12, "a", 69.65, 18.96, tz = 2)$stops
  expect_true(all(is.na(unlist(p[1:4]))))
  # polar night: no sunrise, but the twilight events exist
  p <- vodprp("2018-12-21", 12, "a", 69.65, 18.96, tz = 1)$stops
  expect_true(is.na(p$rise))
  expect_true(is.na(p$set))
  expect_false(is.na(p$dusk))
})

test_that("vodprp: the window and the light of each stop", {
  d <- rep(c("2018-06-21", "2018-12-21"), each = 4)
  tm <- c("19:00", "20:20", "21:00", "12:00", "19:00", "17:30", "12:00",
          "00:00")
  g <- c("a", "b", "a", "b", "b", "a", "a", "b")
  tz <- rep(c(-5, -6), each = 4)
  # too few stops for the spline: a warning, no adjusted ratio
  expect_warning(v <- vodprp(d, tm, g, nash[1], nash[2], tz = tz),
                 "too few for the knots")
  s <- v$stops
  h <- c(19, 20 + 1 / 3, 21, 12, 19, 17.5, 12, 0)
  lo <- min(s$dusk)
  hi <- max(s$dusk)
  want <- ifelse(h <= s$set, "day", "twilight")
  want <- ifelse(h >= s$dusk, "night", want)
  want <- ifelse(h < lo | h > hi, "outside", want)
  expect_identical(s$light, want)
  expect_identical(s$light, c("day", "twilight", "outside", "outside",
                              "night", "night", "outside", "outside"))
  expect_equal(unname(v$win[c("lo", "hi")]), c(lo, hi),
      tolerance = testthat_tolerance())
  expect_equal(unname(v$win[c("n", "kept", "light", "dark", "twil",
                              "outside", "miss")]), c(8, 3, 1, 2, 1, 4, 0),
                                  tolerance = testthat_tolerance())
  expect_equal(v$win[["midn"]], 1 / 8, tolerance = testthat_tolerance())
  # drop = FALSE counts twilight as daylight
  f <- suppressWarnings(vodprp(d, tm, g, nash[1], nash[2], tz = tz,
                               drop = FALSE))
  expect_identical(f$stops$light[2], "day")
  # a missing time, date or group is left out and counted
  m <- suppressWarnings(vodprp(c(d, NA), c(tm, "19:00"), c(g, "a"),
                               nash[1], nash[2], tz = c(tz, -5)))
  expect_equal(m$win[["miss"]], 1, tolerance = testthat_tolerance())
  expect_true(is.na(m$stops$light[9]))
  # the morning window: dark at or before dawn, light from sunrise
  mt <- c("04:00", "05:00", "06:00", "12:00", "06:00", "07:00", "05:00",
          "08:00")
  mo <- suppressWarnings(vodprp(d, mt, g, nash[1], nash[2], tz = tz,
                                win = "morning"))
  s <- mo$stops
  hm <- c(4, 5, 6, 12, 6, 7, 5, 8)
  want <- ifelse(hm >= s$rise, "day", "twilight")
  want <- ifelse(hm <= s$dawn, "night", want)
  want <- ifelse(hm < min(s$dawn) | hm > max(s$dawn), "outside", want)
  expect_identical(s$light, want)
})

sim <- function(seed = 2, n = 4000, k = 3) {
  set.seed(seed)
  d <- as.Date("2018-01-01") + sample(0:364, n, TRUE)
  h <- runif(n, 16.5, 21.5)
  cdt <- d >= as.Date("2018-03-11") & d < as.Date("2018-11-04")
  g <- sample(c("w", "b", "h")[seq_len(k)], n, TRUE)
  list(d = d, h = h, g = g, tz = ifelse(cdt, -5, -6))
}

test_that("vodprp: the raw ratio is vodtst's, with Woolf's interval", {
  s <- sim()
  v <- vodprp(s$d, s$h, s$g, nash[1], nash[2], tz = s$tz, ref = "w",
              level = 0.9)
  kept <- v$stops$light %in% c("day", "night")
  tb <- table(factor(s$g[kept]), v$stops$light[kept])
  expect_equal(as.matrix(v$tab), unclass(tb)[, c("day", "night")],
               ignore_attr = TRUE)
  expect_identical(rownames(v$tab), c("b", "h", "w"))
  r <- (tb[, "day"] / tb["w", "day"]) / (tb[, "night"] / tb["w", "night"])
  se <- sqrt(1 / tb[, "day"] + 1 / tb["w", "day"] + 1 / tb[, "night"] +
               1 / tb["w", "night"])
  expect_equal(v$or$raw, unname(r), tolerance = testthat_tolerance())
  z <- qnorm(0.95)
  expect_equal(v$or$rlo[1:2], unname(r * exp(-z * se))[1:2],
      tolerance = testthat_tolerance())
  expect_equal(v$or$rhi[1:2], unname(r * exp(z * se))[1:2],
      tolerance = testthat_tolerance())
  expect_equal(v$or$raw, vodtst(v$tab, ref = "w")$ratio,
      tolerance = testthat_tolerance())
  # row order does not matter
  o <- sample(length(s$d))
  v2 <- vodprp(s$d[o], s$h[o], s$g[o], nash[1], nash[2], tz = s$tz[o],
               ref = "w", level = 0.9)
  expect_equal(v2$or, v$or, tolerance = 1e-10)
})

test_that("vodprp: the adjusted ratio is the logit with a natural spline", {
  s <- sim()
  v <- vodprp(s$d, s$h, s$g, nash[1], nash[2], tz = s$tz, ref = "w", k = 4)
  kept <- v$stops$light %in% c("day", "night")
  kn <- v$knots
  expect_length(kn, 4L)
  dd <- data.frame(g = s$g, h = s$h, dark = v$stops$light == "night",
                   date = s$d)[kept, ]
  expect_equal(kn, unname(quantile(dd$h, c(0.05, 0.35, 0.65, 0.95))),
      tolerance = testthat_tolerance())
  for (gg in c("b", "h")) {
    sub <- dd[dd$g %in% c(gg, "w"), ]
    f <- glm(I(g == gg) ~ dark + nsb(h, kn[2:3], kn[c(1, 4)]),
             binomial, sub, control = glm.control(epsilon = 1e-12))
    i <- match(gg, v$or$group)
    expect_equal(v$or$b[i], unname(coef(f)["darkTRUE"]), tolerance = 1e-8)
    se <- sqrt(vcov(f)["darkTRUE", "darkTRUE"])
    expect_equal(v$or$se[i], se, tolerance = 1e-6)
    expect_equal(v$or$adj[i], exp(-v$or$b[i]), tolerance = testthat_tolerance())
    expect_equal(v$or$lo[i], exp(-v$or$b[i] - qnorm(0.975) * se),
                 tolerance = 1e-6)
    expect_equal(v$or$p[i], 2 * pnorm(-abs(v$or$b[i] / se)),
                 tolerance = 1e-6)
    expect_equal(v$or$n[i], nrow(sub), tolerance = testthat_tolerance())
  }
  # day of the week, strata and clustering by date
  st <- rep(c("n", "s"), length.out = length(s$d))
  v <- vodprp(s$d, s$h, s$g, nash[1], nash[2], tz = s$tz, ref = "w", k = 3,
              dow = TRUE, by = st, clus = s$d)
  kn <- v$knots
  dd$st <- st[kept]
  dd$wd <- weekdays(dd$date)
  sub <- dd[dd$g %in% c("b", "w"), ]
  f <- glm(I(g == "b") ~ dark + nsb(h, kn[2], kn[c(1, 3)]) +
             factor(wd) + st, binomial, sub,
           control = glm.control(epsilon = 1e-12))
  expect_equal(v$or$b[1], unname(coef(f)["darkTRUE"]), tolerance = 1e-8)
  # the cluster-robust variance from its definition
  x <- model.matrix(f)
  u <- rowsum(x * (f$y - fitted(f)), format(sub$date))
  q <- nrow(u)
  vv <- vcov(f) %*% crossprod(u) %*% vcov(f) * q / (q - 1)
  expect_equal(v$or$se[1], sqrt(vv["darkTRUE", "darkTRUE"]),
               tolerance = 1e-6)
})

test_that("vodprp: the logit on the specification's grouped table", {
  dk <- rep(0:1, each = 4)
  bl <- rep(c(1, 0), 4)
  hr <- rep(c(17.5, 17.5, 18.5, 18.5), 2)
  n <- c(30, 60, 28, 52, 40, 50, 35, 45)
  i <- rep(seq_along(n), n)
  f <- .vdlgt(cbind(1, dk[i], hr[i] == 18.5), bl[i])
  # the values of glm() on the grouped table, weights n
  expect_equal(f$b[2], 0.421678, tolerance = 1e-6)
  expect_equal(sqrt(f$v[2, 2]), 0.223676, tolerance = 1e-5)
  # separation: no fit
  expect_null(.vdlgt(cbind(1, c(0, 0, 1, 1)), c(0, 0, 1, 1)))
})

test_that("vodprp: separation, Olson zones, factors and errors", {
  s <- sim(k = 2)
  g <- s$g
  v0 <- vodprp(s$d, s$h, g, nash[1], nash[2], tz = s$tz)
  dark <- v0$stops$light == "night"
  g[dark & g == "b"] <- "w"
  g[!dark & v0$stops$light == "day"][1] <- "z"
  wn <- new.env()
  wn$w <- character(0)
  v <- withCallingHandlers(
    vodprp(s$d, s$h, g, nash[1], nash[2], tz = s$tz, ref = "w"),
    warning = function(e) {
      wn$w <- c(wn$w, conditionMessage(e))
      invokeRestart("muffleWarning")
    }
  )
  w <- wn$w
  expect_true(any(grepl("no adjusted ratio for group b", w, fixed = TRUE)))
  expect_true(is.na(v$or$adj[1]))
  # an Olson name gives the offsets with their daylight saving
  a <- vodprp(s$d, s$h, s$g, nash[1], nash[2], tz = "America/Chicago")
  b <- vodprp(s$d, s$h, s$g, nash[1], nash[2], tz = s$tz)
  expect_equal(a$or, b$or, tolerance = testthat_tolerance())
  # factors and numbers as groups
  f <- vodprp(s$d, s$h, factor(s$g), nash[1], nash[2], tz = s$tz)
  expect_equal(f$or, b$or, tolerance = testthat_tolerance())
  # nothing in the window: the solar times only
  e <- vodprp("2018-06-21", 3, "a", nash[1], nash[2], tz = -5)
  expect_null(e$tab)
  expect_output(print(e), "no stop in the window")
  expect_output(print(b), "vodprp: window")
  errs("vodprp", list(
    list("`date`", "June", 1, "a", 0, 0),
    list("`time`", "2018-06-21", "25:00", "a", 0, 0),
    list("`time`", "2018-06-21", "7 pm", "a", 0, 0),
    list("`time`", "2018-06-21", c(1, 2), "a", 0, 0),
    list("`grp`", "2018-06-21", 1, c("a", "b"), 0, 0),
    list("`lat`", "2018-06-21", 1, "a", 91, 0),
    list("`lon`", "2018-06-21", 1, "a", 0, c(1, 2, 3)),
    list("`tz`", "2018-06-21", 1, "a", 0, 0, tz = "Mars/Base"),
    list("`tz`", "2018-06-21", 1, "a", 0, 0, tz = 20),
    list("`zen`", "2018-06-21", 1, "a", 0, 0, zen = 90),
    list("`k`", "2018-06-21", 1, "a", 0, 0, k = 8),
    list("`ref`", s$d, s$h, s$g, nash[1], nash[2], tz = s$tz, ref = "q"),
    list("`x`", s$d, s$h, s$g, nash[1], nash[2], tz = s$tz,
         x = rep(NA_real_, length(s$d))),
    list("`clus`", s$d, s$h, s$g, nash[1], nash[2], tz = s$tz, clus = 1:2),
    list("`level`", "2018-06-21", 1, "a", 0, 0, level = 1)
  ))
})
