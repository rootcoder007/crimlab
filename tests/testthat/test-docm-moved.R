# The formulas of the pages of lfspec(), polex(), clprep() and tabrpt(),
# computed from their definitions and compared with the functions.

test_that("lfspec() inverts spherical Mercator and centres on the means", {
  R <- 6378137
  xy <- data.frame(x = c(-8837000, -8826000, 1e6, -2e5),
                   y = c(5403000, 5418000, -3e6, 7.5e6))
  r <- lfspec(spobj(xy, c("x", "y"), 3857))
  lon <- 180 / pi * xy$x / R
  lat <- 180 / pi * (2 * atan(exp(xy$y / R)) - pi / 2)
  expect_equal(unname(r$points[, "lon"]), lon, tolerance = 1e-13)
  expect_equal(unname(r$points[, "lat"]), lat, tolerance = 1e-13)
  expect_equal(unname(r$center), c(mean(lon), mean(lat)), tolerance = 1e-13)
  expect_named(r$center, c("lon", "lat"))
  ll <- data.frame(lon = c(-79.4, -79.3, -79.0), lat = c(43.6, 43.7, 44))
  g <- lfspec(spobj(ll))
  expect_equal(unname(g$points), unname(as.matrix(ll)), tolerance = 0)
  expect_equal(unname(g$center), c(mean(ll$lon), mean(ll$lat)),
               tolerance = 1e-15)
  expect_identical(g$zoom, 8L)
  expect_identical(g$provider, "OpenStreetMap")
})

test_that("polex() is the generating model of its help, draw for draw", {
  seed <- 7
  set.seed(seed)
  N <- round(40000 + 210000 * stats::runif(20))
  a <- 30 + 5 * stats::rnorm(20)
  m <- 1.5 * stats::rnorm(36)
  i <- rep(1:20, each = 36)
  t <- rep(1:36, 20)
  s <- c(13, 19, 25, NA)[(i - 1) %% 4 + 1]
  r <- as.numeric(!is.na(s) & t >= s)
  lam <- pmax(1, a[i] + m[t] + 0.05 * t - 3 * r)
  crimes <- stats::rpois(720, lam * N[i] / 1e5)
  crm <- round(lam + stats::rnorm(720), 3)
  arr <- round(0.4 * lam + 1.2 * r + 0.8 * stats::rnorm(720), 3)
  p <- polex(seed)
  expect_identical(p$district, sprintf("D%02d", i))
  expect_identical(p$region, paste0("R", (i - 1) %% 4 + 1))
  expect_identical(p$month, t)
  expect_identical(p$refmonth, s)
  expect_identical(p$reformed, r)
  expect_equal(p$population, N[i], tolerance = 0)
  expect_equal(p$logpop, log(N[i]), tolerance = 1e-15)
  expect_identical(p$crimes, as.integer(crimes))
  expect_equal(p$crmrate, crm, tolerance = 1e-12)
  expect_equal(p$arrrate, arr, tolerance = 1e-12)
})

test_that("clprep() pct, pop, the 99th-percentile cap and gent rule", {
  pre <- function(arg, column, recode) {
    data.frame(preset = "t", generic = "cntreg", arg = arg,
               column = column, recode = recode)
  }
  d <- data.frame(share = c(12.5, 40, 99), cnt = c(30, 12, 7),
                  rate = c(6, 2.4, 0.35))
  p <- clprep(d, pre("y", "share", "pct"))
  expect_equal(p$y, d$share / 100, tolerance = 1e-15)
  p <- clprep(d, pre(c("recipe", "y"), c("pop", "pop"),
                     c("cnt;rate;1000", "")))
  expect_equal(p$y, d$cnt / d$rate * 1000, tolerance = 1e-15)
  # pairc: days capped at their type-7 99th percentile, text counts as 0
  set.seed(2)
  days <- as.character(c(round(stats::rexp(150, 1 / 20)), 900))
  days[5] <- "n/a"
  e <- data.frame(Region_AtTimeOfPlacement = rep(c("E", "W"), length = 151),
                  Region_MostRecentPlacement = "E",
                  NumberConsecutiveDays_Segregation = days)
  p <- clprep(e, pre(c("recipe", "y", "grp"), c("pairc", "yc", "tc"),
                     c("", "", "")))
  y <- suppressWarnings(as.numeric(days))
  y[is.na(y)] <- 0
  n <- length(y)
  h <- (n - 1) * 0.99 + 1
  o <- sort(y)
  q99 <- o[floor(h)] + (h - floor(h)) * (o[ceiling(h)] - o[floor(h)])
  expect_equal(p$y, pmin(y, q99), tolerance = 1e-15)
  expect_identical(p$grp, as.integer(e$Region_AtTimeOfPlacement != "E"))
  expect_lt(max(p$y), 900)
  # gent: quantiles over all rows, eligible <= Q_p1, gentrified >= Q_p2
  set.seed(4)
  g <- data.frame(inc = stats::runif(40), rent = stats::runif(40),
                  colg = stats::runif(40), rentg = stats::runif(40))
  p <- clprep(g, pre(c("recipe", "y"), c("gent", "gent"),
                     c("inc,rent,colg,rentg", "")))
  q7 <- function(v, pr) {
    o <- sort(v)
    h <- (length(o) - 1) * pr + 1
    o[floor(h)] + (h - floor(h)) * (o[ceiling(h)] - o[floor(h)])
  }
  el <- g$inc <= q7(g$inc, 0.5) & g$rent <= q7(g$rent, 0.5)
  gr <- el & g$colg >= q7(g$colg, 0.667) & g$rentg >= q7(g$rentg, 0.667)
  w0 <- ifelse(el, "eligible", "ineligible")
  want <- ifelse(gr, "gentrified", w0)
  expect_identical(as.character(p$y), want)
})

test_that("tabrpt() rates pool the periods of a group", {
  d <- data.frame(year = rep(2019:2022, 2), svc = rep(c("A", "B"), each = 4),
                  n = c(120, 131, 98, 105, 30, 28, 41, 25),
                  pop = c(50000, 51000, 52000, 53000, 12000, 12000, 12500,
                          13000))
  r <- tabrpt(d, "n", "year", by = "svc", pop = "pop", per = 1000)
  want <- 1000 * tapply(d$n, d$svc, sum) / tapply(d$pop, d$svc, sum)
  expect_identical(r$rates$rates$group, c("A", "B"))
  expect_equal(r$rates$rates$rate, unname(as.vector(want)),
               tolerance = 1e-15)
  r1 <- tabrpt(d[d$svc == "A", ], "n", "year", pop = "pop", per = 1e5)
  expect_equal(r1$rates$rates$rate, 1e5 * d$n[1:4] / d$pop[1:4],
               tolerance = 1e-15)
})
