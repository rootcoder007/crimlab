# svystd(): the worked example and a hand computation; rates,
# differences and ratios against stored values of survey 4.5
# (svystandardize(), dev/ref-svyr.R) and survey itself when installed;
# replicates; empty cells, missing values and the refusals.

s <- data.frame(
  st = rep(1:2, each = 6), psu = rep(1:6, each = 2),
  w = c(2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6),
  y = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0), age = rep(c("y", "o"), 6)
)
sh <- c(o = 0.4, y = 0.6)
d <- svrdata()
RW <- svrboot(d)
pop <- c(a1 = 300, a2 = 500, a3 = 200)

test_that("the worked example is reproduced by hand", {
  r <- svystd(s$y, s$w, s$age, NULL, sh, s$st, s$psu)
  expect_equal(r$cell$rate, c(0.48, 0.4090909), tolerance = 1e-6)
  expect_equal(c(r$est$est, r$est$se), c(0.43745, 0.1119), tolerance = 1e-4)
  # by hand: influence values summed over units, centred within strata
  o <- s$age == "o"
  ro <- sum((s$w * s$y)[o]) / sum(s$w[o])
  ry <- sum((s$w * s$y)[!o]) / sum(s$w[!o])
  z <- ifelse(o, 0.4 * s$w * (s$y - ro) / sum(s$w[o]),
              0.6 * s$w * (s$y - ry) / sum(s$w[!o]))
  zu <- tapply(z, s$psu, sum)
  v <- sum(tapply(zu, rep(1:2, each = 3), function(u) {
    3 / 2 * sum((u - mean(u))^2)
  }))
  expect_equal(r$est$est, 0.4 * ro + 0.6 * ry, tolerance = 1e-14)
  expect_equal(r$est$se, sqrt(v), tolerance = 1e-13)
  expect_identical(c(r$est$df, r$est$n), c(4, 12))
  expect_null(r$cmp)
  g <- svystd(s$y, s$w, s$age, s$st, sh, s$st, s$psu)
  expect_equal(g$est$est, c(0.54857, 0.4), tolerance = 1e-4)
  expect_equal(g$est$se, c(0.2736, 0.032), tolerance = 1e-3)
  expect_output(print(g), "standardised over 2 levels \\(taylor\\)")
})

test_that("rates and comparisons agree with the stored values of survey", {
  r <- svystd(d$v, d$w, d$age, d$sex, pop, d$region, d$block)
  expect_equal(c(r$est$est, r$est$se),
               c(0.256153172082426, 0.2890301334656, 0.051543323096421,
                 0.0462027598581), tolerance = 1e-11)
  expect_equal(c(r$cmp$diff, r$cmp$se),
               c(0.0328769613831746, 0.0686188314014524), tolerance = 1e-11)
  expect_equal(r$cmp$ratio, 1.12834883564352, tolerance = 1e-12)
  # the ratio's limits on the log scale, from its standard error
  h <- qt(0.975, 15) * 0.287505346338929 / r$cmp$ratio
  expect_equal(c(r$cmp$rlo, r$cmp$rhi), r$cmp$ratio * exp(c(-h, h)),
               tolerance = 1e-10)
  expect_equal(r$cmp$p, 2 * pt(-abs(r$cmp$stat), 15), tolerance = 1e-14)
  expect_equal(unname(r$std), c(0.3, 0.5, 0.2), tolerance = 1e-15)
  expect_identical(r$cmp$grp, "m")
  f <- svystd(d$v, d$w, d$age, d$sex, pop, d$region, d$block, ref = "m")
  expect_equal(f$cmp$diff, -r$cmp$diff, tolerance = 1e-14)
  expect_equal(f$cmp$se, r$cmp$se, tolerance = 1e-13)
  a <- svystd(d$v, d$w, d$age, std = pop, strata = d$region, psu = d$block)
  expect_equal(c(a$est$est, a$est$se),
               c(0.274523507473823, 0.037390919123693), tolerance = 1e-11)
  # rates with a denominator, per 1,000
  q <- svystd(d$y, d$w, d$age, d$sex, pop, d$region, d$block, den = d$x,
              per = 1000)
  expect_equal(c(q$est$est, q$est$se) / 1000,
               c(0.463718047446872, 0.484074873091324, 0.0403872889128131,
                 0.0319954947037821), tolerance = 1e-11)
  # the jackknife built from the design
  j <- svystd(d$v, d$w, d$age, d$sex, pop, d$region, d$block, type = "jkn")
  expect_equal(c(j$est$se, j$cmp$se),
               c(0.0525459587007966, 0.0465039205785948,
                 0.0698342298421188), tolerance = 1e-10)
  # the ratio's variance is that of the replicate ratios, near survey's
  # delta method on the replicate covariance (se 0.292794870679365)
  hj <- qt(0.975, 15) * 0.292794870679365 / j$cmp$ratio
  expect_equal(j$cmp$rhi, j$cmp$ratio * exp(hj), tolerance = 0.01)
  expect_identical(j$var, "jkn")
  # replicate weights given: the rate of one cell is svyrep()'s mean
  one <- svystd(d$v, d$w, rep("a", 180), rep = RW)
  expect_equal(c(one$est$est, one$est$se),
               unlist(svyrep(d$v, d$w, RW)$est[c("est", "se")],
                      use.names = FALSE), tolerance = 1e-13)
})

test_that("the estimates agree with survey::svystandardize", {
  skip_if_not_installed("survey")
  ds <- survey::svydesign(ids = ~block, strata = ~region, weights = ~w,
                          data = d)
  b <- survey::svyby(
    ~yb, ~region,
    survey::svystandardize(ds, by = ~age, over = ~region, population = pop),
    survey::svymean, covmat = TRUE
  )
  r <- svystd(d$yb, d$w, d$age, d$region, pop, d$region, d$block)
  expect_equal(r$est$est, unname(coef(b)), tolerance = 1e-10)
  expect_equal(r$est$se, unname(survey::SE(b)), tolerance = 1e-10)
  k <- survey::svycontrast(b, c(-1, 0, 1))
  expect_equal(c(r$cmp$diff[2], r$cmp$se[2]),
               as.numeric(c(coef(k), survey::SE(k))), tolerance = 1e-10)
})

test_that("the sample's own shares, empty cells and missing values", {
  r <- svystd(d$v, d$w, d$age, d$sex, strata = d$region, psu = d$block)
  expect_equal(unname(r$std),
               as.vector(tapply(d$w, d$age, sum)) / sum(d$w),
               tolerance = 1e-14)
  k <- !(d$sex == "m" & d$age == "a3")
  expect_error(
    svystd(d$v[k], d$w[k], d$age[k], d$sex[k], pop, d$region[k], d$block[k]),
    "svystd: group m has no respondents .* in `strat` a3"
  )
  e <- svystd(d$v[k], d$w[k], d$age[k], d$sex[k], pop, d$region[k],
              d$block[k], empty = "renorm")
  expect_identical(e$renorm, "m")
  expect_equal(e$cell$share[4:6], c(0.375, 0.625, 0), tolerance = 1e-15)
  expect_true(is.na(e$cell$rate[6]))
  m <- k & d$sex == "m"
  rt <- tapply((d$w * d$v)[m], d$age[m], sum) / tapply(d$w[m], d$age[m], sum)
  expect_equal(e$est$est[2], sum(c(0.375, 0.625) * rt), tolerance = 1e-14)
  # a share of 0 needs no respondents
  z <- svystd(d$v[k], d$w[k], d$age[k], d$sex[k], c(a1 = 1, a2 = 1, a3 = 0),
              d$region[k], d$block[k])
  expect_identical(z$renorm, character(0))
  # missing values: left out of the rates, kept in the design
  vn <- d$v
  vn[c(4, 90)] <- NA
  expect_error(svystd(vn, d$w, d$age, d$sex, pop), "`narm = TRUE`")
  n <- svystd(vn, d$w, d$age, d$sex, pop, d$region, d$block, narm = TRUE)
  w0 <- d$w
  w0[c(4, 90)] <- 0
  w <- svystd(d$v, w0, d$age, d$sex, pop, d$region, d$block)
  expect_identical(n$nna, 2L)
  expect_equal(c(n$est$est, n$est$se), c(w$est$est, w$est$se),
               tolerance = 1e-14)
  # row order, and a factor for the groups
  set.seed(3)
  i <- sample(180)
  a <- svystd(d$v, d$w, d$age, d$sex, pop, d$region, d$block)
  b <- svystd(d$v[i], d$w[i], factor(d$age[i]), factor(d$sex[i]), pop,
              d$region[i], d$block[i])
  expect_equal(a$est, b$est, tolerance = 1e-12)
  expect_equal(a$cmp, b$cmp, tolerance = 1e-12)
})

test_that("bad input is refused in words", {
  f <- function(...) svystd(d$v, d$w, d$age, d$sex, ...)
  expect_error(f(pop[1:2]), "do not match: a3")
  expect_error(f(c(pop, a4 = 1)), "do not match: a4")
  expect_error(f(unname(pop)), "`std` must be named")
  expect_error(f(-pop), "`std` must be at least 0")
  expect_error(f(0 * pop), "`std` must have a positive total")
  expect_error(svystd(d$v, d$w), "`strat`, the standardising variable")
  expect_error(svystd(d$v, d$w, d$age[-1]), "`strat` must be labels")
  expect_error(svystd(numeric(0), NULL, character(0)), "`y` must be")
  expect_error(f(pop, per = 0), "`per` must be positive")
  expect_error(f(pop, ref = "z"), "`ref` must be one group")
  expect_error(f(pop, d$region, d$region), "one first-stage unit")
  expect_error(f(pop, empty = "skip"), "`empty` must be one of")
  expect_error(f(pop, rep = RW[, 1, drop = FALSE]), "two replicates")
  expect_error(f(pop, level = 2), "`level`")
  expect_error(svystd(d$v, d$w, d$age, den = d$age), "`den` must be numeric")
})

test_that("strata of one unit and mean bootstrap weights", {
  st <- ifelse(d$block == 18, "lone", ifelse(d$block == 17, "lone2",
                                             d$region))
  f <- function(...) {
    svystd(d$v, d$w, d$age, d$sex, c(a1 = 3, a2 = 5, a3 = 2), st, d$block,
           ...)$est$se
  }
  expect_error(f(), "a stratum has one first-stage unit")
  # stored: survey 4.5, svystandardize() with survey.lonely.psu set
  expect_equal(f(lonely = "certainty"),
               c(0.0407258285503, 0.0367296911049), tolerance = 1e-10)
  expect_equal(f(lonely = "adjust"),
               c(0.0487093803459, 0.0422374583698), tolerance = 1e-10)
  expect_error(f(lonely = "adjust", rep = RW), "not used with replicates")
  a <- svystd(d$v, d$w, d$age, d$sex, pop, rep = RW)
  b <- svystd(d$v, d$w, d$age, d$sex, pop, rep = RW, mean = 12)
  expect_equal(c(b$est$se, b$cmp$se), sqrt(12) * c(a$est$se, a$cmp$se),
               tolerance = 1e-13)
  tab <- data.frame(RW[180:1, ], key = 180:1)
  k <- svystd(d$v, d$w, d$age, d$sex, pop, rep = tab, mean = 12, id = 1:180,
              key = "key")
  expect_identical(k$est, b$est)
})

test_that("the documented influence values and intervals, literally", {
  r <- svystd(d$v, d$w, d$age, d$sex, pop, d$region, d$block, d$N,
              ref = "f", per = 100)
  s <- pop / sum(pop)
  cellsum <- function(v, g) tapply(v[d$sex == g], d$age[d$sex == g], sum)
  z <- sapply(c("f", "m"), function(g) {
    den <- cellsum(d$w, g)
    rate <- cellsum(d$w * d$v, g) / den
    ifelse(d$sex == g,
           s[d$age] * d$w * (d$v - rate[d$age]) / den[d$age], 0)
  })
  R <- sapply(c("f", "m"), function(g) {
    sum(s * cellsum(d$w * d$v, g) / cellsum(d$w, g))
  })
  dv <- function(u) {
    v <- 0
    for (h in unique(d$region)) {
      i <- d$region == h
      U <- tapply(u[i], d$block[i], sum)
      nh <- length(U)
      v <- v + (1 - nh / d$N[i][1]) * nh / (nh - 1) * sum((U - mean(U))^2)
    }
    sqrt(v)
  }
  expect_equal(r$est$est, 100 * unname(R), tolerance = 1e-13)
  expect_equal(r$est$se, 100 * c(dv(z[, 1]), dv(z[, 2])), tolerance = 1e-12)
  expect_equal(r$cmp$se, 100 * dv(z[, 2] - z[, 1]), tolerance = 1e-12)
  rho <- R[[2]] / R[[1]]
  sr <- dv((z[, 2] - rho * z[, 1]) / R[[1]])
  h <- qt(0.975, 15) * sr / rho
  expect_equal(c(r$cmp$ratio, r$cmp$rlo, r$cmp$rhi),
               c(rho, rho * exp(-h), rho * exp(h)), tolerance = 1e-12)
  expect_equal(r$est$lo, r$est$est - qt(0.975, 15) * r$est$se,
               tolerance = 1e-13)
  expect_equal(r$est$cv, 100 * r$est$se / r$est$est, tolerance = 1e-13)
  # replicates: the rate recomputed with each column, shares unchanged
  b <- svystd(d$v, d$w, d$age, d$sex, pop, rep = RW, mean = 3)
  Rr <- apply(RW, 2, function(w) {
    sum(s * tapply((w * d$v)[d$sex == "m"], d$age[d$sex == "m"], sum) /
          tapply(w[d$sex == "m"], d$age[d$sex == "m"], sum))
  })
  expect_equal(b$est$se[2], sqrt(3 / 30 * sum((Rr - R[[2]])^2)),
               tolerance = 1e-13)
})
