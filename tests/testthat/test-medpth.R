# medpth(): the Berkeley admissions of Barocas, Hardt and Narayanan (2023,
# Table 5.1) against the mediation formula written out by hand and the
# map's values; delta-method variances in closed form; the regression
# forms against lm(); agreement of the two estimators on a saturated
# model; empty cells and refusals.

bk <- list(
  app = c(825, 520, 325, 417, 191, 373, 108, 25, 593, 375, 393, 341),
  rate = c(62, 60, 37, 33, 28, 6, 82, 68, 34, 35, 24, 7) / 100,
  sex = rep(c("men", "women"), each = 6),
  dep = rep(LETTERS[1:6], 2)
)

test_that("medpth: Berkeley 1973, natural effects by hand and the map", {
  r <- medpth(bk$app * bk$rate, bk$sex, bk$dep, n = bk$app, ref = "men")
  expect_s3_class(r, "medpth")
  am <- bk$app[1:6]
  aw <- bk$app[7:12]
  pm <- bk$rate[1:6]
  pw <- bk$rate[7:12]
  sm <- am / sum(am)
  sw <- aw / sum(aw)
  e <- setNames(r$eff$est[1:6], r$eff$effect[1:6])
  expect_equal(e[["te"]], sum(pw * sw) - sum(pm * sm), tolerance = 1e-13)
  expect_equal(e[["nde0"]], sum((pw - pm) * sm), tolerance = 1e-13)
  expect_equal(e[["nie1"]], sum(pw * (sw - sm)), tolerance = 1e-13)
  expect_equal(e[["nde1"]], sum((pw - pm) * sw), tolerance = 1e-13)
  expect_equal(e[["nie0"]], sum(pm * (sw - sm)), tolerance = 1e-13)
  expect_equal(e[["int"]], e[["nde1"]] - e[["nde0"]], tolerance = 1e-13)
  # the map's values (six significant digits)
  expect_equal(unname(e[1:5]), c(-0.133187, 0.0759261, -0.209113,
                                 0.000544959, -0.133732), tolerance = 1e-5)
  expect_equal(e[["nde0"]] + e[["nie1"]], e[["te"]], tolerance = 1e-14)
  expect_equal(e[["nde1"]] + e[["nie0"]], e[["te"]], tolerance = 1e-14)
  # cde(m) is the department's own difference
  cd <- r$eff[r$eff$effect == "cde", ]
  expect_identical(cd$mval, LETTERS[1:6])
  expect_equal(cd$est, pw - pm, tolerance = 1e-13)
  expect_equal(r$eff$pm[r$eff$effect == "nie1"], e[["nie1"]] / e[["te"]],
      tolerance = testthat_tolerance())
  expect_identical(r$ref, "men")
  expect_equal(r$n, sum(bk$app), tolerance = testthat_tolerance())
  expect_output(print(r), "medpth: plug, 4486 people, reference group men")
})

test_that("medpth: delta-method variances in closed form", {
  r <- medpth(bk$app * bk$rate, bk$sex, bk$dep, n = bk$app, ref = "men")
  am <- bk$app[1:6]
  aw <- bk$app[7:12]
  pm <- bk$rate[1:6]
  pw <- bk$rate[7:12]
  sm <- am / sum(am)
  Pm <- sum(pm * sm)
  Pw <- sum(pw * aw) / sum(aw)
  se <- setNames(r$eff$se, paste(r$eff$effect, r$eff$mval))
  expect_equal(se[["te NA"]], sqrt(Pw * (1 - Pw) / sum(aw) +
                                     Pm * (1 - Pm) / sum(am)),
               tolerance = 1e-12)
  dl <- pw - pm
  nde0 <- sum(dl * sm)
  v <- sum(sm^2 * pw * (1 - pw) / aw) +
    sum(sm * ((dl - nde0)^2 + pm * (1 - pm))) / sum(am)
  expect_equal(se[["nde0 NA"]], sqrt(v), tolerance = 1e-12)
  expect_equal(se[["cde A"]], sqrt(pw[1] * (1 - pw[1]) / aw[1] +
                                     pm[1] * (1 - pm[1]) / am[1]),
               tolerance = 1e-12)
  z <- qnorm(0.95)
  r9 <- medpth(bk$app * bk$rate, bk$sex, bk$dep, n = bk$app, ref = "men",
               level = 0.9)
  expect_equal(r9$eff$hi, r9$eff$est + z * r9$eff$se,
      tolerance = testthat_tolerance())
})

test_that("medpth: a covariate, the formula by hand", {
  set.seed(5)
  n <- 3000
  cc <- sample(c("p", "q"), n, TRUE, prob = c(0.4, 0.6))
  a <- rbinom(n, 1, ifelse(cc == "p", 0.3, 0.6))
  m <- rbinom(n, 1, plogis(-0.5 + a + (cc == "q"))) +
    rbinom(n, 1, 0.3)
  y <- rbinom(n, 1, plogis(-1 + 0.5 * a + 0.4 * m - 0.3 * (cc == "q")))
  r <- medpth(y, a, m, x = cc)
  mu <- tapply(y, list(a, m, cc), mean)
  pr <- prop.table(table(a, m, cc), c(1, 3))
  pc <- prop.table(table(cc))
  ps <- function(g, h) {
    sum(vapply(1:2, function(k) pc[k] * sum(mu[g, , k] * pr[h, , k]), 0))
  }
  expect_equal(r$eff$est[1:5],
               c(ps(2, 2) - ps(1, 1), ps(2, 1) - ps(1, 1),
                 ps(2, 2) - ps(2, 1), ps(2, 2) - ps(1, 2),
                 ps(1, 2) - ps(1, 1)), tolerance = 1e-12)
  expect_equal(r$eff$est[r$eff$effect == "cde"],
               vapply(1:3, function(j) sum(pc * (mu[2, j, ] - mu[1, j, ])),
                      0), tolerance = 1e-12)
  ro <- medpth(rev(y), rev(a), rev(m), x = rev(cc))
  expect_equal(ro$eff, r$eff, tolerance = 1e-12)
})

test_that("medpth: regression forms against lm()", {
  set.seed(8)
  n <- 500
  g <- sample(c("r", "s", "t"), n, TRUE)
  c1 <- rnorm(n)
  m <- 1 + 0.8 * (g == "s") - 0.5 * (g == "t") + 0.3 * c1 + rnorm(n)
  y <- 2 + 0.4 * (g == "s") + 0.6 * m + 0.2 * m * (g == "s") + c1 + rnorm(n)
  r <- medpth(y, g, m, x = c1, est = "reg", mval = c(0, 2))
  fo <- coef(lm(y ~ g * m + c1))
  fm <- coef(lm(m ~ g + c1))
  b <- fm[1] + fm["c1"] * mean(c1)
  s <- r$eff[r$eff$group == "s", ]
  expect_equal(s$est[s$effect == "nde0"], unname(fo["gs"] + fo["gs:m"] * b),
               tolerance = 1e-10)
  expect_equal(s$est[s$effect == "nie1"],
               unname(fm["gs"] * (fo["m"] + fo["gs:m"])), tolerance = 1e-10)
  expect_equal(s$est[s$effect == "nie0"], unname(fm["gs"] * fo["m"]),
               tolerance = 1e-10)
  expect_equal(s$est[s$effect == "cde"],
               unname(fo["gs"] + fo["gs:m"] * c(0, 2)), tolerance = 1e-10)
  tt <- r$eff[r$eff$group == "t", ]
  expect_equal(tt$est[tt$effect == "nde1"],
               unname(fo["gt"] + fo["gt:m"] * (b + fm["gt"])),
               tolerance = 1e-10)
  expect_equal(tt$est[tt$effect == "te"],
               tt$est[tt$effect == "nde0"] + tt$est[tt$effect == "nie1"],
                   tolerance = testthat_tolerance())
  # the controlled effect's se: HC0 of the outcome fit alone
  X <- model.matrix(~ g * m + c1)
  e <- resid(lm(y ~ g * m + c1))
  P <- (X * e) %*% solve(crossprod(X))
  gv <- numeric(ncol(X))
  gv[colnames(X) == "gs"] <- 1
  expect_equal(s$se[s$effect == "cde"][1], sqrt(sum((P %*% gv)^2)),
               tolerance = 1e-10)
  expect_named(r$coef, c("out", "med"))
})

test_that("medpth: plug and reg agree on a saturated binary model", {
  set.seed(3)
  n <- 400
  a <- rbinom(n, 1, 0.5)
  m <- rbinom(n, 1, 0.3 + 0.4 * a)
  y <- rnorm(n, 1 + a + m + a * m)
  rp <- medpth(y, a, m)
  rr <- medpth(y, a, m, est = "reg", mval = 0:1)
  expect_equal(rp$eff$est, rr$eff$est, tolerance = 1e-10)
})

test_that("medpth: empty cells, missing values, bootstrap, refusals", {
  y <- c(1, 0, 1, 1, 0, 1, 0, 1)
  a <- c(0, 0, 0, 0, 1, 1, 1, 1)
  m <- c("u", "u", "v", "v", "u", "u", "u", "u")
  expect_warning(r <- medpth(y, a, m), "a = 1, m = v")
  expect_true(is.na(r$eff$est[r$eff$effect == "nde0"]))
  expect_false(is.na(r$eff$est[r$eff$effect == "te"]))
  expect_error(medpth(c(y, NA), c(a, 1), c(m, "u")), "narm = TRUE")
  rn <- suppressWarnings(medpth(c(y, NA), c(a, 1), c(m, "u"), narm = TRUE))
  expect_identical(rn$ndrop, 1L)
  set.seed(1)
  adm <- round(bk$app * bk$rate)
  b1 <- medpth(adm, bk$sex, bk$dep, n = bk$app, nboot = 30, seed = 4)
  expect_identical(b1, medpth(adm, bk$sex, bk$dep, n = bk$app, nboot = 30,
                              seed = 4))
  expect_true(all(b1$eff$lo < b1$eff$hi))
  expect_error(medpth(bk$app * bk$rate, bk$sex, bk$dep, n = bk$app + 0.5,
                      nboot = 3), "whole weights")
  expect_error(medpth(y, rep(1, 8), m), "at least two groups")
  expect_error(medpth(y, a, m, n = rep(0, 8)), "counts from 0 to `n`")
  expect_error(medpth(y, a, m, est = "ipw"), "must be one of")
  expect_error(medpth(y, a, m, mval = "w"), "names no level")
  expect_error(medpth(y, a, m, est = "reg"), "numeric")
  expect_error(medpth(y, a, m, ref = 5), "names no group")
})
