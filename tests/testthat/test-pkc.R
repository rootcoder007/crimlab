# pkconc() and psydose() (R/pkc.R). Expected values are the one-compartment
# formulas written out here, and the published parameters as the help
# page quotes them.

bateman <- function(t, d, fb, v, ka, ke) {
  ifelse(t >= 0, fb * d * ka / (v * (ka - ke)) * (exp(-ke * t) - exp(-ka * t)),
         0)
}

test_that("pkconc() follows Bateman's function for one oral dose", {
  ka <- log(2) / 0.5
  ke <- log(2) / 3
  p <- pkconc(c(0, 0.5, 1, 2, 8), 50, weight = 70, f = 0.8, vd = 2,
              tabs = 0.5, thalf = 3, thr = 0.05)
  expect_named(p, c("conc", "tmax", "cmax", "auc", "tbelow", "par"))
  expect_equal(p$conc$conc, bateman(p$conc$t, 50, 0.8, 140, ka, ke),
               tolerance = 1e-12)
  tm <- log(ka / ke) / (ka - ke)
  expect_equal(p$tmax, tm, tolerance = 1e-10)
  expect_equal(p$cmax, bateman(tm, 50, 0.8, 140, ka, ke), tolerance = 1e-12)
  expect_equal(p$auc, 0.8 * 50 / (140 * ke), tolerance = 1e-12)
  expect_equal(p$auc, stats::integrate(bateman, 0, Inf, d = 50, fb = 0.8,
                                       v = 140, ka = ka, ke = ke)$value,
               tolerance = 1e-6)
  expect_equal(bateman(p$tbelow, 50, 0.8, 140, ka, ke), 0.05,
               tolerance = 1e-10)
  expect_gt(p$tbelow, tm)
  expect_identical(p$par$route, "oral")
  expect_true(is.na(p$par$sub))
  expect_equal(p$par$vol, 140, tolerance = 1e-12)
  # pounds
  expect_equal(pkconc(2, 50, weight = 70 / 0.45359237, f = 0.8, vd = 2,
                      tabs = 0.5, thalf = 3, unit = "lb")$conc$conc,
               p$conc$conc[[4L]], tolerance = 1e-12)
  # equal rates: F D ke t exp(-ke t) / V
  e <- pkconc(2, 50, weight = 70, f = 1, vd = 2, tabs = 3, thalf = 3)
  expect_equal(e$conc$conc, 50 / 140 * ke * 2 * exp(-ke * 2),
               tolerance = 1e-12)
  expect_equal(e$tmax, 1 / ke, tolerance = 1e-10)
  # nearly equal rates, d = ka - ke: (exp(-ke t) - exp(-ka t)) / d is
  # t exp(-ke t) (1 - d t / 2 + (d t)^2 / 6 - ...), and the peak
  # log(ka / ke) / d is (1 - r / 2 + r^2 / 3 - ...) / ke with r = d / ke;
  # the difference of the two exponentials lost 0.36 percent at 1e-14
  tt <- c(1, 2)
  for (rel in c(1e-14, 1e-6)) {
    ka <- log(2) / 2
    ke <- log(2) / (2 * (1 + rel))
    dk <- ka - ke
    n <- pkconc(tt, 10, weight = 70, f = 1, vd = 1, tabs = 2,
                thalf = 2 * (1 + rel))
    expect_equal(n$conc$conc, 10 / 70 * ka * tt * exp(-ke * tt) *
                   (1 - dk * tt / 2 + (dk * tt)^2 / 6), tolerance = 1e-14)
    r <- dk / ke
    expect_equal(n$tmax, (1 - r / 2 + r^2 / 3) / ke, tolerance = 1e-12)
  }
})

test_that("pkconc() adds doses and gives the intravenous bolus", {
  ka <- log(2) / 0.5
  ke <- log(2) / 6.9
  # MDMA: V/F 5.5 L/kg and a 6.9 h half-life (Kolbrich et al. 2008)
  t <- c(0.5, 1, 2, 3, 6, 24)
  p <- pkconc(t, c(70, 35), weight = 70, sub = "mdma", tabs = 0.5,
              tdose = c(2, 0))
  ref <- bateman(t, 35, 1, 385, ka, ke) + bateman(t - 2, 70, 1, 385, ka, ke)
  expect_equal(p$conc$conc, ref, tolerance = 1e-12)
  expect_equal(p$auc, 105 / (385 * ke), tolerance = 1e-12)
  g <- seq(0, 12, by = 1e-4)
  expect_equal(p$cmax, max(bateman(g, 35, 1, 385, ka, ke) +
                             bateman(g - 2, 70, 1, 385, ka, ke)),
               tolerance = 1e-8)
  expect_identical(p$par$sub, "mdma")
  i <- pkconc(c(0, 1, 4), 10, weight = 80, route = "iv", vd = 3, thalf = 3,
              thr = 0.01)
  ke <- log(2) / 3
  expect_equal(i$conc$conc, 10 / 240 * exp(-ke * c(0, 1, 4)),
               tolerance = 1e-12)
  expect_identical(c(i$tmax, i$cmax), c(0, 10 / 240))
  expect_equal(i$tbelow, log(10 / 240 / 0.01) / ke, tolerance = 1e-10)
  expect_true(is.na(i$par$tabs))
  # the bolus ignores f; below thr already at the peak time: NA
  expect_identical(pkconc(1, 10, weight = 80, route = "iv", vd = 3,
                          thalf = 3, f = 0.5)$auc, i$auc)
  expect_true(is.na(pkconc(1, 1, weight = 80, route = "iv", vd = 3,
                           thalf = 3, thr = 5)$tbelow))
})

test_that("pkconc() fills the published parameters", {
  # LSD: V/F 46 L, ka 1.4 per hour, half-life 2.6 h (Dolder et al. 2017)
  p <- pkconc(1, 100, sub = "lsd")
  expect_equal(p$conc$conc, bateman(1, 100, 1, 46, 1.4, log(2) / 2.6),
               tolerance = 1e-12)
  expect_equal(p$par$tabs, log(2) / 1.4, tolerance = 1e-12)
  expect_identical(p$par$vol, 46)
  # 100 micrograms: Dolder et al. report 1.3 ng/mL at 1.4 h and an AUC of
  # 8.1 ng h/mL (geometric means)
  expect_equal(p$auc, 8.1, tolerance = 0.02)
  expect_equal(pkconc(1, 100, sub = "lsd", thalf = 3)$par$thalf, 3,
               tolerance = 1e-12)
  # ketamine: F 0.17 by mouth, half-life 186 min (Clements et al. 1982)
  k <- pkconc(1, 100, weight = 70, sub = "ket", vd = 3, tabs = 0.5)
  expect_identical(k$par$f, 0.17)
  expect_equal(k$par$thalf, 3.1)
  expect_equal(pkconc(1, 25, weight = 70, sub = "psilocin", f = 1, vd = 1,
                      tabs = 0.5)$par$thalf, 1.8)
})

test_that("pkconc() refuses what it cannot model", {
  expect_error(pkconc(1, 25, sub = "psilocin"),
               "pkconc: `f` is not in the table for \"psilocin\": give it.",
               fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "psilocin", f = 1),
               "pkconc: `tabs` is not in the table for \"psilocin\": give it.",
               fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "psilocin", f = 1, tabs = 1),
               "pkconc: `vd` is not in the table for \"psilocin\": give it.",
               fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "mdma"),
               "pkconc: `tabs` is not in the table for \"mdma\": give it.",
               fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "mdma", tabs = 1),
               "pkconc: `weight` is needed with `vd`.", fixed = TRUE)
  expect_error(pkconc(1, 25), "pkconc: `f` is needed.", fixed = TRUE)
  expect_error(pkconc(1, 25, route = "iv", thalf = 2),
               "pkconc: `vd` is needed.", fixed = TRUE)
  expect_error(pkconc(1, 25, route = "iv", vd = 1, weight = 70),
               "pkconc: `thalf` is needed.", fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "lsd", f = 1.5),
               "pkconc: `f` must be between 0 and 1.", fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "lsd", thalf = 0),
               "pkconc: `thalf` must be positive.", fixed = TRUE)
  expect_error(pkconc(1, 25, sub = "cocaine"),
               "pkconc: `sub` must be one of", fixed = TRUE)
  expect_error(pkconc(-1, 25, sub = "lsd"), "pkconc: `t` must be at least 0.",
               fixed = TRUE)
  expect_error(pkconc(1, 0, sub = "lsd"), "pkconc: `dose` must be positive.",
               fixed = TRUE)
  expect_error(pkconc(1, c(1, 2), sub = "lsd", tdose = c(0, 1, 2)),
               paste("pkconc: `dose` must hold one value, or one per time of",
                     "`tdose`."), fixed = TRUE)
  expect_error(pkconc(1, 1, sub = "lsd", thr = -1),
               "pkconc: `thr` must be positive.", fixed = TRUE)
  expect_error(pkconc(1, 1, sub = "mdma", tabs = 1, weight = -70),
               "pkconc: `weight` must be positive.", fixed = TRUE)
  expect_error(pkconc(1, 1, sub = "lsd", route = "im"),
               "pkconc: `route` must be one of", fixed = TRUE)
})

test_that("psydose() gives the studies' doses and conversions", {
  d <- psydose()
  expect_named(d, c("tab", "conv", "mush"))
  expect_named(d$tab, c("sub", "dose", "unit", "basis", "source"))
  expect_identical(nrow(d$tab), 16L)
  expect_identical(d$tab$dose[d$tab$source == "Holze et al. 2021"],
                   c(25, 50, 100, 200))
  expect_null(d$conv)
  expect_null(d$mush)
  w <- psydose(weight = 85)$tab
  expect_equal(w$atwt[1:7], c(0.3 * 85, 0.45 * 85, 0.6 * 85, 25,
                              20 * 85 / 70, 30 * 85 / 70, 25),
               tolerance = 1e-12)
  expect_equal(w$perkg, w$atwt / 85, tolerance = 1e-12)
  expect_equal(psydose(weight = 85 / 0.45359237, unit = "lb")$tab$atwt,
               w$atwt, tolerance = 1e-12)
  expect_equal(psydose(weight = 60, dose = c(25, 30))$conv$perkg,
               c(25, 30) / 60, tolerance = 1e-12)
  # 0.1% to 2% of the dry weight (Beug and Bigwood 1982)
  m <- psydose(mush = c(1, 3.5))$mush
  expect_equal(m$lo, c(1, 3.5))
  expect_equal(m$hi, c(20, 70), tolerance = 1e-12)
})

test_that("psydose() refuses what it cannot convert", {
  expect_error(psydose(dose = 25),
               "psydose: `weight` is needed to convert `dose`.", fixed = TRUE)
  expect_error(psydose(weight = 0), "psydose: `weight` must be positive.",
               fixed = TRUE)
  expect_error(psydose(weight = 70, dose = -1),
               "psydose: `dose` must be positive.", fixed = TRUE)
  expect_error(psydose(mush = NA), "psydose: `mush` must be", fixed = TRUE)
  expect_error(psydose(unit = "st"), "psydose: `unit` must be one of",
               fixed = TRUE)
})
