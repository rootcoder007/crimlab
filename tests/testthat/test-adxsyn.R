# The addiction scorers on synthetic answers: every answer is generated
# here, and every expected score comes from a second scorer written from
# the published manuals below (lookup tables by answer label, not the
# package's arithmetic). No real respondent is in this file.
#
# Sources of the reference rules:
#   AUDIT: Babor, Higgins-Biddle, Saunders and Monteiro (2001), WHO
#     manual 2nd ed., Box 4 (item scoring, items 9-10 scored 0/2/4), the
#     skip rule (item 1 "never" -> 9 and 10; items 2 + 3 = 0 -> 9 and 10),
#     risk zones I-IV (0-7, 8-15, 16-19, 20-40).
#   AUDIT-C: Bush et al. (1998) men >= 4; Bradley et al. (2003) women >= 3.
#   DAST-10: Skinner (1982); item 3 reverse; 0, 1-2, 3-5, 6-8, 9-10.
#   CUDIT-R: Adamson et al. (2010); item 8 0/2/4; >= 8 hazardous, >= 12.
#   ASSIST v3.0 (WHO 2010, Humeniuk et al.), cannabis Q2-Q7 weights;
#     bands 0-3, 4-26, 27+.
#   heavy drinking (CPADS guide Table 3: >= 4 women / >= 5 men);
#   LRDG (> 2 women / > 3 men); BRFSS 2023 _RFDRHV8 (> 7 / > 14 a week).
#   Widmark examples: Gullberg, WSP Breath Test Program, "Widmark's
#     Equation" (2002), examples 1 and 2; Seidl, Jensen and Alt (2000).

set.seed(20261129)

# ---- AUDIT ------------------------------------------------------------
ref_audit <- function(a, sex) {
  tot <- apply(a, 1, function(v) if (anyNA(v)) NA_real_ else sum(v))
  c3 <- apply(a[, 1:3, drop = FALSE], 1, function(v) {
    if (anyNA(v)) NA_real_ else sum(v)
  })
  zone <- rep(NA_character_, nrow(a))
  for (i in seq_len(nrow(a))) {
    t <- tot[i]
    if (is.na(t)) {
      next
    }
    zone[i] <- if (t <= 7) {
      "low"
    } else if (t <= 15) {
      "hazardous"
    } else if (t <= 19) {
      "harmful"
    } else {
      "dependence"
    }
  }
  cut3 <- ifelse(sex == "male", 4, 3)
  data.frame(
    total = tot,
    auditc = c3,
    zone = zone,
    cpos = c3 >= cut3,
    stringsAsFactors = FALSE
  )
}
gen_audit <- function(n) {
  a <- matrix(0, n, 10)
  for (i in seq_len(n)) {
    q1 <- sample(0:4, 1)
    a[i, 1] <- q1
    if (q1 > 0) {
      a[i, 2:3] <- sample(0:4, 2, TRUE)
      if (sum(a[i, 2:3]) > 0) a[i, 4:8] <- sample(0:4, 5, TRUE)
    }
    a[i, 9:10] <- sample(c(0, 2, 4), 2, TRUE)
  }
  a
}
a <- rbind(
  gen_audit(3000),
  matrix(0, 1, 10),
  c(rep(4, 8), 4, 4), # 0 and 40
  # zone and AUDIT-C boundaries
  c(1, 1, 1, 0, 0, 0, 0, 0, 2, 2),
  c(1, 1, 1, 1, 0, 0, 0, 0, 2, 2),
  c(4, 4, 4, 3, 0, 0, 0, 0, 0, 0),
  c(4, 4, 4, 4, 0, 0, 0, 0, 0, 0),
  c(4, 4, 4, 4, 3, 0, 0, 0, 0, 0),
  c(4, 4, 4, 4, 4, 0, 0, 0, 0, 0),
  c(2, 1, 0, 0, 0, 0, 0, 0, 0, 0),
  c(3, 0, 0, 0, 0, 0, 0, 0, 0, 0)
)
sx_a <- sample(c("male", "female"), nrow(a), TRUE)

test_that("synthetic AUDIT and AUDIT-C agree with the WHO manual scorer", {
  got <- auditc(a, sex = sx_a)
  exp <- ref_audit(a, sx_a)
  expect_identical(got$total, exp$total)
  expect_identical(got$auditc, exp$auditc)
  expect_identical(got$zone, exp$zone)
  expect_identical(got$cpos, exp$cpos)
  g3 <- auditc(a[, 1:3], sex = sx_a)
  expect_identical(g3$auditc, exp$auditc)
  expect_true(all(is.na(g3$total)))
  expect_true(all(is.na(g3$zone)))
})

test_that("AUDIT items skipped by the questionnaire must be entered as 0", {
  s <- a[a[, 1] == 0, , drop = FALSE][1:5, ]
  s0 <- s
  s0[, 2:8] <- NA # skipped left missing
  expect_identical(auditc(s)$total, ref_audit(s, "male")$total)
  expect_true(all(is.na(auditc(s0)$total)))
})

test_that("AUDIT answers off the scoring are refused", {
  bad <- a[1:2, ]
  bad[1, 9] <- 1
  expect_error(auditc(bad))
  bad <- a[1:2, ]
  bad[2, 4] <- 5
  expect_error(auditc(bad))
  bad <- a[1:2, ]
  bad[2, 4] <- 1.5
  expect_error(auditc(bad))
})

# ---- DAST-10: all 1024 answer patterns ------------------------------
d <- as.matrix(expand.grid(rep(list(0:1), 10)))
dimnames(d) <- NULL
ref_dast <- function(d) {
  tot <- vapply(
    seq_len(nrow(d)),
    function(i) {
      yes <- d[i, ] == 1
      sum(yes[-3]) + (!yes[3]) # item 3: a "no" scores
    },
    0
  )
  lev <- as.character(cut(
    tot,
    c(-1, 0, 2, 5, 8, 10),
    labels = c("none", "low", "moderate", "substantial", "severe")
  ))
  data.frame(total = as.numeric(tot), level = lev, stringsAsFactors = FALSE)
}

test_that("all 1024 DAST-10 patterns agree with Skinner's scoring", {
  got <- dast10(d)
  exp <- ref_dast(d)
  expect_identical(got$total, exp$total)
  expect_identical(got$level, exp$level)
  dm <- d[1:3, ]
  dm[2, 5] <- NA
  expect_true(is.na(dast10(dm)$total[2]))
  dm[1, 1] <- 2
  expect_error(dast10(dm))
})

# ---- CUDIT-R --------------------------------------------------------
cu <- cbind(
  matrix(sample(0:4, 7 * 3000, TRUE), 3000),
  sample(c(0, 2, 4), 3000, TRUE)
)
cu <- rbind(
  cu,
  rep(0, 8),
  c(rep(4, 7), 4),
  c(1, 1, 1, 1, 1, 1, 1, 0),
  c(1, 1, 1, 1, 1, 1, 0, 2), # 7, 8
  c(2, 2, 2, 2, 1, 1, 1, 0),
  c(2, 2, 2, 2, 2, 2, 0, 0)
) # 11, 12
ref_cudit <- function(m) {
  tot <- rowSums(m)
  lo <- ifelse(tot >= 8, "hazardous", "low")
  lev <- ifelse(tot >= 12, "disorder", lo)
  data.frame(total = as.numeric(tot), level = lev, stringsAsFactors = FALSE)
}

test_that("synthetic CUDIT-R agrees with Adamson et al.", {
  got <- cudit(cu)
  exp <- ref_cudit(cu)
  expect_identical(got$total, exp$total)
  expect_identical(got$level, exp$level)
  bad <- cu[1:2, ]
  bad[1, 8] <- 3
  expect_error(cudit(bad))
})

# ---- ASSIST cannabis: all 5^4 * 3^2 = 5625 patterns -----------------
freq <- c(
  "Never",
  "Once or twice",
  "Monthly",
  "Weekly",
  "Daily or almost daily"
)
ever <- c(
  "No, never",
  "Yes, but not in the past 3 months",
  "Yes, in the past 3 months"
)
card <- list(
  # WHO ASSIST v3.0 response card weights, by label
  q2 = c(
    "Never" = 0,
    "Once or twice" = 2,
    "Monthly" = 3,
    "Weekly" = 4,
    "Daily or almost daily" = 6
  ),
  q3 = c(
    "Never" = 0,
    "Once or twice" = 3,
    "Monthly" = 4,
    "Weekly" = 5,
    "Daily or almost daily" = 6
  ),
  q4 = c(
    "Never" = 0,
    "Once or twice" = 4,
    "Monthly" = 5,
    "Weekly" = 6,
    "Daily or almost daily" = 7
  ),
  q5 = c(
    "Never" = 0,
    "Once or twice" = 5,
    "Monthly" = 6,
    "Weekly" = 7,
    "Daily or almost daily" = 8
  ),
  q6 = c(
    "No, never" = 0,
    "Yes, in the past 3 months" = 6,
    "Yes, but not in the past 3 months" = 3
  ),
  q7 = c(
    "No, never" = 0,
    "Yes, in the past 3 months" = 6,
    "Yes, but not in the past 3 months" = 3
  )
)
lab <- expand.grid(
  q2 = freq,
  q3 = freq,
  q4 = freq,
  q5 = freq,
  q6 = ever,
  q7 = ever,
  stringsAsFactors = FALSE
)
ref_assist <- function(lab) {
  tot <- rowSums(vapply(names(card), function(q) card[[q]][lab[[q]]],
      FUN.VALUE = numeric(length(lab[[1]]))))
  lo <- ifelse(tot >= 4, "moderate", "low")
  lev <- ifelse(tot >= 27, "high", lo)
  data.frame(total = unname(tot), level = unname(lev), stringsAsFactors = FALSE)
}
# crimlab codes: frequency items 0-4 in the order above; the last two
# 0 never, 1 yes not in the past 3 months, 2 yes in the past 3 months
codes <- cbind(
  vapply(lab[1:4], match, table = freq, FUN.VALUE = integer(length(lab[[1]]))),
  vapply(lab[5:6], match, table = ever, FUN.VALUE = integer(length(lab[[1]])))
) -
  1

test_that("all 5625 ASSIST cannabis patterns agree with the WHO card", {
  got <- canast(codes)
  exp <- ref_assist(lab)
  expect_identical(got$total, exp$total)
  expect_identical(got$level, exp$level)
  expect_identical(range(got$total), c(0, 39))
  cm <- codes[1:2, ]
  cm[1, 3] <- NA
  expect_true(is.na(canast(cm)$total[1]))
  cm[2, 5] <- 3
  expect_error(canast(cm))
})

# ---- heavy drinking and LRDG ------------------------------------------
dk <- c(0:20, 2.5, 3.5, 4.5, 7, 7.0001, 14, 14.0001, NA)
g <- expand.grid(d = dk, s = c("male", "female"), stringsAsFactors = FALSE)
ref_flag <- function(d, s, f, m, strict) {
  out <- logical(length(d))
  for (i in seq_along(d)) {
    lim <- if (s[i] == "male") m else f
    out[i] <- if (is.na(d[i])) {
      NA
    } else if (strict) {
      d[i] > lim
    } else {
      d[i] >= lim
    }
  }
  out
}

test_that("hvydrk and lrdg agree with the survey definitions", {
  expect_identical(hvydrk(g$d, g$s), ref_flag(g$d, g$s, 4, 5, FALSE))
  expect_identical(lrdg(g$d, g$s), ref_flag(g$d, g$s, 2, 3, TRUE))
  # BRFSS 2023 _RFDRHV8: more than 7 (women) / 14 (men) drinks a week
  expect_identical(
    lrdg(g$d, g$s, f = 7, m = 14),
    ref_flag(g$d, g$s, 7, 14, TRUE)
  )
})

# ---- eBAC: printed worked examples and Seidl r --------------------------
oz <- 28.349523125 # grams in an ounce (mass), as the example's 16 oz/lb

test_that("ebac reproduces the WSP Widmark examples", {
  # example 2: female 125 lb, r 0.55, beta 0.017, 4 h, 7 x 1 fl oz of 40%
  # (0.4 fl oz x 0.8 oz/fl oz of ethanol a drink): printed 0.136 g/100 mL
  e2 <- ebac(
    7,
    125,
    4,
    r = 0.55,
    beta = 0.017,
    grams = 0.32 * oz,
    unit = "lb"
  )
  expect_equal(round(e2, 3), 0.136)
  # example 1 forward: 180 lb (the arithmetic uses 180, the text says 185),
  # r 0.68, beta 0.015, 5 h, 12 fl oz beers at 4% (0.384 oz a drink):
  # printed N = 11.5 drinks for 0.15 g/100 mL; N unrounded = 11.475
  e1 <- ebac(
    1958.4 * 0.00225 / 0.384,
    180,
    5,
    r = 0.68,
    beta = 0.015,
    grams = 0.384 * oz,
    unit = "lb"
  )
  expect_equal(e1, 0.15, tolerance = 1e-12)
})

test_that("ebac with height uses each person's Seidl factor", {
  w <- c(60, 100, 75)
  h <- c(170, 170, 182)
  rm <- 0.31608 - 0.004821 * w + 0.004632 * h
  rf <- 0.31223 - 0.006446 * w + 0.004466 * h
  hand <- function(r) pmax(0, 14 * 4 / (10 * r * w) - 0.015 * 1)
  expect_equal(
    ebac(4, w, 1, sex = rep("male", 3), height = h),
    hand(rm)
  , tolerance = testthat_tolerance())
  expect_equal(
    ebac(4, w, 1, sex = rep("female", 3), height = h),
    hand(rf)
  , tolerance = testthat_tolerance())
  # one sex for all rows must give the same (fails on cl010 e7715bfc:
  # R/adx.R .adxr() ifelse() takes the length of `sex`)
  expect_equal(ebac(4, w, 1, sex = "male", height = h), hand(rm),
      tolerance = testthat_tolerance())
  expect_equal(ebac(4, w, 1, sex = "female", height = h), hand(rf),
      tolerance = testthat_tolerance())
})

test_that("ebac reproduces the CPADS ebac_tot construction", {
  # printed: [13.6 d / (r W) - 0.017 t] / 10 with Seidl r
  r <- 0.31223 - 0.006446 * 62 + 0.004466 * 164
  cp <- (13.6 * 5 / (r * 62) - 0.017 * 3) / 10
  expect_equal(
    ebac(
      5,
      62,
      3,
      sex = "female",
      height = 164,
      beta = 0.0017,
      grams = 13.6
    ),
    cp
  , tolerance = testthat_tolerance())
})

# ---- standard drinks ------------------------------------------------------
test_that("stddrk agrees with the national definitions", {
  expect_equal(stddrk(17.05, 100), 17.05 * 0.789 / 13.45,
      tolerance = testthat_tolerance()) # Canada: 17.05 mL
  expect_equal(stddrk(341, 5), 1, tolerance = 2e-4) # 341 mL beer at 5%
  expect_equal(stddrk(10, 100, std = "uk"), 10 * 0.789 / 8,
      tolerance = testthat_tolerance()) # UK unit 8 g
  expect_equal(
    stddrk(0.6 * 29.5735, 100, std = "us"),
    0.6 * 29.5735 * 0.789 / 14
  , tolerance = testthat_tolerance())
})
