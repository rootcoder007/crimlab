kn2 <- function() {
  # ten cases; the judge releases 1-7 with failures on 1 and 6 (0.20 per
  # case heard); the rule releases the seven lowest risks: 1-5 (one
  # failure) and the detained 8 and 9, imputed 0.3 and 0.5
  list(
    y = c(1, 0, 0, 0, 0, 1, 0, NA, NA, NA),
    rel = c(rep(TRUE, 7), FALSE, FALSE, FALSE),
    risk = c(0.1, 0.11, 0.12, 0.13, 0.14, 0.8, 0.9, 0.3, 0.5, 0.95)
  )
}

test_that("rernkr reproduces the hand example", {
  k <- kn2()
  r <- rernkr(k$y, k$rel, k$risk, alpha = c(1, 2, Inf))$tab
  expect_equal(r$rj, rep(0.7, 3), tolerance = 1e-15)
  expect_equal(r$cj, rep(0.2, 3), tolerance = 1e-15)
  expect_equal(r$crel, c(0.18, 0.26, 0.30), tolerance = 1e-14)
  expect_equal(r$unobs, rep(0.2, 3), tolerance = 1e-15)
  # at alpha = 1 the outcome rate passes 0.2 between 0.7 (0.18) and 0.8
  # (0.28, case 6 fails): 0.7 + 0.1 * 0.02 / 0.1
  expect_equal(r$rcrime[1], 0.72, tolerance = 1e-14)
})

test_that("rernkr agrees with sellab per case heard", {
  k <- kn2()
  m <- k$risk < 0.6
  s <- sellab(ifelse(is.na(k$y), 0, k$y), k$rel, m)
  r <- rernkr(k$y, k$rel, k$risk, rule = m, alpha = Inf)$tab
  expect_equal(c(s[["lower"]], s[["upper"]]), c(1, 3) / 7, tolerance = 1e-15)
  expect_equal(r$crule, s[["upper"]] * r$rrule, tolerance = 1e-15)
  expect_equal(r$rrule, 0.7)
  set.seed(8)
  n <- 300
  risk <- runif(n)
  rel <- runif(n) < 0.8 - 0.5 * risk
  y <- rbinom(n, 1, risk)
  w <- sample(1:4, n, TRUE)
  m <- risk < 0.55
  s <- sellab(y, rel, m, w = w)
  r <- rernkr(ifelse(rel, y, NA), rel, risk, rule = m, alpha = Inf,
              w = w)$tab
  expect_equal(r$crule, s[["upper"]] * r$rrule, tolerance = 1e-14)
  expect_equal(r$unobs, s[["unobs"]] * r$rrule, tolerance = 1e-14)
})

test_that("rernkr: the lenient budget by bin, literally", {
  # two bins of imputed risk (5 cases each); the reference group releases
  # all of bin 1 and 4 of 5 in bin 2
  y <- c(0, 1, NA, NA, NA, 0, NA, NA, NA, NA)
  rel <- c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
  imp <- c(0.1, 0.1, 0.2, 0.3, 0.4, 0.6, 0.6, 0.7, 0.8, 0.9)
  risk <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10) / 10
  # rule: release the lowest risk up to 0.3 (judges' rate): cases 1-3
  r <- rernkr(y, rel, risk, imp = imp, alpha = c(1, 3), bins = 2,
              rmax = c(1, 0.8))$tab
  # bin 1: budget 5 - 2 = 3, case 3 imputed 0.2 at both alphas
  expect_equal(r$crel, c(1 + 0.2, 1 + 0.2) / 10, tolerance = 1e-15)
  m <- c(rep(TRUE, 7), FALSE, FALSE, FALSE)
  r <- rernkr(y, rel, risk, imp = imp, rule = m, alpha = c(1, 3), bins = 2,
              rmax = c(1, 0.8))$tab
  # bin 2: budget 4 - 1 = 3; case 7 within it. Bin 1: cases 3, 4, 5
  # within its budget of 3
  lit <- (1 + 0.2 + 0.3 + 0.4 + 0.6) / 10
  expect_equal(r$crule, c(lit, lit), tolerance = 1e-15)
  # a budget of 1 in bin 1: case 3 imputed, cases 4 and 5 at min(1, 3v)
  r <- rernkr(y, rel, risk, imp = imp, rule = m, alpha = 3, bins = 2,
              rmax = c(0.6, 0.2))$tab
  expect_equal(r$crule, (1 + 0.2 + 0.9 + 1 + 1) / 10, tolerance = 1e-15)
  # the reference group's rate per bin gives rmax
  len <- c("a", "a", "b", "b", "b", "a", "b", "a", "b", "b")
  r2 <- rernkr(y, rel, risk, imp = imp, rule = m, alpha = 3, bins = 2,
               len = len)$tab
  # a releases 2 of 2 in bin 1 and 1 of 2 in bin 2: budgets 3 and 1.5
  lit <- (1 + 0.2 + 0.3 + 0.4 + 0.6) / 10
  expect_equal(r2$crule, lit, tolerance = 1e-15)
})

test_that("rernkr: several outcomes, by, ties, order, weights", {
  set.seed(4)
  n <- 240
  risk <- round(runif(n), 2)
  rel <- runif(n) < 0.85 - 0.6 * risk
  y1 <- rbinom(n, 1, risk)
  y2 <- rbinom(n, 1, risk / 3)
  ym <- cbind(fta = ifelse(rel, y1, NA), arr = ifelse(rel, y2, NA))
  im <- cbind(risk, risk / 3)
  r <- rernkr(ym, rel, risk, imp = im, alpha = c(1, 2))$tab
  expect_equal(r$y, rep(c("fta", "arr"), each = 2),
      tolerance = testthat_tolerance())
  expect_equal(r[r$y == "arr", -1],
               rernkr(ym[, 2], rel, risk, imp = risk / 3,
                      alpha = c(1, 2))$tab[, -1], ignore_attr = TRUE)
  o <- sample(n)
  expect_equal(rernkr(ym[o, ], rel[o], risk[o], imp = im[o, ],
                      alpha = c(1, 2))$tab, r, tolerance = testthat_tolerance())
  by <- sample(c("j1", "j2"), n, TRUE)
  b <- rernkr(ym[, 1], rel, risk, alpha = 2, by = by)$tab
  expect_identical(b$by, c("j1", "j2"))
  i <- by == "j2"
  expect_equal(b[2, -1], rernkr(ym[i, 1], rel[i], risk[i], alpha = 2)$tab,
               ignore_attr = TRUE)
  # the rule at the judges' rate releases a share 0.7 of a tie block in
  # part: the result is linear between the block ends
  k <- kn2()
  rk <- k$risk
  rk[c(8, 9)] <- 0.3
  t <- rernkr(k$y, k$rel, rk, imp = c(rep(0, 7), 0.3, 0.5, 0.9), alpha = 1)
  expect_output(print(t))
  expect_equal(t$tab$crel, 0.18, tolerance = 1e-15)
  w <- sample(1:3, n, TRUE)
  ii <- rep(seq_len(n), w)
  expect_equal(rernkr(ym[, 1], rel, risk, alpha = c(1, 3), w = w,
                      bins = 1)$tab,
               rernkr(ym[ii, 1], rel[ii], risk[ii], alpha = c(1, 3),
                      bins = 1)$tab, tolerance = 1e-12)
})

test_that("rernkr: intervals and refusals", {
  set.seed(6)
  n <- 400
  dm <- sample(paste0("d", 1:8), n, TRUE)
  risk <- runif(n)
  rel <- runif(n) < 0.8 - 0.4 * risk
  y <- ifelse(rel, rbinom(n, 1, risk), NA)
  r <- rernkr(y, rel, risk, alpha = c(1, Inf), dm = dm, nboot = 25,
              seed = 2)$tab
  expect_true(all(r$lo <= r$crel & r$crel <= r$hi))
  expect_true(all(c("rlo", "rhi") %in% names(r)))
  k <- kn2()
  expect_error(rernkr(k$y, k$rel, k$risk, alpha = 0.5),
               "rernkr: `alpha` must be numbers from 1")
  expect_error(rernkr(k$y, k$rel, k$risk, imp = k$risk * 2),
               "rernkr: `imp` must be numbers from 0 to 1")
  expect_error(rernkr(k$y, k$rel, k$risk, rmax = 0.5),
               "rernkr: `rmax` must give one rate per bin")
  expect_error(rernkr(k$y, k$rel, k$risk, nboot = 3),
               "rernkr: `dm` must be given for intervals")
  expect_error(rernkr(k$y, k$rel, k$risk, imp = cbind(k$risk, k$risk)),
               "rernkr: `imp` must have one column per outcome")
  yb <- k$y
  yb[2] <- NA
  expect_error(rernkr(yb, k$rel, k$risk), "rernkr: `y` has missing values")
  expect_equal(rernkr(yb, k$rel, k$risk, narm = TRUE)$ndrop, 1L,
      tolerance = testthat_tolerance())
  expect_output(print(rernkr(k$y, k$rel, k$risk, alpha = 1)),
                "rernkr: 10 cases")
})
