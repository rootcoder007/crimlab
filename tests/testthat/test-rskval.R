# Tests of R/rskval.R (moved here from test-evt.R).

rvs <- c(0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9)

rvy <- c(0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1)

rv2 <- c(0.3, 0.1, 0.2, 0.6, 0.2, 0.5, 0.4, 0.4, 0.9, 0.3, 0.6, 0.7)

test_that("rskval: area, DeLong's variance, Brier, calibration", {
  r <- rskval(rvs, rvy, bins = 3)
  expect_s3_class(r, "rskval")
  a <- r$auc
  expect_identical(a$grp, "all")
  expect_equal(c(a$n, a$n1, a$n0), c(12, 6, 6),
      tolerance = testthat_tolerance())
  # 28 of the 36 pairs are in order
  expect_equal(a$auc, 28 / 36, tolerance = 1e-14)
  expect_equal(a$se, 0.144871164560059, tolerance = 1e-12)
  # V10 and V01 by hand
  v10 <- c(2, 4, 5, 5, 6, 6) / 6
  v01 <- c(6, 6, 5, 5, 4, 2) / 6
  expect_equal(a$se^2, var(v10) / 6 + var(v01) / 6, tolerance = 1e-13)
  h <- qnorm(0.975) * a$se / (a$auc * (1 - a$auc))
  expect_equal(c(a$lo, a$hi), plogis(qlogis(a$auc) + c(-h, h)),
      tolerance = testthat_tolerance())
  b <- r$brier
  expect_equal(b$brier, mean((rvs - rvy)^2), tolerance = 1e-14)
  expect_equal(b$brier, 0.194791666666667, tolerance = 1e-12)
  expect_equal(c(b$rel, b$res, b$unc),
               c(0.00130208333333333, 0.0416666666666667, 0.25),
               tolerance = 1e-12)
  expect_equal(b$scaled, 1 - b$brier / 0.25, tolerance = testthat_tolerance())
  k <- r$cal
  # stats::glm(y ~ qlogis(p), binomial) and with offset(qlogis(p))
  expect_equal(c(k$int, k$slope, k$citl),
               c(0.161023132465218, 1.05416473733621, 0.15082042659128),
               tolerance = 1e-8)
  expect_equal(c(k$intlo, k$inthi, k$slopelo, k$slopehi),
               c(-1.16366988430064, 1.48571614923108, -0.328086585971324,
                 2.43641606064374), tolerance = 1e-7)
  expect_equal(k$oe, sum(rvy) / sum(rvs), tolerance = testthat_tolerance())
  # tertiles: O = 1, 2, 3 and E = 0.85, 1.8, 3
  expect_equal(r$tab$events, c(1, 2, 3), tolerance = testthat_tolerance())
  expect_equal(r$tab$n * r$tab$pred, c(0.85, 1.8, 3))
  expect_equal(k$hl, 0.0740174857821917, tolerance = 1e-12)
  expect_equal(k$hl, sum((c(1, 2, 3) - c(0.85, 1.8, 3))^2 /
                           (c(0.85, 1.8, 3) * (1 - c(0.85, 1.8, 3) / 4))),
                               tolerance = testthat_tolerance())
  expect_equal(k$hldf, 1, tolerance = testthat_tolerance())
  expect_equal(k$hlp, 0.785574695129866, tolerance = 1e-10)
  expect_equal(k$ece, mean(abs(c(0.25, 0.5, 0.75) - c(0.2125, 0.45, 0.75))),
      tolerance = testthat_tolerance())
  expect_equal(k$mce, 0.05)
  # exact intervals of the rates
  bt <- stats::binom.test(1, 4)$conf.int
  expect_equal(c(r$tab$lo[1L], r$tab$hi[1L]), as.numeric(bt),
      tolerance = testthat_tolerance())
  expect_output(print(r), "rskval: 12 cases")
})

test_that("rskval: the paired test and the groups", {
  r <- rskval(rvs, rvy, score2 = rv2)
  # the paired DeLong test of roc.test() in pROC
  expect_equal(r$pair$z, -0.10358384880813, tolerance = 1e-10)
  expect_equal(r$pair$p, 0.917499605490513, tolerance = 1e-10)
  expect_equal(c(r$pair$auc1, r$pair$auc2),
               c(0.777777777777778, 0.791666666666667), tolerance = 1e-12)
  # a score against itself: no difference, no variance
  s <- rskval(rvs, rvy, score2 = rvs)$pair
  expect_identical(c(s$dif, s$se), c(0, 0))
  g <- rep(c("a", "b"), 6)
  q <- rskval(rvs, rvy, grp = g)
  expect_identical(q$auc$grp, c("all", "a", "b"))
  a <- rskval(rvs[g == "a"], rvy[g == "a"])
  expect_equal(q$auc[2L, -1L], a$auc[1L, -1L], ignore_attr = TRUE)
  expect_equal(q$brier[2L, -1L], a$brier[1L, -1L], ignore_attr = TRUE)
  expect_equal(q$dif$dif, q$auc$auc[2L] - q$auc$auc[3L],
      tolerance = testthat_tolerance())
  expect_equal(q$dif$se, sqrt(q$auc$se[2L]^2 + q$auc$se[3L]^2),
      tolerance = testthat_tolerance())
  expect_equal(q$dif$p, 2 * pnorm(-abs(q$dif$dif / q$dif$se)),
      tolerance = testthat_tolerance())
  expect_identical(c(q$dif$g1, q$dif$g2), c("a", "b"))
  # three groups: three pairs; factor labels as text
  q3 <- rskval(rvs, rvy, grp = factor(rep(c("u", "v", "w"), 4)))
  expect_identical(paste(q3$dif$g1, q3$dif$g2), c("u v", "u w", "v w"))
  # the order of the rows does not matter
  o <- c(7, 3, 12, 1, 9, 5, 2, 11, 4, 8, 6, 10)
  p <- rskval(rvs[o], rvy[o], grp = g[o], score2 = rv2[o])
  f <- rskval(rvs, rvy, grp = g, score2 = rv2)
  for (k in c("auc", "dif", "pair", "brier", "cal", "tab")) {
    expect_equal(p[[k]], f[[k]], tolerance = 1e-10)
  }
  # reversing the score reverses the area
  expect_equal(rskval(-rvs, rvy)$auc$auc, 1 - 28 / 36,
      tolerance = testthat_tolerance())
})

test_that("rskval: counts, levels, ties and degenerate groups", {
  set.seed(4)
  n <- 400
  lp <- rnorm(n)
  y <- rbinom(n, 1, plogis(lp - 0.3))
  p <- pmin(pmax(round(plogis(1.3 * lp + rnorm(n, 0, 0.5)), 2), 0.01),
            0.99)
  g <- c("a", "b")[1 + seq_len(n) %% 2]
  r <- rskval(p, y, g)
  tb <- aggregate(cnt ~ p + y + g, data.frame(p, y, g, cnt = 1), sum)
  w <- rskval(tb$p, tb$y, tb$g, w = tb$cnt)
  for (k in c("auc", "dif", "brier", "cal", "tab")) {
    expect_equal(w[[k]], r[[k]], tolerance = 1e-9)
  }
  expect_equal(w$n, n, tolerance = testthat_tolerance())
  # the bins hold equal scores together and about n / bins cases
  expect_identical(nrow(r$tab), 30L)
  expect_true(all(abs(r$tab$n[r$tab$grp == "all"] - 40) <= 12))
  expect_equal(sum(r$tab$n[r$tab$grp == "all"]), n,
      tolerance = testthat_tolerance())
  expect_equal(r$cal$ece[1L], with(r$tab[1:10, ],
                                   sum(n * abs(obs - pred)) / 400),
                                       tolerance = testthat_tolerance())
  # at most `bins` distinct scores: Murphy's identity is exact
  q <- c(0.1, 0.3, 0.5, 0.8)[1 + seq_len(n) %% 4]
  b <- rskval(q, y)$brier
  expect_equal(b$brier, b$rel - b$res + b$unc, tolerance = 1e-13)
  # levels of a tool: no Brier score, rates by level
  lv <- rskval(1 + seq_len(n) %% 4, y)
  expect_false(lv$prob)
  expect_null(lv$brier)
  expect_null(lv$cal)
  expect_equal(lv$tab$pred, c(1, 2, 3, 4), tolerance = testthat_tolerance())
  expect_equal(lv$tab$obs,
               as.numeric(tapply(y, 1 + seq_len(n) %% 4, mean)),
                   tolerance = testthat_tolerance())
  expect_error(rskval(1 + seq_len(n) %% 4, y, prob = TRUE),
               "`score` must lie in 0 to 1")
  expect_null(rskval(q, y, prob = FALSE)$brier)
  # every score the same: area one half
  expect_equal(rskval(rep(0.4, 6), c(0, 1, 0, 1, 1, 0))$auc$auc, 0.5)
  # perfect separation: area 1, no interval, no finite calibration slope
  s <- rskval(c(0.1, 0.2, 0.8, 0.9), c(0, 0, 1, 1))
  expect_equal(s$auc$auc, 1, tolerance = testthat_tolerance())
  expect_equal(s$auc$se, 0, tolerance = testthat_tolerance())
  expect_true(is.na(s$auc$lo))
  expect_true(is.na(s$cal$slope))
  # a group with one outcome only: NA, not an error
  o <- rskval(c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7), c(0, 1, 0, 1, 1, 1),
              grp = c("a", "a", "a", "a", "b", "b"))
  expect_true(is.na(o$auc$auc[3L]))
  expect_true(all(is.na(o$dif[c("dif", "se", "z", "p")])))
  # scores of exactly 0 or 1: no logit, the rest stays
  z <- rskval(c(0, 0.5, 1, 0.5), c(0, 1, 1, 0))
  expect_true(is.na(z$cal$int))
  expect_equal(z$brier$brier, 0.125)
  expect_equal(z$cal$hl, 0, tolerance = testthat_tolerance())
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_named(plot(r), names(r$tab))
  expect_identical(nrow(plot(lv)), 4L)
})

test_that("rskval: agrees with pROC and glm on synthetic data", {
  set.seed(5)
  n <- 500
  lp <- rnorm(n)
  y <- rbinom(n, 1, plogis(lp - 0.3))
  p <- round(plogis(1.3 * lp + rnorm(n, 0, 0.5)), 2) * 0.98 + 0.01
  p2 <- plogis(lp + rnorm(n))
  g <- c("a", "b", "c")[1 + seq_len(n) %% 3]
  r <- rskval(p, y, g, score2 = p2)
  # pROC's auc(), var(method = "delong") and roc.test() (paired, and
  # groups a and b unpaired), stored in ref/evt.txt by dev/ref/evt.R
  ro <- refget("evt")$rk
  expect_equal(c(sum(y), sum(p), sum(p2)), ro$inp, tolerance = 1e-12,
               info = "inputs changed")
  expect_equal(r$auc$auc[1L], ro$auc, tolerance = 1e-12)
  expect_equal(r$auc$se[1L]^2, ro$var, tolerance = 1e-10)
  expect_equal(r$pair$z[1L], ro$pair[1], tolerance = 1e-9)
  expect_equal(r$pair$p[1L], ro$pair[2], tolerance = 1e-9)
  expect_equal(r$dif$z[1L], ro$dif, tolerance = 1e-9)
  m <- stats::glm(y ~ qlogis(p), stats::binomial())
  expect_equal(c(r$cal$int[1L], r$cal$slope[1L]), unname(coef(m)),
               tolerance = 1e-6)
  se <- sqrt(diag(vcov(m)))
  expect_equal(r$cal$slopehi[1L], unname(coef(m)[2L] + qnorm(0.975) *
                                           se[2L]), tolerance = 1e-5)
  m0 <- stats::glm(y ~ offset(qlogis(p)), stats::binomial())
  expect_equal(r$cal$citl[1L], unname(coef(m0)), tolerance = 1e-6)
})

test_that("rskval: a table of counts gives what its cases give", {
  # risk level by reconvicted, as a report prints it
  tb <- data.frame(
    level = rep(1:5, 2), recon = rep(0:1, each = 5),
    n = c(4210, 3105, 1840, 905, 310, 390, 720, 980, 890, 520),
    sex = "all"
  )
  a <- rskval(tb$level, tb$recon, w = tb$n, cut = c(2, 3), cost = 4)
  i <- rep(seq_len(nrow(tb)), tb$n)
  b <- rskval(tb$level[i], tb$recon[i], cut = c(2, 3), cost = 4)
  for (k in c("auc", "tab", "thr")) {
    expect_equal(a[[k]], b[[k]], tolerance = 1e-10)
  }
  expect_equal(a$n, sum(tb$n), tolerance = testthat_tolerance())
  # the area by hand from the table: pairs in order plus half the ties
  n0 <- tb$n[1:5]
  n1 <- tb$n[6:10]
  auc <- sum(n1 * (cumsum(n0) - n0 / 2)) / (sum(n1) * sum(n0))
  expect_equal(a$auc$auc, auc, tolerance = 1e-13)
  # the cuts: positive above the cut
  t2 <- a$thr[1L, ]
  expect_equal(c(t2$tp, t2$fp, t2$tn, t2$fn),
               c(sum(n1[3:5]), sum(n0[3:5]), sum(n0[1:2]), sum(n1[1:2])),
                   tolerance = testthat_tolerance())
  expect_equal(t2$sens, sum(n1[3:5]) / sum(n1),
      tolerance = testthat_tolerance())
  expect_equal(t2$spec, sum(n0[1:2]) / sum(n0),
      tolerance = testthat_tolerance())
  expect_equal(t2$ppv, sum(n1[3:5]) / sum(n1[3:5] + n0[3:5]),
      tolerance = testthat_tolerance())
  expect_equal(t2$npv, sum(n0[1:2]) / sum(n0[1:2] + n1[1:2]),
      tolerance = testthat_tolerance())
  expect_equal(t2$cerr, (4 * t2$fn + t2$fp) / (4 * sum(n1) + sum(n0)),
      tolerance = testthat_tolerance())
  # cost 1: the error rate
  e <- rskval(tb$level, tb$recon, w = tb$n, cut = 2)$thr
  expect_equal(e$cerr, (e$fn + e$fp) / sum(tb$n),
      tolerance = testthat_tolerance())
  expect_null(rskval(tb$level, tb$recon, w = tb$n)$thr)
  expect_output(print(a), "at the cuts \\(cost of a missed outcome 4\\)")
  # by group, with a cut no score passes
  g <- rskval(rvs, rvy, grp = rep(c("a", "b"), 6), cut = c(0.5, 2))
  expect_identical(g$thr$grp, rep(c("all", "a", "b"), each = 2))
  expect_equal(g$thr$tp[1:2], c(4, 0), tolerance = testthat_tolerance())
  expect_true(is.nan(g$thr$ppv[2L]))
  expect_equal(g$thr$npv[2L], 0.5)
  errs("rskval", list(
    list("`cut` must be finite, with no missing values", c(0.1, 0.2),
         c(0, 1), cut = NA_real_),
    list("`cost` must be positive", c(0.1, 0.2), c(0, 1), cost = 0),
    list("`cost` must be a single number", c(0.1, 0.2), c(0, 1),
         cost = c(1, 2))
  ))
  # pROC's DeLong variance on the cases, ref/evt.txt
  expect_equal(a$auc$se^2, refget("evt")$rk$tbvar, tolerance = 1e-9)
})

test_that("rskval: the documented formulas with counts, from their text", {
  s <- c(0.2, 0.2, 0.5, 0.5, 0.5, 0.7, 0.9, 0.3, 0.6, 0.6)
  y <- c(0, 1, 0, 1, 1, 0, 1, 0, 0, 1)
  w <- c(3, 1, 2, 4, 1, 2, 5, 6, 1, 2)
  r <- rskval(s, y, w = w, bins = 3, cut = 0.5, cuts = c(0.3, 0.6),
              cost = 3, level = 0.9)
  i1 <- which(y == 1)
  i0 <- which(y == 0)
  m <- sum(w[i1])
  n <- sum(w[i0])
  psi <- outer(s[i1], s[i0], function(a, b) (a > b) + 0.5 * (a == b))
  A <- sum(outer(w[i1], w[i0]) * psi) / (m * n)
  v10 <- drop(psi %*% w[i0]) / n
  v01 <- drop(w[i1] %*% psi) / m
  va <- sum(w[i1] * (v10 - A)^2) / (m - 1) / m +
    sum(w[i0] * (v01 - A)^2) / (n - 1) / n
  expect_equal(c(r$auc$n1, r$auc$n0, r$auc$auc, r$auc$se),
               c(m, n, A, sqrt(va)), tolerance = 1e-13)
  h <- qnorm(0.95) * sqrt(va) / (A * (1 - A))
  expect_equal(c(r$auc$lo, r$auc$hi), plogis(qlogis(A) + c(-h, h)),
      tolerance = testthat_tolerance())
  # the bins: ceiling(bins c / N - 1e-9), c the cases at or below
  N <- sum(w)
  cnt <- vapply(s, function(v) sum(w[s <= v]), 0)
  b <- ceiling(3 * cnt / N - 1e-9)
  b <- match(b, sort(unique(b)))
  nb <- tapply(w, b, sum)
  pb <- tapply(w * s, b, sum) / nb
  ob <- tapply(w * y, b, sum) / nb
  expect_equal(r$tab$n, as.numeric(nb), tolerance = testthat_tolerance())
  expect_equal(r$tab$pred, as.numeric(pb), tolerance = testthat_tolerance())
  expect_equal(r$tab$obs, as.numeric(ob), tolerance = testthat_tolerance())
  x <- as.numeric(nb * ob)
  expect_equal(r$tab$lo, qbeta(0.05, x, nb - x + 1), ignore_attr = TRUE)
  expect_equal(r$tab$hi, qbeta(0.95, x + 1, nb - x), ignore_attr = TRUE)
  o <- m / N
  bs <- sum(w * (s - y)^2) / N
  expect_equal(unlist(r$brier[-1], use.names = FALSE),
               c(bs, sum(nb * (pb - ob)^2) / N, sum(nb * (ob - o)^2) / N,
                 o * (1 - o), o, 1 - bs / (o * (1 - o))),
                     tolerance = testthat_tolerance())
  E <- as.numeric(nb * pb)
  expect_equal(c(r$cal$ece, r$cal$mce, r$cal$hl, r$cal$oe),
               c(sum(nb * abs(ob - pb)) / N, max(abs(ob - pb)),
                 sum((x - E)^2 / (E * (1 - E / nb))), m / sum(w * s)),
                     tolerance = testthat_tolerance())
  expect_equal(r$cal$hlp, pchisq(r$cal$hl, 1, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  # the calibration regressions: the likelihood equations hold
  lp <- qlogis(s)
  ph <- plogis(r$cal$int + r$cal$slope * lp)
  expect_lt(max(abs(c(sum(w * (y - ph)), sum(w * (y - ph) * lp)))), 1e-8)
  X <- cbind(1, lp)
  se <- sqrt(diag(solve(crossprod(X * (w * ph * (1 - ph)), X))))
  expect_equal(c(r$cal$intlo, r$cal$slopehi),
               c(r$cal$int - qnorm(0.95) * se[[1]],
                 r$cal$slope + qnorm(0.95) * se[[2]]), tolerance = 1e-8)
  expect_lt(abs(sum(w * (y - plogis(r$cal$citl + lp)))), 1e-8)
  # the cut: positive above it
  tp <- sum(w[s > 0.5 & y == 1])
  fp <- sum(w[s > 0.5 & y == 0])
  tn <- sum(w[s <= 0.5 & y == 0])
  fn <- sum(w[s <= 0.5 & y == 1])
  t1 <- r$thr
  expect_equal(c(t1$tp, t1$fp, t1$tn, t1$fn), c(tp, fp, tn, fn),
      tolerance = testthat_tolerance())
  expect_equal(c(t1$sens, t1$spec, t1$ppv, t1$npv),
               c(tp / (tp + fn), tn / (tn + fp), tp / (tp + fp),
                 tn / (tn + fn)), tolerance = testthat_tolerance())
  expect_equal(c(t1$senslo, t1$senshi),
               c(qbeta(0.05, tp, fn + 1), qbeta(0.95, tp + 1, fn)),
                   tolerance = testthat_tolerance())
  expect_equal(c(t1$npvlo, t1$npvhi),
               c(qbeta(0.05, tn, fn + 1), qbeta(0.95, tn + 1, fn)),
                   tolerance = testthat_tolerance())
  expect_equal(t1$cerr, (3 * fn + fp) / (3 * (tp + fn) + fp + tn),
      tolerance = testthat_tolerance())
  # the bands
  bd <- r$band
  expect_identical(bd$band, c("<= 0.3", "(0.3, 0.6]", "> 0.6"))
  k <- findInterval(s, c(0.3, 0.6), left.open = TRUE) + 1
  expect_equal(bd$n, as.numeric(tapply(w, k, sum)),
      tolerance = testthat_tolerance())
  expect_equal(bd$obs, as.numeric(tapply(w * y, k, sum) / tapply(w, k, sum)),
      tolerance = testthat_tolerance())
  expect_equal(bd$hi[1L], qbeta(0.95, 1 + 1, 10 - 1),
      tolerance = testthat_tolerance())
  # the paired variance is DeLong's L S L' for L = (1, -1)
  s2 <- c(0.4, 0.1, 0.6, 0.3, 0.8, 0.2, 0.7, 0.5, 0.9, 0.35)
  q <- rskval(s, y, w = w, score2 = s2)$pair
  p2 <- outer(s2[i1], s2[i0], function(a, b) (a > b) + 0.5 * (a == b))
  A2 <- sum(outer(w[i1], w[i0]) * p2) / (m * n)
  d10 <- v10 - drop(p2 %*% w[i0]) / n
  d01 <- v01 - drop(w[i1] %*% p2) / m
  vd <- sum(w[i1] * (d10 - (A - A2))^2) / (m - 1) / m +
    sum(w[i0] * (d01 - (A - A2))^2) / (n - 1) / n
  expect_equal(c(q$dif, q$se), c(A - A2, sqrt(vd)), tolerance = 1e-13)
})

test_that("rskval: values of the mapping of the risk-tool papers", {
  s <- c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3)
  y <- c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1)
  r <- rskval(plogis(-2 + s), y)
  expect_equal(r$cal$ece, 0.2142391, tolerance = 1e-6)
  expect_equal(r$auc$auc, 0.7708333, tolerance = 1e-6)
  # the mean over cases of |p - rate of the cases with that score|
  expect_equal(r$cal$ece, mean(abs(plogis(-2 + s) - ave(y, s))),
      tolerance = testthat_tolerance())
  b <- rskval(c(0.1, 0.2, 0.7, 0.3, 0.6), c(0, 0, 1, 0, 1))$brier
  expect_equal(c(b$brier, b$zero, b$unc, b$scaled),
               c(0.078, 0.4, 0.24, 0.675))
})

test_that("rskval: the outcome by a horizon, dropped or weighted", {
  tm <- c(1, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8, 9)
  ev <- c(1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1)
  p <- c(0.8, 0.3, 0.6, 0.7, 0.2, 0.5, 0.4, 0.6, 0.1, 0.3, 0.2, 0.4)
  # by time 5: events at 1, 2, 3, 4; followed past 5, or to 5 exactly
  # without an event: rows 7 to 12; censored before: rows 2 and 5
  y <- c(1, NA, 1, 1, NA, 1, 0, 0, 0, 0, 0, 0)
  k <- !is.na(y)
  d <- rskval(p, time = tm, event = ev, at = 5, cens = "drop")
  expect_equal(d[c("auc", "brier", "cal", "tab")],
               rskval(p[k], y[k])[c("auc", "brier", "cal", "tab")],
                   tolerance = testthat_tolerance())
  expect_identical(c(d$at, d$cens), c("5", "drop"))
  expect_output(print(d), "outcome by time 5 \\(drop\\)")
  # G just before u. Censoring at 2: the event at 2 goes first, so 9
  # later rows and the censored one are at risk; at 4: 6 later rows
  # and the censored one
  g2 <- 1 - 1 / 10
  g4 <- g2 * (1 - 1 / 7)
  w <- c(1, 0, 1, 1 / g2, 0, 1 / g2, rep(1 / g4, 6))
  r <- rskval(p, time = tm, event = ev, at = 5)
  i1 <- which(k & y == 1)
  i0 <- which(k & y == 0)
  psi <- outer(p[i1], p[i0], function(a, b) (a > b) + 0.5 * (a == b))
  A <- sum(outer(w[i1], w[i0]) * psi) / (sum(w[i1]) * sum(w[i0]))
  expect_equal(r$auc$auc, A, tolerance = 1e-13)
  expect_equal(r$auc$n1, sum(w[i1]), tolerance = testthat_tolerance())
  expect_equal(r$brier$brier, sum(w[k] * (p[k] - y[k])^2) / sum(w[k]),
      tolerance = testthat_tolerance())
  expect_equal(r$cal$oe, sum(w[i1]) / sum(w[k] * p[k]),
      tolerance = testthat_tolerance())
  # the weights sum to the cases: nobody is lost
  expect_equal(r$n, 12, tolerance = testthat_tolerance())
  # estimated weights: no standard errors, intervals or tests
  expect_true(all(is.na(r$auc[c("se", "lo", "hi")])))
  expect_true(all(is.na(r$cal[c("intlo", "slopehi", "hl", "hlp")])))
  expect_true(all(is.na(r$tab[c("lo", "hi")])))
  expect_false(is.na(r$cal$slope))
  t1 <- rskval(p, time = tm, event = ev, at = 5, cut = 0.45, cuts = 0.45,
               grp = rep(c("a", "b"), 6))
  expect_true(all(is.na(t1$thr[c("senslo", "npvhi")])))
  expect_true(all(is.na(t1$band[c("lo", "hi")])))
  expect_true(all(is.na(t1$dif[c("se", "z", "p")])))
  expect_equal(t1$thr$sens[1L], sum(w[i1][p[i1] > 0.45]) / sum(w[i1]),
      tolerance = testthat_tolerance())
  # nobody censored before the horizon: both methods are the plain one
  a <- rskval(p, time = tm, event = ev, at = 1.5)
  b <- rskval(p, as.numeric(tm <= 1.5 & ev == 1))
  expect_equal(a$auc, b$auc, tolerance = testthat_tolerance())
  expect_false(is.na(a$auc$se) && !is.na(b$auc$se))
  # counts enter the censoring estimate as repeated rows
  cnt <- c(2, 1, 1, 3, 2, 1, 1, 2, 1, 1, 2, 1)
  i <- rep(seq_along(tm), cnt)
  x1 <- rskval(p, time = tm, event = ev, at = 5, w = cnt)
  x2 <- rskval(p[i], time = tm[i], event = ev[i], at = 5)
  expect_equal(x1$auc, x2$auc, tolerance = 1e-12)
  expect_equal(x1$brier, x2$brier, tolerance = 1e-12)
  errs("rskval", list(
    list("give `y`, or `time`, `event` and `at` without `y`", p,
         time = tm, event = ev),
    list("give `y`, or `time`, `event` and `at` without `y`", p,
         y = ev, time = tm, event = ev, at = 5),
    list("`at` must be a single number", p, time = tm, event = ev,
         at = c(1, 2)),
    list("`at` must be positive", p, time = tm, event = ev, at = 0),
    list("`time` must be at least 0", p, time = -tm, event = ev, at = 5),
    list("`event` must be 0 or 1", p, time = tm, event = ev + 1, at = 5),
    list("`time` must have one value per row, 12", p, time = tm[-1],
         event = ev[-1], at = 5),
    list("`y` must hold both outcomes", p, time = tm, event = ev,
         at = 0.5),
    list("`cens` must be one of", p, time = tm, event = ev, at = 5,
         cens = "km"),
    list("`cuts` must be increasing", p, ev, cuts = c(0.5, 0.2))
  ))
})

test_that("rskval: weighting recovers what dropping loses", {
  set.seed(3)
  n <- 4000
  lp <- rnorm(n)
  tt <- rexp(n, 0.3 * exp(lp))
  cc <- pmin(rexp(n, 0.25), 4)
  p <- 1 - exp(-0.6 * exp(lp))
  full <- rskval(p, as.numeric(tt <= 2))
  ip <- rskval(p, time = pmin(tt, cc), event = tt <= cc, at = 2)
  dr <- rskval(p, time = pmin(tt, cc), event = tt <= cc, at = 2,
               cens = "drop")
  expect_lt(abs(ip$cal$oe - full$cal$oe), 0.03)
  expect_gt(dr$cal$oe - full$cal$oe, 0.06)
  expect_lt(abs(ip$auc$auc - full$auc$auc), 0.01)
  expect_lt(abs(ip$brier$brier - full$brier$brier), 0.005)
  tm <- pmin(tt, cc)[1:300]
  ev <- as.numeric(tt <= cc)[1:300]
  # the reverse Kaplan-Meier of prodlim just before 2 and before each
  # time, stored in ref/evt.txt by dev/ref/evt.R
  G <- refget("evt")$rk$cens
  expect_equal(c(sum(tm), sum(ev)), G$inp, tolerance = 1e-12,
               info = "inputs changed")
  y1 <- ev == 1 & tm <= 2
  w <- ifelse(tm > 2, 1 / G$g2, 0)
  w <- ifelse(y1, 1 / G$gt, w)
  r <- rskval(p[1:300], time = tm, event = ev, at = 2)
  expect_equal(r$brier$brier, sum(w * (p[1:300] - y1)^2) / sum(w),
               tolerance = 1e-10)
  expect_equal(r$auc$n1, sum(w[y1]), tolerance = 1e-10)
})

test_that("rskval: separation leaves the calibration line NA", {
  p <- c(0.1, 0.2, 0.7, 0.3, 0.6)
  y <- c(0, 0, 1, 0, 1)
  r <- rskval(p, y)$cal
  # the scores order the outcomes perfectly: no finite maximum
  expect_true(is.na(r$int))
  expect_true(is.na(r$slope))
  expect_true(is.na(r$intlo))
  # calibration in the large still has one: an intercept with an offset
  f <- suppressWarnings(glm(y ~ 1, binomial, offset = qlogis(p)))
  expect_equal(r$citl, unname(coef(f)), tolerance = 1e-8)
  expect_equal(r$citl, 0.109144464957391, tolerance = 1e-9)
})

test_that("rskval: alt, the other measure by bin and group, by hand", {
  s <- c(0.1, 0.2, 0.2, 0.4, 0.5, 0.5, 0.7, 0.8, 0.9, 0.9)
  y <- c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1)
  g <- c("a", "b", "a", "b", "a", "b", "a", "b", "a", "b")
  a <- c(2, 5, 1, 4, 3, 7, 2, 6, 4, 8)
  w <- c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1)
  r <- rskval(s, y, grp = g, bins = 3, alt = a, w = w)
  # the bins are those of tab for all cases: 4, 5 and 5 cases
  b <- c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3)
  expect_equal(r$tab$n[r$tab$grp == "all"], c(4, 5, 5),
      tolerance = testthat_tolerance())
  for (k in c("all", "a", "b")) {
    for (j in 1:3) {
      i <- b == j & (k == "all" | g == k)
      n <- sum(w[i])
      m <- sum(w[i] * a[i]) / n
      se <- sqrt(sum(w[i] * (a[i] - m)^2) / ((n - 1) * n))
      o <- r$alt[r$alt$grp == k & r$alt$bin == j, ]
      expect_equal(c(o$n, o$mean, o$se, o$lo, o$hi),
                   c(n, m, se, m - qnorm(0.975) * se, m + qnorm(0.975) * se),
                       tolerance = testthat_tolerance())
    }
  }
  # bin 1: a holds 0.1 (2) and 0.2 (1); b holds 0.2 twice (5)
  expect_equal(r$alt$mean[r$alt$grp == "a"][1], 1.5)
  expect_equal(r$alt$mean[r$alt$grp == "b"][1], 5,
      tolerance = testthat_tolerance())
  d <- r$altdif
  ma <- r$alt[r$alt$grp == "a", ]
  mb <- r$alt[r$alt$grp == "b", ]
  expect_equal(d$dif, ma$mean - mb$mean, tolerance = testthat_tolerance())
  expect_equal(d$se, sqrt(ma$se^2 + mb$se^2), tolerance = testthat_tolerance())
  expect_equal(d$p, 2 * pnorm(-abs(d$dif / d$se)),
      tolerance = testthat_tolerance())
  expect_identical(c(d$g1[1], d$g2[1]), c("a", "b"))
  # rows with counts are the rows repeated
  i <- rep(seq_along(s), w)
  e <- rskval(s[i], y[i], grp = g[i], bins = 3, alt = a[i])
  expect_equal(e$alt, r$alt, tolerance = testthat_tolerance())
  # without groups no altdif; a horizon with weights blanks the errors
  expect_null(rskval(s, y, alt = a)$altdif)
  h <- rskval(s, time = c(1, 9, 2, 3, 8, 9, 1, 2, 7, 9),
              event = c(1, 0, 1, 0, 1, 0, 1, 1, 0, 1), at = 5, alt = a)
  expect_true(all(is.na(h$alt$se)))
  expect_false(anyNA(h$alt$mean))
  expect_error(rskval(s, y, alt = a[-1]), "`alt` must have one value per row")
  expect_error(rskval(s, y, alt = c(NA, a[-1])), "`alt` must be finite")
})
