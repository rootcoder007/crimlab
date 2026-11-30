# Traffic functions against hand computations and their sources' cases.

test_that("trfx: exposure as the MTO metadata defines it", {
  r <- trfx(aadt = c(19800, 5200), len = c(0.23, 4.1), year = c(1988, 2023),
            dhv = c(10, 12), dsplit = c(70, 55), trk = c(21.8, 8),
            n = c(3, 4), yrs = 1)
  expect_identical(r$days, c(366, 365))
  expect_equal(r$vkt, c(19800 * 0.23 * 366, 5200 * 4.1 * 365))
  expect_equal(r$mvkm, r$vkt / 1e6)
  expect_equal(r$dhvv, c(1980, 624))
  expect_equal(r$ddhv, c(1980 * 0.7, 624 * 0.55))
  expect_equal(r$aadtt, c(19800 * 0.218, 5200 * 0.08))
  expect_equal(r$rate, c(3, 4) / r$mvkm)
  # HSM chapter 4: 22,000 entering vehicles a day over 3 years, 34 crashes
  i <- trfx(tev = 22000, n = 34, yrs = 3)
  expect_equal(round(i$mev, 1), 24.1)
  expect_equal(round(i$rate, 2), 1.41)
  # missing volumes propagate
  expect_true(is.na(trfx(c(NA, 5), c(1, 1))$vkt[1]))
  expect_error(trfx(1:2, 1), "one value per row, 2")
  expect_error(trfx(tev = 1, aadt = 1), "not both")
  expect_error(trfx(-1, 1), "finite numbers from 0")
})

test_that("crtrt: the HSM worked case and the definition", {
  # intersection 7: R_a = 1.03 of its population, MEV 24.1; the HSM prints
  # R_c = 1.40, the formula gives 1.391 (the printed value is rounded)
  rc <- 1.03 + qnorm(0.95) * sqrt(1.03 / 24.1) + 1 / (2 * 24.1)
  expect_lt(abs(rc - 1.40), 0.01)
  r <- crtrt(c(34, 10), c(24.1, 14.0))
  ra <- 44 / 38.1
  expect_equal(r$ra, rep(ra, 2))
  expect_equal(r$rc, ra + qnorm(0.95) * sqrt(ra / c(24.1, 14)) +
                 1 / (2 * c(24.1, 14)))
  expect_identical(r$flag, r$rate > r$rc)
  # P of HSM exhibit 4-46 from the level
  expect_equal(round(qnorm(c(0.85, 0.9, 0.95, 0.99, 0.995)), 3),
               c(1.036, 1.282, 1.645, 2.326, 2.576))
  g <- crtrt(c(1, 2, 3, 4), c(1, 1, 2, 2), grp = c("x", "x", "y", "y"))
  expect_equal(g$ra, c(1.5, 1.5, 7 / 4, 7 / 4))
  expect_equal(crtrt(1, 1, p = 2)$rc, 1 + 2 + 0.5)
  expect_error(crtrt(1:2, 1), "one value per value of `n`, 2")
  expect_error(crtrt(1, 1, level = 0.1), "`level` must be above 0.5")
  # Lord, Qin and Geedipally (2021), exercise 8.3: R_r = 1.19, AADT 53,896,
  # 2 years: R_c = 1.49
  m <- 53896 * 2 * 365 / 1e6
  expect_equal(round(1.19 + qnorm(0.95) * sqrt(1.19 / m) + 1 / (2 * m), 2),
               1.49)
  expect_equal(crtrt(c(4, 6), c(2, 2))$rel, c(4 / 2, 6 / 2) / 2.5)
  expect_s3_class(crtrt(1, 1), "crtrt")
  expect_error(crtrt(1, 1, level = 0.5), "`level` must be above 0.5")
  # an upper limit: above the average rate at every level allowed
  for (lv in c(0.51, 0.9, 0.95, 0.99)) {
    r <- crtrt(c(3, 9, 1), c(2, 5, 0.5), level = lv)
    expect_true(all(r$rc > r$ra))
  }
})

test_that("ebsafe: weights, estimates and the HSM yearly form", {
  # HSM intersection 7: predicted 2.5, 2.5, 2.7; 34 crashes; w = 0.2
  k <- (1 / 0.2 - 1) / 7.7
  r <- ebsafe(c(12, 11, 11), c(2.5, 2.5, 2.7), k = k, site = rep("7", 3))
  t <- r$tab
  expect_equal(t$w, 0.2)
  expect_equal(t$eb, 0.2 * 7.7 + 0.8 * 34)
  expect_equal(t$var, 0.8 * t$eb)
  cc <- c(1, 1, 2.7 / 2.5)
  n1 <- 0.2 * 2.5 + 0.8 * 34 / sum(cc)
  expect_equal(round(n1, 1), 9.3)
  expect_equal(t$last, n1 * 2.7 / 2.5)
  expect_equal(t$vlast, t$last * 0.8 * (2.7 / 2.5) / sum(cc))
  expect_equal(n1 * sum(cc), t$eb)
  expect_equal(t$excess, t$eb - 7.7)
})

test_that("ebsafe: the HSM sample problem of section 9.10", {
  # 13 passing-lane sites: observed before (5 years) and after (2 years),
  # predicted before and after (columns 19 and 25), k (column 20)
  xb <- c(16, 6, 4, 16, 1, 5, 17, 12, 8, 3, 9, 9, 16)
  xa <- c(2, 2, 2, 1, 1, 1, 9, 0, 0, 0, 5, 6, 1)
  pb <- c(13.18, 13.15, 7.16, 8.56, 3.93, 4.19, 8.26, 5.22, 6.49, 5.31,
          5.75, 8.19, 6.79)
  pa <- c(5.26, 5.25, 2.86, 3.41, 1.57, 1.67, 3.30, 1.92, 2.36, 1.93, 2.09,
          2.98, 2.47)
  k <- c(0.212, 0.268, 0.493, 0.236, 0.514, 0.472, 0.239, 0.332, 0.268,
         0.328, 0.303, 0.213, 0.257)
  r <- ebsafe(c(xb, xa), c(pb, pa), k = rep(k, 2), site = rep(1:13, 2),
              after = rep(c(FALSE, TRUE), each = 13))
  t <- r$tab[order(as.numeric(r$tab$site)), ]
  # the manual's column 21 (w) and 22 (expected before), rounded
  expect_equal(round(t$w[1], 3), 0.264)
  expect_equal(round(t$eb[1], 2), 15.26)
  # the manual rounds r to 0.399 before multiplying: 6.08 there
  expect_lt(abs(t$lam[1] - 6.08), 0.02)
  expect_equal(round(r$lam, 1), 42.9)
  expect_equal(round(r$theta, 3), 0.695)
  expect_equal(round(r$sd, 3), 0.138)
  expect_equal(round(r$chg, 1), 30.5)
})

test_that("ebsafe: before-after index by its formulas", {
  d <- data.frame(site = rep(c("a", "b"), each = 4), yr = rep(1:4, 2),
                  obs = c(9, 11, 4, 3, 2, 3, 1, 2),
                  pred = c(5, 5, 5.5, 5.5, 2, 2, 2.2, 2.2))
  r <- ebsafe(d$obs, d$pred, 0.3, site = d$site, year = d$yr,
              after = d$yr >= 3)
  wa <- 1 / (1 + 0.3 * 10)
  wb <- 1 / (1 + 0.3 * 4)
  na <- wa * 10 + (1 - wa) * 20
  nb <- wb * 4 + (1 - wb) * 5
  lam <- na * 1.1 + nb * 1.1
  v <- na * 1.1^2 * (1 - wa) + nb * 1.1^2 * (1 - wb)
  p <- 7 + 3
  th <- (p / lam) / (1 + v / lam^2)
  expect_equal(r$theta, th)
  expect_equal(r$sd, sqrt((p / lam)^2 * (1 / p + v / lam^2)) /
                 (1 + v / lam^2))
  expect_equal(r$chg, 100 * (1 - th))
  expect_error(ebsafe(c(1, 0), c(1, 1), 0.2, after = c(FALSE, TRUE)),
               "needs rows after")
  expect_error(ebsafe(1, 1, c(0.1, 0.2), site = "a"), "one number or one")
})

test_that("trfgr: log-linear growth as lm() fits it", {
  a <- c(19800, 20200, 22100, NA, 23900, 24500)
  y <- 1988:1993
  r <- trfgr(a, y, h = 1996)
  m <- lm(log(a) ~ y)
  expect_equal(r$tab$b, unname(coef(m)[2]))
  expect_equal(r$tab$se, summary(m)$coefficients[2, 2])
  ci <- confint(m)[2, ]
  expect_equal(c(r$tab$lo, r$tab$hi), unname(exp(ci) - 1))
  p <- predict(m, data.frame(y = 1996), interval = "prediction")
  expect_equal(c(r$fc$fit, r$fc$lo, r$fc$hi), unname(exp(p[1, ])))
  expect_equal(r$tab$cagr, (24500 / 19800)^(1 / 5) - 1)
  expect_identical(r$tab$miss, 1L)
  g <- trfgr(c(1, 2, 4, 8), c(1, 2, 1, 2), grp = c("a", "a", "b", "b"))
  expect_equal(g$tab$gr, c(1, 1))
  expect_true(all(is.na(g$tab$se)))
  expect_error(trfgr(1:3, c(1, 1, 2)), "a year twice")
})

test_that("ptintv: the PAM formulas", {
  r <- ptintv(120, units = 3, speed = 20, fu = 0.4)
  expect_equal(r$pi, 120 / (3 * 20 * 0.4))
  u <- ptintv(120, speed = 20, pi = 2, wc = 84, slen = 8)
  # D.2.14 with full uncommitted time: M W / (7 S L PI)
  expect_equal(u$npp, 120 * 84 / (7 * 20 * 8 * 2))
  expect_equal(ptintv(120, units = u$units, speed = 20)$pi * 84 / 168, 2)
  expect_error(ptintv(1, speed = 1), "give `units`")
})

test_that("erlpri: Cobham's waits conserve the FCFS mean wait", {
  l <- c(2, 5, 8)
  r <- erlpri(l, 1.5, 12)
  fc <- erlq(sum(l), 1.5, 12)$tab$wq
  expect_equal(sum(l * r$tab$wq) / sum(l), fc, tolerance = 1e-12)
  expect_equal(r$wfcfs, fc)
  expect_equal(erlpri(7, 1.5, 6)$tab$wq, erlq(7, 1.5, 6)$tab$wq)
  expect_true(all(diff(r$tab$wq) > 0))
  expect_error(erlpri(c(5, 5), 1, 10), "not below `c` = 10")
})

test_that("enfal: shares and largest remainders", {
  r <- enfal(c(a = 10.2, b = 9.6, c = 6.1, d = 4.5), total = 100, min = 5)
  q <- 80 * c(10.2, 9.6, 6.1, 4.5) / 30.4
  expect_equal(r$exact, 5 + q)
  b <- floor(q)
  left <- 80 - sum(b)
  o <- order(-(q - b))
  b[o[seq_len(left)]] <- b[o[seq_len(left)]] + 1
  expect_equal(r$int, 5 + b)
  expect_identical(sum(r$int), 100)
  expect_identical(enfal(c(1, 1, 1), 2)$int, c(1, 1, 0))
  expect_error(enfal(c(1, 1), 3, min = 2), "more than `total`")
})

test_that("mtord: the synthetic sample", {
  f <- file.path(Sys.getenv("W", "."), "inst/extdata/mtosamp.csv")
  if (!file.exists(f)) f <- system.file("extdata", "mtosamp.csv",
                                        package = "crimlab")
  skip_if(!nzchar(f) || !file.exists(f))
  m <- mtord(f)
  expect_identical(m$nread, 12L)
  expect_identical(m$n9999, 1L)
  t <- m$tab
  expect_identical(nrow(t), 11L)
  expect_identical(t$aadt[1], 21000)
  expect_true(is.na(t$aadt[7]))
  expect_identical(t$key[5], "90010+1.200")
  expect_identical(t$counted[1:2], c(TRUE, FALSE))
  expect_identical(nrow(mtord(f, keep9999 = TRUE)$tab), 12L)
  expect_identical(m$nna, 1L)
  expect_length(m$gaps, 0)
  # one key holding two sections, and a year missing from the file
  g2 <- tempfile(fileext = ".csv")
  l <- readLines(f)
  d2 <- sub(",2023,", ",2022,", l[4])
  d2 <- sub(",SYNTHETIC A-B,1,", ",SYNTHETIC A-B,9,", d2)
  writeLines(c(l[1:3], d2, l[6]), g2)
  expect_warning(m2 <- mtord(g2), "1 LHRS key\\(s\\) hold more than one")
  expect_identical(m2$ndup, 2L)
  expect_setequal(m2$tab$key[1:3], c("90000+0.000/1", "90000+0.000/1",
                                     "90000+0.000/9"))
  g <- tempfile(fileext = ".csv")
  writeLines(c("LHRS,Offset", "1,2"), g)
  expect_error(mtord(g), "the file has no column Year")
})

test_that("mtord: text, lines and bytes read as the file does", {
  f <- system.file("extdata", "mtosamp.csv", package = "crimlab")
  skip_if(!nzchar(f))
  m <- mtord(f)
  expect_identical(mtord(text = readLines(f)), m)
  expect_identical(mtord(text = paste(readLines(f), collapse = "\n")), m)
  expect_identical(mtord(text = readBin(f, "raw", file.size(f))), m)
  expect_identical(mtord(text = readLines(f), keep9999 = TRUE),
                   mtord(f, keep9999 = TRUE))
  expect_error(mtord(), "exactly one of `file` and `text`")
  expect_error(mtord(f, text = "a"), "exactly one of `file` and `text`")
  expect_error(mtord(text = 1), "`text` must be")
})
