# Tests of R/cmprk.R (moved here from test-evt.R).

crt <- c(1, 2, 2, 3, 4, 5, 5, 6, 7, 8)

crc <- c("A", "B", "cens", "A", "A", "cens", "B", "A", "cens", "B")

# two groups, two causes, ties
c2t <- c(3, 5, 5, 7, 8, 8, 9, 10, 12, 12, 13, 15, 2, 4, 4, 6, 6, 7, 9, 9,
         11, 14, 14, 16)

c2c <- c(1, 2, 0, 1, 1, 2, 0, 1, 2, 1, 0, 1, 2, 1, 1, 2, 0, 1, 2, 2, 1, 0,
         2, 1)

c2g <- rep(c("a", "b"), each = 12)

test_that("cmprk: the Aalen-Johansen estimate and its standard error", {
  r <- cmprk(crt, crc, cens = "cens")
  expect_s3_class(r, "cmprk")
  a <- r$cif[r$cif$cause == "A", ]
  b <- r$cif[r$cif$cause == "B", ]
  expect_identical(a$time, c(1, 2, 3, 4, 5, 6, 7, 8))
  expect_equal(a$nrisk, c(10, 9, 7, 6, 5, 3, 2, 1),
      tolerance = testthat_tolerance())
  expect_equal(a$nevent, c(1, 0, 1, 1, 0, 1, 0, 0),
      tolerance = testthat_tolerance())
  # by hand: 1/10, + (8/10)(1/7), + (24/35)(1/6), + (16/35)(1/3)
  expect_equal(a$cif, c(0.1, 0.1, 3 / 14, 23 / 70, 23 / 70, 101 / 210,
                        101 / 210, 101 / 210), tolerance = 1e-14)
  expect_equal(b$cif, c(0, 0.1, 0.1, 0.1, 3 / 14, 3 / 14, 3 / 14,
                        109 / 210), tolerance = 1e-14)
  # the standard errors of survival's multi-state survfit()
  expect_equal(a$se, c(0.0948683298050514, 0.0948683298050514,
                       0.135041295919058, 0.156184461473704,
                       0.156184461473704, 0.17800105431552,
                       0.17800105431552, 0.17800105431552),
               tolerance = 1e-12)
  expect_equal(b$se, c(0, 0.0948683298050514, 0.0948683298050514,
                       0.0948683298050514, 0.135041295919058,
                       0.135041295919058, 0.135041295919058,
                       0.17800105431552), tolerance = 1e-12)
  # the first step is a binomial share
  expect_equal(a$se[1L], sqrt(0.1 * 0.9 / 10), tolerance = testthat_tolerance())
  expect_equal(c(a$lo[1L], b$lo[8L]),
               c(0.00572345637433475, 0.160792144771621),
               tolerance = 1e-10)
  expect_equal(c(a$hi[1L], b$hi[8L]),
               c(0.35812746050807, 0.790343931642608), tolerance = 1e-10)
  expect_identical(is.na(b$lo), c(TRUE, rep(FALSE, 7L)))
  expect_null(r$test)
  expect_identical(r$tot$events, c(4, 3))
  expect_equal(r$tot$cif, c(101 / 210, 109 / 210),
      tolerance = testthat_tolerance())
  expect_output(print(r), "cmprk: 10 times, 2 causes")
})

test_that("cmprk: Gray's test is cmprsk's", {
  r <- cmprk(c2t, c2c, c2g)
  # the statistics of cuminc() in cmprsk
  expect_equal(r$test$stat, c(0.588275365262136, 0.392552840614245),
               tolerance = 1e-10)
  expect_identical(r$test$cause, c("1", "2"))
  expect_equal(r$test$df, c(1, 1), tolerance = testthat_tolerance())
  expect_equal(r$test$p, pchisq(r$test$stat, 1, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  # survfit(Surv(c2t, factor(c2c)) ~ c2g) at time 9
  at9 <- r$cif[r$cif$time == 9, ]
  expect_equal(at9$cif, c(0.268518518518518, 0.175925925925926,
                          0.261904761904762, 0.357142857142857),
               tolerance = 1e-12)
  expect_equal(at9$se, c(0.13304760479809, 0.113328777578624,
                         0.130694448102099, 0.144056754643685),
               tolerance = 1e-12)
  # without competing endings or censoring the score is the log-rank's:
  # the statistics agree up to the variance estimate
  t1 <- c(1, 3, 4, 6, 9, 2, 5, 7, 8, 10)
  g1 <- rep(c("a", "b"), each = 5)
  lr <- kmrec(t1, grp = g1)$lr$stat
  gr <- cmprk(t1, rep(1, 10), g1)$test$stat
  expect_gt(gr, 0)
  expect_lt(abs(gr - lr), 0.2)
})

test_that("cmprk: agrees with survival and cmprsk on synthetic data", {
  set.seed(8)
  n <- 300
  tt <- ceiling(10 * rexp(n))
  cs <- c("0", "a", "b", "c")[findInterval(runif(n), c(0.3, 0.6, 0.85)) + 1]
  g <- c("x", "y", "z")[1 + seq_len(n) %% 3]
  r <- cmprk(tt, cs, g, cens = "0")
  # the incidences and the Kaplan-Meier estimate sum to 1
  for (gg in unique(g)) {
    i <- g == gg
    km <- kmrec(tt[i], as.numeric(cs[i] != "0"))$km
    s <- rowsum(r$cif$cif[r$cif$grp == gg], r$cif$time[r$cif$grp == gg])
    k <- match(km$time, as.numeric(rownames(s)))
    expect_equal(unname(s[k, 1]) + km$surv, rep(1, nrow(km)),
                 tolerance = 1e-12)
  }
  # survfit() of survival with the causes as states, and cuminc() of
  # cmprsk with Gray's test, stored in ref/evt.txt by dev/ref/evt.R
  ref <- refget("evt")$cr
  ss <- ref$sf
  for (gg in unique(g)) {
    for (k in 1:3) {
      a <- r$cif[r$cif$grp == gg & r$cif$cause == c("a", "b", "c")[k], ]
      i <- ss$strata == paste0("g=", gg)
      j <- match(a$time, ss$time[i])
      expect_equal(a$cif, ss$pstate[i, k][j], tolerance = 1e-12)
      expect_equal(a$se, ss$se[i, k][j], tolerance = 1e-10)
    }
  }
  expect_equal(r$test$stat, ref$gray$stat, tolerance = 1e-9)
  expect_equal(r$test$p, ref$gray$p, tolerance = 1e-9)
  a <- r$cif[r$cif$grp == "y" & r$cif$cause == "b", ]
  e <- ref$gray$yb[match(a$time, ref$gray$time)]
  expect_equal(a$cif, e, tolerance = 1e-12)
  # continuous times, two groups
  t2 <- rexp(n)
  expect_equal(c(sum(tt), sum(cs == "a"), sum(t2)), ref$inp,
               tolerance = 1e-12, info = "inputs changed")
  r2 <- cmprk(t2, cs, g == "x", cens = "0")
  expect_equal(r2$test$stat, ref$gray2, tolerance = 1e-9)
})

test_that("cmprk: order, labels, one cause, edge cases", {
  r <- cmprk(c2t, c2c, c2g)
  o <- 24:1
  q <- cmprk(c2t[o], c2c[o], c2g[o])
  expect_equal(q$cif, r$cif, tolerance = testthat_tolerance())
  expect_equal(q$test, r$test, tolerance = testthat_tolerance())
  f <- cmprk(c2t, factor(c2c), factor(c2g), cens = "0")
  expect_equal(f$cif, r$cif, tolerance = testthat_tolerance())
  # one cause: one minus Kaplan-Meier, with Greenwood's standard error
  one <- cmprk(crt, as.numeric(crc != "cens"))
  km <- kmrec(crt, as.numeric(crc != "cens"))$km
  k <- match(km$time, one$cif$time)
  expect_equal(one$cif$cif[k], 1 - km$surv, tolerance = 1e-12)
  expect_equal(one$cif$se[k][-nrow(km)], km$se[-nrow(km)],
               tolerance = 1e-10)
  # a single ending; every time the same
  s <- cmprk(c(1, 2, 3), c(0, 1, 0))
  expect_equal(s$cif$cif, c(0, 0.5, 0.5))
  expect_equal(cmprk(c(2, 2, 2, 2), c(1, 1, 2, 0))$cif$cif, c(0.5, 0.25))
  # a group with no ending of a cause keeps its rows at 0
  z <- cmprk(c(1, 2, 3, 4), c(1, 0, 2, 2), c("a", "a", "b", "b"))
  expect_equal(z$tot$events, c(1, 0, 0, 2), tolerance = testthat_tolerance())
  expect_identical(nrow(z$test), 2L)
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(nrow(plot(r)), nrow(r$cif))
  expect_identical(nrow(plot(r, stack = TRUE)), nrow(r$cif))
  errs("cmprk", list(
    list("`time` must have at least one value", numeric(), numeric()),
    list("`time` must be finite, with no missing values", c(1, NA),
         c(1, 0)),
    list("`time` must be at least 0", c(-1, 2), c(1, 0)),
    list("`cause` must be labels", c(1, 2), c(1, NA)),
    list("`cause` must have one label per value, 2", c(1, 2), c(1, 0, 1)),
    list("`cause` has no endings: every time is censored", c(1, 2),
         c(0, 0)),
    list("`cause` has no endings", c(1, 2), c("o", "o"), cens = "o"),
    list("`cens` must be one label", c(1, 2), c(1, 0), cens = c(0, 1)),
    list("`grp` must be labels", c(1, 2), c(1, 0), grp = c("a", NA)),
    list("`level` must be one number strictly between 0 and 1", c(1, 2),
         c(1, 0), level = 0)
  ))
  expect_error(plot(r, stack = NA), "cmprk: `stack` must be TRUE or FALSE")
})

test_that("cmprk: rows with counts are the rows repeated", {
  st <- c("Dismissed", "Convicted", "Pending", "Consolidated")
  set.seed(33)
  n <- 200
  tm <- ceiling(rexp(n, 0.05))
  how <- st[1 + seq_len(n) %% 4]
  g <- c("a", "b", "c")[1 + (seq_len(n) %/% 4) %% 3]
  k <- 1 + seq_len(n) %% 3
  i <- rep(seq_len(n), k)
  a <- cmprk(tm, factor(how), g, cens = "Pending", w = k)
  b <- cmprk(tm[i], how[i], g[i], cens = "Pending")
  expect_identical(unique(a$cif$cause),
                   c("Consolidated", "Convicted", "Dismissed"))
  expect_equal(a$cif, b$cif, tolerance = 1e-10)
  expect_equal(a$tot, b$tot, tolerance = 1e-10)
  expect_equal(a$test, b$test, tolerance = 1e-9)
  expect_equal(a$n, sum(k), tolerance = testthat_tolerance())
  errs("cmprk", list(
    list("`w` must be positive", c(1, 2), c(1, 0), w = c(1, 0)),
    list("`w` must have one value per row, 2", c(1, 2), c(1, 0), w = 1)
  ))
})

test_that("cmprk: the variance of the incidence, term by term", {
  r <- cmprk(c2t, c2c, c2g, w = rep(c(1, 2), 12), level = 0.9)
  for (g in c("a", "b")) {
    i <- c2g == g
    w <- rep(c(1, 2), 12)[i]
    tm <- sort(unique(c2t[i]))
    n <- vapply(tm, function(u) sum(w[c2t[i] >= u]), 0)
    d <- vapply(tm, function(u) sum(w[c2t[i] == u & c2c[i] != 0]), 0)
    dk <- vapply(tm, function(u) sum(w[c2t[i] == u & c2c[i] == 1]), 0)
    S <- cumprod(1 - d / n)
    Sm <- c(1, S[-length(S)])
    f <- cumsum(Sm * dk / n)
    v <- vapply(seq_along(tm), function(J) {
      j <- seq_len(J)
      sum((f[J] - f[j])^2 * ifelse(n[j] > d[j],
                                    d[j] / (n[j] * (n[j] - d[j])), 0) +
            Sm[j]^2 * dk[j] * (n[j] - dk[j]) / n[j]^3 -
            2 * (f[J] - f[j]) * Sm[j] * dk[j] / n[j]^2)
    }, 0)
    a <- r$cif[r$cif$grp == g & r$cif$cause == "1", ]
    expect_equal(a$nrisk, n, tolerance = testthat_tolerance())
    expect_equal(a$cif, f, tolerance = 1e-13)
    expect_equal(a$se, sqrt(v), tolerance = 1e-10)
    ok <- f > 0 & f < 1
    e <- qnorm(0.95) * sqrt(v[ok]) / (f[ok] * log(f[ok]))
    expect_equal(a$lo[ok], f[ok]^exp(-e), tolerance = 1e-10)
    expect_equal(a$hi[ok], f[ok]^exp(e), tolerance = 1e-10)
  }
})

test_that("cmprk: Gray's score and covariance, term by term", {
  # three groups, ties of every kind
  tm <- c(1, 2, 2, 3, 3, 3, 4, 5, 5, 6, 6, 7, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8,
          1, 3, 3, 4, 5, 5, 6, 7, 7, 8, 9, 9)
  cs <- c(1, 1, 2, 1, 1, 0, 2, 1, 2, 1, 0, 1, 2, 1, 1, 1, 2, 0, 1, 1, 2, 1,
          1, 2, 1, 0, 1, 1, 2, 2, 1, 1, 0, 1)
  gp <- rep(c("a", "b", "c"), c(12, 10, 12))
  r <- cmprk(tm, cs, gp)
  ut <- sort(unique(tm))
  G <- 3
  M <- length(ut)
  lev <- c("a", "b", "c")
  nn <- dk <- oo <- Sm <- Sp <- Fm <- matrix(0, M, G)
  for (g in 1:G) {
    i <- gp == lev[g]
    S <- 1
    f <- 0
    for (j in 1:M) {
      nn[j, g] <- sum(tm[i] >= ut[j])
      dk[j, g] <- sum(tm[i] == ut[j] & cs[i] == 1)
      oo[j, g] <- sum(tm[i] == ut[j] & cs[i] == 2)
      Sm[j, g] <- S
      Fm[j, g] <- f
      if (nn[j, g] > 0) {
        f <- f + S * dk[j, g] / nn[j, g]
        S <- S * (1 - (dk[j, g] + oo[j, g]) / nn[j, g])
      }
      Sp[j, g] <- S
    }
  }
  h <- ifelse(nn > 0 & Sm > 0, nn / Sm, 0)
  R <- h * (1 - Fm)
  D <- rowSums(dk)
  dF <- D / rowSums(h)
  F0 <- cumsum(dF)
  dG <- dF / (1 - c(0, F0[-M]))
  z <- colSums(dk - R * D / rowSums(R))
  V <- matrix(0, G, G)
  for (l in 1:G) {
    e <- vapply(1:G, function(g) h[, g] * ((g == l) - h[, l] / rowSums(h)),
                numeric(M))
    cc <- apply(e * dG, 2, function(v) {
      vapply(seq_len(M), function(j) sum(v[seq_len(M) > j]), 0)
    })
    b <- ifelse(Sp[, l] > 0, 1 - (1 - F0) / Sp[, l], 0)
    ml <- Sm[, l] * rowSums(h)
    tau <- ifelse(ml > 1, pmax(ml - D, 0) / (ml - 1), 0)
    tau <- ifelse(D <= 1, 1, tau)
    v1 <- ifelse(h[, l] > 0, dF / h[, l], 0) * tau
    dl <- dk[, l] + oo[, l]
    v2 <- ifelse(nn[, l] > dl,
                 (1 - F0)^2 * oo[, l] / (nn[, l] - dl)^2 *
                   (nn[, l] - oo[, l]) / pmax(nn[, l] - 1, 1), 0)
    for (g in 1:G) {
      for (k in 1:G) {
        V[g, k] <- V[g, k] +
          sum((e[, g] + cc[, g] * b) * (e[, k] + cc[, k] * b) * v1 +
                cc[, g] * cc[, k] * v2)
      }
    }
  }
  st <- sum(z[1:2] * solve(V[1:2, 1:2], z[1:2]))
  expect_equal(r$test$stat[1L], st, tolerance = 1e-10)
  expect_equal(r$test$p[1L], pchisq(st, 2, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  # the scores sum to 0 and the statistic does not depend on the group
  # left out
  expect_lt(abs(sum(z)), 1e-12)
  expect_equal(sum(z[2:3] * solve(V[2:3, 2:3], z[2:3])), st,
      tolerance = testthat_tolerance())
  re <- cmprk(tm, cs, c(a = "z", b = "y", c = "x")[gp])
  expect_equal(re$test$stat, r$test$stat, tolerance = 1e-10)
  # cuminc() of cmprsk, ref/evt.txt
  expect_equal(r$test$stat, refget("evt")$cr$hand, tolerance = 1e-10)
})
