# svyrep(): the worked example of the replicate types by hand; every
# type, statistic, domain and contrast against stored values of survey
# 4.5 (dev/ref-svyr.R) and against survey itself when installed; the
# jackknife built from strata and units; quantiles; missing values, the
# edge cases and the refusals.

y8 <- c(1, 0, 1, 1, 0, 1, 0, 0)
w8 <- c(10, 12, 8, 15, 11, 9, 14, 13)
g8 <- rep(c("a", "b"), each = 4)
R8 <- cbind(c(12, 0, 9, 20, 13, 0, 15, 14), c(0, 14, 10, 16, 0, 11, 17, 15),
            c(11, 13, 0, 0, 12, 10, 16, 0), c(13, 12, 9, 17, 12, 10, 0, 16))
d <- svrdata()
RW <- svrboot(d)
rs <- rep(c(0.5, 0.8, 1), 10)
se <- function(...) svyrep(...)$est$se

test_that("the worked example is reproduced by hand", {
  r <- svyrep(y8, w8, R8)
  expect_equal(r$est$est, 0.4565217, tolerance = 1e-6)
  tr <- colSums(R8 * y8) / colSums(R8)
  expect_equal(tr, c(0.4939759, 0.4457831, 0.3387097, 0.5505618),
               tolerance = 1e-6)
  th <- sum(w8 * y8) / sum(w8)
  expect_equal(r$est$se, sqrt(sum((tr - th)^2) / 4), tolerance = 1e-14)
  expect_equal(r$est$se, 0.07784816, tolerance = 1e-6)
  expect_equal(se(y8, w8, R8, stat = "total"), 11.35782, tolerance = 1e-6)
  expect_equal(se(y8, w8, R8, mean = 12), 0.269674, tolerance = 1e-6)
  expect_equal(se(y8, w8, R8, type = "fay", fay = 0.5), 0.1556963,
               tolerance = 1e-6)
  expect_equal(se(y8, w8, R8, type = "jk1"), 0.134837, tolerance = 1e-6)
  a <- svyrep(y8, w8, R8, by = g8)$est
  expect_equal(c(a$est[1], a$se[1]), c(0.7333333, 0.1966372),
               tolerance = 1e-6)
  # a mean bootstrap of C samples is Fay's method at 1 - 1 / sqrt(C)
  expect_equal(se(y8, w8, R8, mean = 12),
               se(y8, w8, R8, type = "fay", fay = 1 - 1 / sqrt(12)),
               tolerance = 1e-14)
  expect_identical(r$est$df, 3)
  expect_equal(r$est$hi, r$est$est + qt(0.975, 3) * r$est$se,
               tolerance = 1e-14)
  expect_output(print(r), "4 replicates \\(boot, mean = 1\\)")
})

test_that("every type agrees with the stored values of survey", {
  # se of: mean, total, ratio, proportion, three domain means, a contrast
  want <- list(
    boot = c(0.123913989426407, 2352.06835764592, 0.0257562915561604,
             0.0317845258269091, 0.222577103422229, 0.26579173514654,
             0.244587421616744, 0.362587004796695),
    mboot = c(0.429250650910178, 8147.80379663565, 0.0892224111796542,
              0.110104827253384, 0.771029703457626, 0.920729579011394,
              0.847275682264942, 1.25603822894419),
    fay = c(0.177019984894867, 3360.09765377989, 0.0367947022230863,
            0.045406465467013, 0.317967290603184, 0.379702478780771,
            0.349410602309635, 0.51798143542385),
    jk1 = c(0.667297254970722, 12666.2757435695, 0.138701874850531,
            0.171164909894529, 1.19861438422332, 1.43133229813836,
            1.31714357515826, 1.95259077775547),
    jkn = c(0.626737257117908, 11669.9697061986, 0.128015779395851,
            0.145771047455349, 1.0699873141798, 1.27020064184778,
            1.2160131636834, 1.75145823937713),
    sboot = c(0.126031835962543, 2389.71119708602, 0.0260633872569661,
              0.0316881662083268, 0.226213561675006, 0.267436572745735,
              0.245827044489279, 0.367501329152986)
  )
  arg <- list(
    boot = list(), mboot = list(mean = 12),
    fay = list(type = "fay", fay = 0.3), jk1 = list(type = "jk1"),
    jkn = list(type = "jkn", rscales = rs),
    sboot = list(type = "other", scale = 1 / 29, ctr = "mean")
  )
  for (k in names(want)) {
    f <- function(...) do.call(svyrep, c(list(...), arg[[k]]))
    b <- f(d$y, d$w, RW, by = d$region)
    got <- c(f(d$y, d$w, RW)$est$se, f(d$y, d$w, RW, stat = "total")$est$se,
             f(d$y, d$w, RW, stat = "ratio", den = d$x)$est$se,
             f(d$v, d$w, RW, stat = "prop")$est$se, b$est$se, b$cmp$se[1])
    expect_equal(got, want[[k]], tolerance = 1e-12, info = k)
  }
  # "brr" is the bootstrap's factor
  expect_equal(se(d$y, d$w, RW, type = "brr"), want$boot[1],
               tolerance = 1e-12)
  r <- svyrep(d$y, d$w, RW, stat = "ratio", den = d$x)
  expect_equal(r$est$est, 0.483989952420717, tolerance = 1e-13)
  q <- svyrep(d$e, d$w, RW, stat = "quantile")$est
  expect_equal(c(q$est, q$se), c(1.96404918003827, 0.0765183121401202),
               tolerance = 1e-12)
})

test_that("each type agrees with survey::svrepdesign", {
  skip_if_not_installed("survey")
  mk <- function(type, ...) {
    suppressWarnings(survey::svrepdesign(
      data = d, weights = ~w, repweights = RW, type = type,
      combined.weights = TRUE, ...
    ))
  }
  des <- list(
    list(mk("BRR", mse = TRUE), list(type = "brr")),
    list(mk("Fay", rho = 0.4, mse = TRUE), list(type = "fay", fay = 0.4)),
    list(mk("JK1", scale = 29 / 30, mse = TRUE), list(type = "jk1")),
    list(mk("JKn", scale = 1, rscales = rs, mse = TRUE),
         list(type = "jkn", rscales = rs)),
    list(mk("other", scale = 5 / 30, rscales = rep(1, 30), mse = TRUE),
         list(mean = 5)),
    list(mk("bootstrap", mse = FALSE),
         list(type = "other", scale = 1 / 29, ctr = "mean"))
  )
  for (k in des) {
    s <- k[[1]]
    f <- function(...) do.call(svyrep, c(list(...), k[[2]]))
    expect_equal(f(d$y, d$w, RW)$est$se,
                 as.numeric(survey::SE(survey::svymean(~y, s))),
                 tolerance = 1e-10)
    expect_equal(f(d$y, d$w, RW, stat = "total")$est$se,
                 as.numeric(survey::SE(survey::svytotal(~y, s))),
                 tolerance = 1e-10)
    expect_equal(f(d$y, d$w, RW, stat = "ratio", den = d$x)$est$se,
                 as.numeric(survey::SE(survey::svyratio(~y, ~x, s))),
                 tolerance = 1e-10)
    b <- survey::svyby(~v, ~region, s, survey::svymean, covmat = TRUE)
    m <- f(d$v, d$w, RW, stat = "prop", by = d$region, ref = "n")
    expect_equal(m$est$se, as.numeric(survey::SE(b)), tolerance = 1e-10)
    kk <- survey::svycontrast(b, c(1, -1, 0))
    expect_equal(c(m$cmp$diff[1], m$cmp$se[1]),
                 as.numeric(c(coef(kk), survey::SE(kk))), tolerance = 1e-10)
  }
})

test_that("strata and units give the stratified jackknife", {
  st <- c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2)
  ps <- c(1, 1, 2, 2, 1, 1, 2, 2, 3, 3)
  w <- c(3, 4, 5, 2, 6, 3, 4, 5, 2, 4)
  y <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
  r <- svyrep(y, w, strata = st, psu = ps)
  expect_equal(c(r$est$est, r$est$se), c(0.5, 0.1985), tolerance = 1e-3)
  expect_identical(c(r$est$df, r$est$nrep), c(3, 5))
  expect_identical(r$des$type, "jkn")
  # a total: the linearisation variance exactly
  expect_equal(se(y, w, strata = st, psu = ps, stat = "total"),
               svymx(y, w, st, ps, stat = "total")$est$se,
               tolerance = 1e-12)
  expect_equal(se(y, w, strata = st, psu = ps, stat = "total"), 6.5574,
               tolerance = 1e-5)
  # stored: survey::as.svrepdesign(type = "JKn") on the larger sample
  b <- svyrep(d$y, d$w, strata = d$region, psu = d$block)
  expect_equal(b$est$se, 0.136508587045301, tolerance = 1e-12)
  expect_identical(b$est$df, 15)
  expect_equal(se(d$y, d$w, strata = d$region, psu = d$block,
                  stat = "total"), 2479.77406151403, tolerance = 1e-12)
  # units alone: one stratum; strata alone: each respondent a unit
  expect_identical(svyrep(y, w, psu = 1:10)$est$nrep, 10)
  expect_identical(svyrep(y, w, strata = st)$est$df, 8)
  expect_error(svyrep(y, w, strata = st, psu = st),
               "svyrep: a stratum has one first-stage unit")
  expect_error(svyrep(y, w), "svyrep: give `rep`")
})

test_that("intervals, quality and quantiles", {
  p <- svyrep(d$v, d$w, RW, stat = "prop", ci = "logit", df = 12)$est
  h <- qt(0.975, 12) * p$se / (p$est * (1 - p$est))
  expect_equal(c(p$lo, p$hi), plogis(qlogis(p$est) + c(-h, h)),
               tolerance = 1e-13)
  expect_identical(p$df, 12)
  expect_equal(p$cv, 100 * p$se / p$est, tolerance = 1e-14)
  expect_identical(p$qual, svyqual(p$cv, sum(d$v), 180))
  expect_identical(svyrep(d$y, d$w, RW, level = 0.9)$level, 0.9)
  # the weighted median by hand, and a quantile of unit weights
  o <- order(d$e)
  cw <- cumsum(d$w[o])
  expect_identical(svyrep(d$e, d$w, RW, stat = "quantile")$est$est,
                   d$e[o][which(cw >= 0.5 * sum(d$w))[1]])
  expect_identical(
    svyrep(c(5, 1, 3, 2, 4), rep(1, 5), cbind(c(1, 1, 1, 1, 0), 1),
           stat = "quantile", q = 0.4)$est$est, 2
  )
  expect_error(svyrep(d$e, d$w, -RW, stat = "quantile"),
               "needs replicate weights from 0")
})

test_that("missing values, zero weights, labels and row order", {
  yn <- d$y
  yn[c(3, 50)] <- NA
  expect_error(svyrep(yn, d$w, RW), "`narm = TRUE` drops their rows")
  r <- svyrep(yn, d$w, RW, narm = TRUE)
  k <- !is.na(yn)
  expect_identical(r$nna, 2L)
  expect_equal(r$est, svyrep(d$y[k], d$w[k], RW[k, ])$est,
               tolerance = 1e-14)
  bn <- d$region
  bn[7] <- NA
  expect_identical(svyrep(d$y, d$w, RW, by = bn, narm = TRUE)$nna, 1L)
  # a factor, text and numbers name the same domains
  a <- svyrep(d$y, d$w, RW, by = d$region)
  f <- svyrep(d$y, d$w, RW, by = factor(d$region, c("s", "n", "e")))
  expect_identical(a, f)
  expect_identical(a$est$dom, c("e", "n", "s"))
  expect_identical(svyrep(d$y, d$w, RW, by = d$block > 9)$est$dom,
                   c("FALSE", "TRUE"))
  # the reference by label or position
  expect_identical(svyrep(d$y, d$w, RW, by = d$region, ref = "n")$cmp,
                   svyrep(d$y, d$w, RW, by = d$region, ref = 2)$cmp)
  expect_identical(a$cmp$dom, c("n", "s"))
  # row order
  set.seed(3)
  i <- sample(180)
  s <- svyrep(d$y[i], d$w[i], RW[i, ], by = d$region[i])
  expect_equal(s$est, a$est, tolerance = 1e-12)
  expect_equal(s$cmp, a$cmp, tolerance = 1e-12)
  # rows of no weight change nothing but the count
  z <- svyrep(c(d$y, 9), c(d$w, 0), rbind(RW, 0))
  expect_equal(z$est$se, se(d$y, d$w, RW), tolerance = 1e-14)
  # a data frame of replicates; negative replicate weights are taken
  expect_identical(svyrep(d$y, d$w, as.data.frame(RW))$est,
                   svyrep(d$y, d$w, RW)$est)
  expect_true(is.finite(se(y8, w8, R8 - 3, stat = "total")))
})

test_that("a replicate without the domain is left out and counted", {
  R <- R8
  R[1:4, 2] <- 0
  r <- svyrep(y8, w8, R, by = g8, type = "jk1")$est
  expect_identical(r$nrep, c(3, 4))
  tr <- (colSums(R[1:4, ] * y8[1:4]) / colSums(R[1:4, ]))[-2]
  expect_equal(r$se[1], sqrt(2 / 3 * sum((tr - r$est[1])^2)),
               tolerance = 1e-14)
  expect_identical(r$df, c(2, 3))
  # a total is defined there: nothing is left out
  expect_identical(svyrep(y8, w8, R, by = g8, stat = "total")$est$nrep,
                   c(4, 4))
})

test_that("what cannot be estimated is refused in words", {
  expect_error(svyrep(numeric(0), numeric(0), R8),
               "svyrep: `y` must be a numeric vector")
  expect_error(svyrep("a", 1, R8), "`y` must be a numeric vector")
  expect_error(svyrep(y8, w8[-1], R8), "`w` must have one weight per value")
  expect_error(svyrep(y8, -w8, R8), "`w` must be at least 0")
  expect_error(svyrep(y8, w8, R8[-1, ]),
               "`rep` has 7 rows and `w` 8 weights")
  expect_error(svyrep(y8, w8, R8[, 1, drop = FALSE]),
               "`rep` must hold two replicates or more")
  expect_error(svyrep(y8, w8, cbind(R8, 0)),
               "replicate 5 of `rep` is 0 throughout")
  expect_error(svyrep(y8, w8, "a"), "`rep` must be a numeric matrix")
  expect_error(svyrep(y8, w8, replace(R8, 2, NA)), "`rep` must be finite")
  expect_error(svyrep(y8 + 1, w8, R8, stat = "prop"), "needs `y` of 0 and 1")
  expect_error(svyrep(y8, w8, R8, stat = "ratio"), "needs `den`")
  expect_error(svyrep(y8, w8, R8, den = w8), "`den` is the denominator")
  expect_error(svyrep(y8, w8, R8, type = "jkn"), "needs `rscales`")
  expect_error(svyrep(y8, w8, R8, type = "other"), "`scale` must be numeric")
  expect_error(svyrep(y8, w8, R8, scale = 2), "belong to `type = \"other\"`")
  expect_error(svyrep(y8, w8, R8, type = "jkn", rscales = 1:3),
               "one factor per replicate, 4")
  expect_error(svyrep(y8, w8, R8, mean = 0.5), "`mean` must be at least 1")
  expect_error(svyrep(y8, w8, R8, type = "fay", fay = 1), "below 1")
  expect_error(svyrep(y8, w8, R8, type = "bca"), "`type` must be one of")
  expect_error(svyrep(y8, w8, R8, ci = "logit"), "`stat = \"prop\"`")
  expect_error(svyrep(y8, w8, R8, by = g8, ref = "z"), "`ref` must be one")
  expect_error(svyrep(y8, w8, R8, by = g8[-1]), "`by` must be labels")
  expect_error(svyrep(y8, w8, R8, df = 0), "`df` must be at least 1")
  expect_error(svyrep(y8, w8, R8, level = 1), "`level`")
  expect_error(svyrep(y8, w8 * (g8 == "a"), R8, by = g8),
               "domain b has no weight")
  expect_error(svyrep(y8, w8, R8, stat = "ratio", den = rep(0, 8)),
               "the sample has no denominator")
  expect_error(svyrep(c(NA_real_, NA), c(1, 1), R8[1:2, ], narm = TRUE),
               "no complete row is left")
})

test_that("mean bootstrap weights need their factor, and the result says", {
  r1 <- svyrep(d$v, d$w, RW, stat = "prop")
  r12 <- svyrep(d$v, d$w, RW, stat = "prop", mean = 12)
  expect_equal(r12$est$se, sqrt(12) * r1$est$se, tolerance = 1e-14)
  expect_match(r1$note, "`mean = 1`: the replicates were read as an ordinary")
  expect_identical(r12$note, character(0))
  expect_output(print(r1), "note: `mean = 1`")
  expect_identical(c(r12$des$mean, r12$des$scale), c(12, 12 / 30))
  expect_equal(svyrep(d$v, d$w, RW, type = "fay", fay = 0.3)$des$scale,
               1 / (30 * 0.49), tolerance = 1e-14)
  expect_identical(svyrep(d$v, d$w, RW, type = "jk1")$note, character(0))
  skip_if_not_installed("survey")
  mk <- function(...) {
    suppressWarnings(survey::svrepdesign(
      data = d, weights = ~w, repweights = RW, combined.weights = TRUE,
      mse = TRUE, ...
    ))
  }
  # Statistics Canada's mean bootstrap of 12: Fay's 0.7113248654
  f <- survey::SE(survey::svymean(~v, mk(type = "Fay", rho = 0.7113248654)))
  expect_equal(r12$est$se, as.numeric(f), tolerance = 1e-9)
  b <- survey::SE(survey::svymean(~v, mk(type = "bootstrap",
                                         scale = 12 / 30)))
  expect_equal(r12$est$se, as.numeric(b), tolerance = 1e-12)
})

test_that("replicate weights in a table of their own are matched by id", {
  id <- sprintf("p%03d", 1:180)
  set.seed(8)
  o <- sample(180)
  tab <- data.frame(RW[o, ], pid = id[o])
  a <- svyrep(d$y, d$w, RW, by = d$region)
  b <- svyrep(d$y, d$w, tab, by = d$region, id = id, key = "pid")
  expect_identical(a, b)
  # the first column by default; rows of other persons are not used
  tab2 <- rbind(data.frame(pid = "zz", RW[1, , drop = FALSE]),
                data.frame(pid = id[o], RW[o, ]))
  expect_identical(svyrep(d$y, d$w, tab2, by = d$region, id = id), a)
  expect_identical(svyrep(d$y, d$w, tab2, id = factor(id))$est,
                   svyrep(d$y, d$w, RW)$est)
  expect_error(svyrep(d$y, d$w, tab2[-(2:4), ], id = id),
               "3 of the identifiers `id` have no row in `rep`: p")
  expect_error(svyrep(d$y, d$w, rbind(tab2, tab2[5, ]), id = id),
               "identifiers of `rep` \\(column pid\\) must not be missing or")
  expect_error(svyrep(d$y, d$w, tab2, id = c(id[-1], id[2])),
               "`id` must be one identifier per value of `y`")
  expect_error(svyrep(d$y, d$w, tab2, id = id, key = "who"),
               "`key` must name the identifier column")
  expect_error(svyrep(d$y, d$w, RW, id = id), "`rep` must be a data frame")
  expect_error(svyrep(d$y, d$w, RW, key = "pid"), "matched by `id`")
})

test_that("the unweighted counts and the release thresholds", {
  p <- svyrep(d$v, d$w, RW, stat = "prop", by = d$region)$est
  expect_identical(p$n, as.integer(tapply(d$v, d$region, sum)))
  expect_identical(p$d, c(60L, 60L, 60L))
  m <- svyrep(d$y, d$w, RW, by = d$region)$est
  expect_identical(m$n, c(60L, 60L, 60L))
  expect_true(all(is.na(m$d)))
  rt <- svyrep(d$y, d$w, RW, stat = "ratio", den = d$x)$est
  expect_identical(c(rt$n, rt$d), c(sum(d$y != 0), 180L))
  # a rule on the denominator, and one on the numerator
  expect_identical(
    svyrep(d$v, d$w, RW, stat = "prop", by = d$region, dmin = 61)$est$qual,
    rep("unacceptable", 3)
  )
  q <- svyrep(d$v, d$w, RW, stat = "prop", by = d$region, nmin = 18,
              cvhi = 99, cvlo = 98)$est
  expect_identical(q$qual, ifelse(q$n < 18, "unacceptable", "acceptable"))
  expect_identical(
    q$qual, svyqual(q$cv, q$n, q$d, cvlo = 98, cvhi = 99, nmin = 18)
  )
  expect_error(svyrep(d$v, d$w, RW, cvlo = 50), "svyrep: `cvlo` must not")
  expect_error(svyrep(d$v, d$w, RW, nmin = -1), "svyrep: `nmin` must be")
})

test_that("ratios of domains, and denominators redone in each replicate", {
  r <- svyrep(d$v, d$w, RW, stat = "prop", by = d$sex)
  pr <- function(w, s) sum(w * d$v * (d$sex == s)) / sum(w * (d$sex == s))
  tr <- apply(RW, 2, pr, "m") / apply(RW, 2, pr, "f")
  t0 <- pr(d$w, "m") / pr(d$w, "f")
  se <- sqrt(sum((tr - t0)^2) / 30)
  expect_equal(r$cmp$ratio, t0, tolerance = 1e-14)
  h <- qt(0.975, 29) * se / t0
  expect_equal(c(r$cmp$rlo, r$cmp$rhi), t0 * exp(c(-h, h)),
               tolerance = 1e-12)
  # item non-response adjusted within each replicate: the replicate
  # weights of the item's respondents are rescaled to the replicate's
  # total, replicate by replicate; a proportion among them is computed
  # whole in each replicate, so its variance is unchanged, while the
  # total carries the adjustment
  it <- d$y
  it[d$block %in% c(2, 9)] <- NA
  k <- !is.na(it)
  adj <- sweep(RW, 2, colSums(RW) / colSums(RW[k, ]), `*`)
  wa <- d$w * sum(d$w) / sum(d$w[k])
  a <- svyrep(as.numeric(it > 2), wa, adj, stat = "prop", narm = TRUE)$est
  b <- svyrep(as.numeric(it > 2), d$w, RW, stat = "prop", narm = TRUE)$est
  expect_equal(c(a$est, a$se), c(b$est, b$se), tolerance = 1e-13)
  ta <- svyrep(as.numeric(it > 2), wa, adj, stat = "total", narm = TRUE)$est
  tb <- colSums(adj[k, ] * (it[k] > 2))
  expect_equal(ta$se, sqrt(sum((tb - ta$est)^2) / 30), tolerance = 1e-13)
  expect_false(isTRUE(all.equal(
    ta$se, svyrep(as.numeric(it > 2), d$w, RW, stat = "total",
                  narm = TRUE)$est$se
  )))
})

test_that("200 replicates of 5,000 rows are quick", {
  set.seed(1)
  n <- 5000
  W <- matrix(runif(n * 200, 0, 2), n)
  y <- rbinom(n, 1, 0.3)
  g <- sample(letters[1:8], n, TRUE)
  tm <- system.time(r <- svyrep(y, rowMeans(W), W, stat = "prop", by = g))
  expect_lt(tm[["elapsed"]], 5)
  expect_identical(nrow(r$est), 8L)
  k <- g == "c"
  tr <- colSums(W[k, ] * y[k]) / colSums(W[k, ])
  expect_equal(r$est$se[3], sqrt(sum((tr - r$est$est[3])^2) / 200),
               tolerance = 1e-12)
})

test_that("the documented formulas, computed literally", {
  rs4 <- c(0.5, 0.5, 0.75, 0.25)
  z8 <- c(3.1, 4.7, 1.2, 8.8, 5.5, 2.4, 9.1, 6.3)
  th <- sum(w8 * z8) / sum(w8)
  tr <- colSums(R8 * z8) / colSums(R8)
  ss <- sum((tr - th)^2)
  f <- function(...) svyrep(z8, w8, R8, ...)$est$se
  # c sum_r s_r (theta_r - theta)^2 for each type
  expect_equal(f(), sqrt(ss / 4), tolerance = 1e-14)
  expect_equal(f(mean = 5), sqrt(5 / 4 * ss), tolerance = 1e-14)
  expect_equal(f(type = "brr"), sqrt(ss / 4), tolerance = 1e-14)
  expect_equal(f(type = "fay", fay = 0.3), sqrt(ss / (4 * 0.7^2)),
               tolerance = 1e-14)
  expect_equal(f(type = "jk1"), sqrt(3 / 4 * ss), tolerance = 1e-14)
  expect_equal(f(type = "jkn", rscales = rs4),
               sqrt(sum(rs4 * (tr - th)^2)), tolerance = 1e-14)
  expect_equal(f(type = "other", scale = 0.7, rscales = rs4),
               sqrt(0.7 * sum(rs4 * (tr - th)^2)), tolerance = 1e-14)
  expect_equal(f(ctr = "mean"), sqrt(sum((tr - mean(tr))^2) / 4),
               tolerance = 1e-14)
  # total and ratio estimators with each replicate
  x8 <- c(2, 3, 1, 4, 2, 5, 3, 2)
  rr <- colSums(R8 * z8) / colSums(R8 * x8)
  r0 <- sum(w8 * z8) / sum(w8 * x8)
  rt <- svyrep(z8, w8, R8, stat = "ratio", den = x8)$est
  expect_equal(c(rt$est, rt$se), c(r0, sqrt(sum((rr - r0)^2) / 4)),
               tolerance = 1e-14)
  # the difference of two domains from its own replicate values
  a <- g8 == "a"
  da <- colSums(R8[a, ] * z8[a]) / colSums(R8[a, ]) -
    colSums(R8[!a, ] * z8[!a]) / colSums(R8[!a, ])
  d0 <- sum(w8[a] * z8[a]) / sum(w8[a]) - sum(w8[!a] * z8[!a]) / sum(w8[!a])
  k <- svyrep(z8, w8, R8, by = g8, ref = "b")$cmp
  expect_equal(c(k$diff, k$se), c(d0, sqrt(sum((da - d0)^2) / 4)),
               tolerance = 1e-14)
  expect_equal(k$p, 2 * pt(-abs(k$stat), 3), tolerance = 1e-14)
  # the quantile: the smallest y whose weighted share reaches q
  fh <- function(t, v) sum(v * (z8 <= t)) / sum(v)
  qh <- function(v, q) {
    min(z8[v > 0 & vapply(z8, fh, 0, v = v) >= q])
  }
  qr <- apply(R8, 2, qh, q = 0.3)
  qe <- svyrep(z8, w8, R8, stat = "quantile", q = 0.3)$est
  expect_identical(qe$est, qh(w8, 0.3))
  expect_equal(qe$se, sqrt(sum((qr - qe$est)^2) / 4), tolerance = 1e-14)
  # the jackknife weights and its variance, from strata and units
  st <- c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2)
  ps <- c(1, 1, 2, 2, 1, 1, 2, 2, 3, 3)
  w <- c(3, 4, 5, 2, 6, 3, 4, 5, 2, 4)
  y <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
  nh <- c(2, 3)
  v <- 0
  for (h in 1:2) {
    for (j in seq_len(nh[h])) {
      wr <- ifelse(st == h & ps == j, 0,
                   ifelse(st == h, w * nh[h] / (nh[h] - 1), w))
      v <- v + (nh[h] - 1) / nh[h] *
        (sum(wr * y) / sum(wr) - sum(w * y) / sum(w))^2
    }
  }
  expect_equal(svyrep(y, w, strata = st, psu = ps)$est$se, sqrt(v),
               tolerance = 1e-14)
})
