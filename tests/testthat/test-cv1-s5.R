# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# The one-line gaps of many sources: refusals, inline branches of prints
# and the options that select them

test_that("learners: rfcls bags, bartfx sigest, sgbst adam1 newx", {
  set.seed(1)
  x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
  y <- factor(ifelse(runif(400) < plogis(-0.06 * x[, 1] + 0.5 * x[, 2]),
                     "fail", "none"))
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(rfcls(x, y, nbag = c(fail = 500, none = 60), ntree = 2, repl = FALSE),
    "which has 110 of positive weight (draws without replacement)")
  e(rfcls(x, y, nbag = c(fail = 5, none = 60), ntree = 2,
          w = as.numeric(y == "none")),
    "asks for 5 rows of class fail, which has 0 of positive weight.")
  xb <- matrix(rnorm(200), 100)
  b <- bartfx(xb, xb[, 1] + rnorm(100), ntree = 5, ndpost = 20, nskip = 5,
              sigest = 1)
  expect_s3_class(b, "bartfx")
  e(bartfx(xb, xb[, 1], ntree = 5, ndpost = 20, nskip = 5, sigest = -1),
    "`sigest`")
  yf <- factor(ifelse(xb[, 1] > 0, "a", "b"))
  s <- sgbst(xb, yf, fam = "adam1", ntree = 3, newx = xb[1:2, ])
  expect_identical(levels(s$pred), c("a", "b"))
  expect_length(s$pred, 2L)
  m <- mlpfit(xb[, 1, drop = FALSE], xb[, 1], size = 1, decay = 0.1,
              newx = xb[1:3, 1, drop = FALSE])
  expect_length(m$pred, 3L)
  e(knnsm(matrix("a", 3, 1), 1:3), "`x` must be a numeric vector or matrix")
})

test_that("refusals of lrcce, lnnidx, kmrec, hwex, hapmp, dtamet", {
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(lrcce(matrix(1, 1, 2, dimnames = list(NULL, c("x", "y"))), "x"),
    "`object` needs two or more units")
  e(lnnidx(cbind(1:3, 1:3), seg = list()),
    "`seg` must be a data frame or a list of vertex matrices")
  e(kmrec(c(1, 2), event = c(1, 1), w = c(2e9, 2e9)),
    "`w` must add up to at most 2147483647")
  e(hwex(data.frame(locus = "A", a1 = NA, a2 = "a"), narm = TRUE),
    "`geno` must have at least one genotype")
  e(hapmp(c(0, 1, 2), c(10, 20)),
    "`x` and `n` must have one length, or length 1")
  e(dtamet(c(46, 23), c(16, 9), c(79, 66), c(32, 11), level = 1),
    "`level` must be one number strictly between 0 and 1")
})

test_that("ewacc() and alfreq() refuse text, take an infinite deviance", {
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(ewacc(c("a", "b"), 0.6, 0.1, 0.7),
    "`x` must be TRUE or FALSE, or 1 or 0, one per witness")
  # the deviance is infinite at the end 1: the root is searched over
  # [0.5, 1] with the infinite values replaced
  dv <- function(t) if (t > 0.9) Inf else (t - 0.5)^2 - 0.01
  expect_equal(.ewend(1, 0.5, dv), 0.6, tolerance = 1e-9)
  prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
  cnt <- data.frame(locus = "L", allele = c("a", "b", "c"), n = 0)
  e(alfreq(prof, cnt), "marker L has no count in `cnt`")
})

test_that("format.cnscwb() counts the rows past twenty", {
  cw <- structure(data.frame(geo = paste0("g", 1:21), group = "A",
                             income = 1, education = 1, housing = 1,
                             labour = 1, cwb = 1),
                  class = c("cnscwb", "data.frame"))
  expect_true("(1 more rows)" %in% format(cw))
})

test_that("ssdup() renames its row column past a clash; dviscr() factors", {
  r <- ssdup(data.frame(.row = 1:3, a = c(1, 1, 2)), "a")
  # the column .row of the data is kept as it is
  expect_identical(r$.row, 1:2)
  expect_identical(nrow(r), 2L)
  freq <- data.frame(locus = rep(c("L", "M"), each = 3),
                     allele = c("a", "b", "c", "x", "y", "z"),
                     freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
  rem <- data.frame(id = rep(c("R1", "R2"), each = 2), locus = c("L", "M"),
                    a1 = c("a", "x", "b", "z"), a2 = c("b", "y", "c", "z"))
  refs <- data.frame(id = rep(c("F1", "F2"), each = 2),
                     locus = c("L", "M"), a1 = c("a", "x", "c", "y"),
                     a2 = c("c", "x", "c", "z"))
  expect_identical(dviscr(rem, refs, freq, factor("sibling")),
                   dviscr(rem, refs, freq, "sibling"))
})

test_that("folds without x; ctabx, crstn and fbloop print options", {
  f <- .dmlfold(NULL, 1:10, 1)
  expect_length(f, 10L)
  expect_setequal(f, 1:5)
  r <- ctabx(c("a", "a", "b", "b", "a"), c("x", "y", "y", "y", "x"),
             correct = TRUE)
  expect_output(print(r), "(continuity corrected)", fixed = TRUE)
  r <- crstn(c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0), a = 0.2, b = 0.1,
             type = "tsb")
  expect_output(print(r), "b = 0.1", fixed = TRUE)
  b <- fbloop(c(north = 0.1, south = 0.1), days = 20, nrep = 5, seed = 1,
              fix = TRUE)
  expect_output(print(b), "inverse-probability update", fixed = TRUE)
})

test_that("cnsamp() cannot reach a threshold near 1", {
  # P(rate > 1 - 1e-12 | m of m) stays below 0.95 up to m = 2^31 - 1
  expect_true(is.na(cnsamp(0, 0, thr = 1 - 1e-12)$nreq))
})

test_that("print.xfrvrf() for a code book that agrees and one that not", {
  imp <- structure(c(1, 2, 2, 1, 1), labels = c(No = 1, Yes = 2))
  ok <- xfrvrf(imp, c(No = 3, Yes = 2),
               codebook = c("1" = "No", "2" = "Yes"))
  expect_output(print(ok), "code book: agrees", fixed = TRUE)
  no <- xfrvrf(imp, c(No = 3, Yes = 2),
               codebook = c("1" = "Yes", "2" = "No"), strict = FALSE)
  expect_false(no$ok)
  expect_output(print(no), "code book: disagrees", fixed = TRUE)
})

test_that("blproj() takes logical columns as 0/1", {
  set.seed(2)
  n <- 500
  x <- matrix(rnorm(n * 2), n, dimnames = list(NULL, c("age", "prior")))
  d <- rbinom(n, 1, 0.5)
  y <- x[, 2] + d + rnorm(n)
  expect_identical(blproj(x > 0, y, d, m1 = 1, m0 = 0, ps = 0.5)$coef,
                   blproj((x > 0) + 0, y, d, m1 = 1, m0 = 0, ps = 0.5)$coef)
})

test_that("exprspplr() names an estimator that gives no method", {
  set.seed(1)
  d <- data.frame(x1 = rnorm(200), x2 = rnorm(200))
  d$exposure <- 20 + 2 * d$x1 + rnorm(200)
  d$asthma <- 5 + 0.3 * d$exposure + d$x2 + rnorm(200)
  ols <- function(data, outcome, treatment, covariates) {
    f <- stats::reformulate(c(treatment, covariates), outcome)
    cf <- summary(stats::lm(f, data = data))$coefficients
    list(ate = cf[treatment, 1], se = cf[treatment, 2])
  }
  r <- exprspplr(d, "asthma", "exposure", c("x1", "x2"), nboot = 12,
                 estr = ols)
  expect_identical(r$method, "exposure-response + percentile bootstrap")
})

test_that("plots: ppmlcf control function, kdsurf2 intensity surfaces", {
  set.seed(62)
  n <- 240
  d <- data.frame(city = rep(1:80, 3), yr = rep(1:3, each = 80))
  u <- rnorm(80)[d$city]
  d$dist <- runif(80, 0, 5)[d$city]
  d$lead <- 1.5 - 0.3 * d$dist + 0.5 * u + rnorm(n, 0, 0.3)
  d$hom <- rpois(n, exp(1 + 0.4 * d$lead + 0.3 * u))
  r <- ppmlcf(d, "hom", "lead", "dist", fe = "yr", clus = "city",
              se = "naive")
  expect_identical(r$how, "cf")
  set.seed(1)
  pop <- cbind(runif(300), runif(300))
  inc <- pop[runif(300) < pop[, 1], ]
  k <- kdsurf2(inc, x2 = pop, h = 0.15, nx = 20, op = "diff",
               win = c(0, 1, 0, 1))
  expect_false(isTRUE(k$rel))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_named(plot(r), c("coef", "first"))
  expect_no_error(plot(k))
})

test_that("ctrhon() passes over a column with no split", {
  set.seed(1)
  n <- 400
  x <- cbind(runif(n), 0.5, runif(n))
  d <- rbinom(n, 1, 0.5)
  y <- x[, 1] + d * (x[, 3] > 0.5) + rnorm(n, sd = 0.5)
  f <- ctrhon(x, y, d, m1 = 0, m0 = 0, ps = 0.5, depth = 2, minnode = 50)
  expect_s3_class(f, "ctrhon")
  expect_false(2 %in% (f$mdl$var + 1L))
})

test_that("the seed is drawn when there is none; invalid text refused", {
  ge <- globalenv()
  had <- exists(".Random.seed", envir = ge, inherits = FALSE)
  if (had) s <- get(".Random.seed", envir = ge)
  # the generator state as it was: drawn here, removed again
  on.exit(if (had) {
    assign(".Random.seed", s, envir = ge)
  } else if (exists(".Random.seed", envir = ge, inherits = FALSE)) {
    rm(".Random.seed", envir = ge)
  })
  if (had) rm(".Random.seed", envir = ge)
  .cbrs()
  expect_true(exists(".Random.seed", envir = ge, inherits = FALSE))
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]))
  expect_error(.cktxt("\xff", "x", "f"),
               "`x` holds text that is not valid UTF-8", fixed = TRUE)
})

test_that("advdif2d() refuses an amount of work that is not finite", {
  expect_error(advdif2d(matrix(0, 3, 3), 1e10, 0, 0, 0, 1, 1, 1, 1e299),
               "the amount of work is not finite", fixed = TRUE)
})
