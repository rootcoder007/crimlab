# Branches moved into internal helpers when long or complex functions were
# split: each refusal and path below is pinned so the split changes nothing.

test_that("abcbf refusals moved into its helpers", {
  f <- function(n) rnorm(n)
  e <- function(m, ...) expect_error(abcbf(...), m, fixed = TRUE)
  e("abcbf: `dist` must be NULL or a function.", 0, f, f, dist = 1)
  e(paste("abcbf: `sim1(n)` must return n finite summaries, a matrix of n",
          "rows and 1 columns."), 0, f, function(n) matrix(0, n, 2),
    seed = 1)
  e("abcbf: `dist` must return one finite distance, at least 0, per row.",
    0, f, f, dist = function(o, x) rep("a", nrow(x)), seed = 1)
  e("abcbf: `q` must be one number strictly between 0 and 1.", 0, f, f,
    q = 0)
})

test_that("abcbf with a tolerance ignores q", {
  s0 <- function(n) rep(0, n)
  s1 <- function(n) rep(1, n)
  r <- abcbf(0.2, s0, s1, n = 10, tol = 0.5, q = 7, seed = 1)
  expect_identical(r$tol, 0.5)
  expect_identical(r$acc[["h1"]], 0L)
  expect_identical(r$acc[["h0"]], r$n[["h0"]])
  expect_identical(sum(r$n), 10L)
})

test_that("cfair refusals and a character group, moved into helpers", {
  cd <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
  b <- c("(const)" = -2, x = 1)
  e <- function(m, ...) expect_error(cfair(...), m, fixed = TRUE)
  e("cfair: `data` must be a data frame with at least one row.",
    cd[0, ], list(x = "g"), "g", b)
  e("cfair: `dag` must be a named list of parent names.", cd, list("g"),
    "g", b)
  e("cfair: `f` must be a function or named numeric coefficients.", cd,
    list(x = "g"), "g", "x")
  cx <- cd
  cx$x <- as.character(cx$x)
  e("cfair: column `x` must be numeric.", cx, list(x = "g"), "g", b)
  cg <- cd
  cg$g <- as.character(cg$g)
  r <- cfair(cd, list(x = "g"), "g", b, link = "logit")
  s <- cfair(cg, list(x = "g"), "g", b, link = "logit")
  expect_identical(s$rows$diff, r$rows$diff)
  expect_identical(s$cfdata$g, c("1", "1", "1", "0", "0", "0"))
})

test_that("rfprd refusals of a kept forest, moved into helpers", {
  set.seed(7)
  x <- matrix(round(rnorm(240), 3), 80)
  y <- x[, 1] + 2 * (x[, 3] > 0) + rnorm(80, sd = 0.3)
  m <- rfor(x, y, ntree = 3, keep = TRUE)$mdl
  e <- function(b, msg) expect_error(rfprd(b, x), msg, fixed = TRUE)
  b <- m
  b$kind <- "tree"
  e(b, "rfprd: `mdl$kind` must be \"rfor\" or \"rfcls\".")
  b <- m
  b$off[length(b$off)] <- b$off[length(b$off)] + 1L
  e(b, "rfprd: `mdl$off` must start at 0 and end at the number of nodes")
  b <- m
  b$cut <- b$cut[-1L]
  e(b, "rfprd: `mdl$cut` must be")
  b <- m
  b$val <- b$val[-1L]
  e(b, "rfprd: `mdl$val` must be")
  xd <- data.frame(a = x[, 1], f = factor(rep(c("u", "v", "w", "z"), 20)))
  yc <- factor(ifelse(x[, 1] + (xd$f == "v") > 0, "hi", "lo"))
  k <- rfcls(xd, yc, ntree = 3, keep = TRUE, seed = 2)$mdl
  ec <- function(b, msg) expect_error(rfprd(b, xd), msg, fixed = TRUE)
  b <- k
  b$lev <- character(0)
  ec(b, "rfprd: `mdl$lev` must name at least one class.")
  b <- k
  b$xlev <- "u"
  ec(b, "rfprd: `mdl$xlev` must hold the levels of each of the 2 columns.")
  b <- k
  b$xlev[[2L]] <- b$xlev[[2L]][-1L]
  ec(b, "rfprd: `mdl$xlev` must hold `mdl$ncat` levels for column 2.")
  b <- k
  b$lc <- b$lc[-1L]
  ec(b, "rfprd: `mdl$cat` and `mdl$lc` must have one value per node.")
  b <- k
  s <- which(b$var >= 0L & b$cat >= 0L)[1L]
  expect_false(is.na(s))
  b$cs <- b$cs[seq_len(b$cat[s] + 1L)]
  ec(b, sprintf("rfprd: `mdl`: node %d has a category split outside", s - 1L))
})

test_that("cstcut bootstrap replicates without a usable cut are NaN", {
  s <- c(0.1, 0.4, 0.35, 0.8, 0.6, 0.2)
  y <- c(0, 0, 1, 1, 1, 0)
  r <- cstcut(s, y, ratio = 1, nboot = 50, seed = 1)
  expect_output(print(r))
  expect_identical(r$cutlo, 0.35)
  expect_identical(r$cuthi, 0.35)
  expect_identical(r$nboot, 50L)
  expect_identical(dim(r$lo), c(1L, 9L))
})

test_that("optbs: a perf that returns no numbers in a resample fails it", {
  d <- data.frame(x = 1:20, y = (1:20) %% 3)
  f <- function(z) mean(z$y)
  p <- function(m, z) if (identical(z, d)) c(a = m) else TRUE
  expect_error(optbs(f, p, d, nboot = 5, seed = 1),
               "optbs: `fit` or `perf` failed in every resample.",
               fixed = TRUE)
})

test_that("dbsrch with prior and delta, as the formulas", {
  m <- 1e-6
  a <- 1e-4
  d <- 0.01
  r <- dbsrch(m, 1000, prior = a, delta = d)
  expect_equal(r[["post"]], 1 / (1 + (1 - d) * m / a), tolerance = 1e-14)
  expect_equal(r[["lrs"]], (1 - a) / ((1 - d) * m), tolerance = 1e-14)
  expect_equal(r[["lrd"]], a / (d * m), tolerance = 1e-14)
  expect_equal(r[["fac"]], (a / (1 - a)) / (d / (1 - d)), tolerance = 1e-14)
  expect_error(dbsrch(m, 1000, pop = 1e6, prior = a, delta = d),
               "dbsrch: give `pop`, or `prior` and `delta`, not both.",
               fixed = TRUE)
  expect_error(dbsrch(m, 1000, prior = 0.5, delta = 0.1),
               "0 < `prior` <= `delta` < 1", fixed = TRUE)
})

test_that("lftab refusals and a kept forest through lrprd with a type", {
  expect_error(lftab(c(0, 1, 2)),
               "lftab: give `events` or `q`, one of the two.", fixed = TRUE)
  expect_error(lftab(c("0-4", "xx"), events = 1:2),
               "lftab: these bands cannot be read: xx.", fixed = TRUE)
  expect_error(lftab(1, events = 1),
               "lftab: `breaks` must be at least two band edges.",
               fixed = TRUE)
  set.seed(7)
  x <- matrix(rnorm(60), 20)
  f <- rfor(x, x[, 1], ntree = 3, keep = TRUE)
  expect_identical(lrprd(f, x[1:2, ], "vote"), rfprd(f, x[1:2, ], "vote"))
})
