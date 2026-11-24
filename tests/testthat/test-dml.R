# Cross-fitted estimators against DoubleML, AIPW, tmle, DRDID and
# rmoriebricklayer, with reference values from dev/ref-dml.R; the
# closed forms and the simulations are in src/t_dml.cpp.
ref <- readRDS(test_path("ref-dml.rds"))
x <- ref$x

# crimlab from the reference's own predictions: estimates and standard
# errors to 1e-10; then from its own least-squares and logistic learners:
# the same predictions to 1e-8, the same estimates to 1e-7
# (DoubleML leaves g1 unfitted for the ATTE, which does not read it: NA
# there, 0 here)
both <- function(r, ...) {
  pr <- r$pred
  na <- !is.finite(pr)
  pr[na] <- 0
  a <- dmlx(..., x = x, pred = pr)
  expect_equal(a$coef, r$coef, tolerance = 1e-10)
  expect_equal(a$se, r$se, tolerance = 1e-10)
  b <- dmlx(..., x = x, lrn = "glm")
  expect_lt(max(abs(b$pred - r$pred)[!na]), 1e-8)
  # DoubleML's logistic learner is glm() at its default deviance tolerance
  expect_equal(b$coef, r$coef, tolerance = 1e-7)
  expect_equal(b$se, r$se, tolerance = 1e-7)
  invisible(b)
}

test_that("dmlx agrees with DoubleML", {
  both(ref$plr, y = ref$yc, d = ref$dc, model = "plr", fold = ref$fold)
  both(ref$plriv, y = ref$yc, d = ref$dc, model = "plr", fold = ref$fold,
       score = "iv")
  both(ref$plr3, y = ref$yc, d = ref$dc, model = "plr", fold = ref$folds3)
  both(ref$pliv, y = ref$yiv, d = ref$dc, z = ref$zc, model = "pliv",
       fold = ref$fold)
  both(ref$irm, y = ref$y, d = ref$d, model = "irm", fold = ref$fold)
  both(ref$atte, y = ref$y, d = ref$d, model = "irm", fold = ref$fold,
       score = "atte")
  both(ref$iivm, y = ref$yz, d = ref$dz, z = ref$z, model = "iivm",
       fold = ref$fold)
  ys <- ifelse(ref$s == 1, ref$y, NA)
  both(ref$ssm, y = ys, d = ref$d, s = ref$s, model = "ssm",
       fold = ref$fold)
  # one-way clusters, DoubleML's own cluster folds
  c1 <- dmlx(ref$yc, ref$dc, x, "plr", ref$clu$fold, clu = ref$clu$cl,
             pred = ref$clu$pred)
  expect_equal(c1$coef, ref$clu$coef, tolerance = 1e-10)
  expect_equal(c1$se, ref$clu$se, tolerance = 1e-10)
  # two-way clusters, DoubleML's folds of each kind
  tw <- dmlx(ref$yc, ref$dc, x, "plr", ref$two$fold, clu = ref$two$cl,
             pred = ref$two$pred)
  expect_equal(tw$coef, ref$two$coef, tolerance = 1e-10)
  expect_equal(tw$se, ref$two$se, tolerance = 1e-10)
  tg <- dmlx(ref$yc, ref$dc, x, "plr", ref$two$fold, clu = ref$two$cl,
             lrn = "glm")
  expect_lt(max(abs(tg$pred[, , 1] - ref$two$pred)), 1e-8)
  expect_equal(tg$coef, ref$two$coef, tolerance = 1e-8)
})

test_that("dmlx agrees with AIPW, tmle and DRDID on the same nuisances", {
  pr <- ref$irm$pred[, , 1]
  a <- dmlx(ref$y, ref$d, x, "aipw", ref$fold, pred = pr)
  expect_equal(a$coef, ref$aipw$coef, tolerance = 1e-10)
  expect_equal(a$se, ref$aipw$se, tolerance = 1e-10)
  # tmle solves its fluctuation with glm(), to glm's deviance tolerance
  tm <- dmlx(ref$y, ref$d, x, "tmle", ref$fold, pred = pr)
  expect_equal(tm$coef, ref$tmle$coef, tolerance = 1e-7)
  expect_equal(tm$se, ref$tmle$se, tolerance = 1e-7)
  di <- dmlx(ref$did$dy, ref$d, x, "did", ref$fold, pred = ref$did$pred,
             trim = 1e-12)
  expect_equal(di$coef, ref$did$coef, tolerance = 1e-10)
})

test_that("dmlx agrees with rmoriebricklayer where the definitions meet", {
  pp <- ref$plr$pred[, , 1]
  expect_equal(dmlx(ref$yc, ref$dc, x, "plr", ref$fold, pred = pp)$coef,
               ref$blplr, tolerance = 1e-10)
  pr <- ref$irm$pred[, , 1]
  a <- dmlx(ref$y, ref$d, x, "irm", ref$fold, pred = pr, trim = 0.01)
  expect_equal(a$coef, ref$blATE$coef, tolerance = 1e-10)
  expect_equal(a$se, ref$blATE$se, tolerance = 1e-10)
  k <- ref$keep
  b <- dmlx(ref$y[k], ref$d[k], x[k, ], "irm", ref$sfold, score = "atte",
            pred = pr[k, ], trim = 0.01)
  expect_equal(b$coef, ref$blATT$coef, tolerance = 1e-10)
  expect_equal(b$se, ref$blATT$se, tolerance = 1e-10)
})

test_that("dmlx learns with the elastic net and repeats the folds", {
  r <- dmlx(ref$yc, ref$dc, x, "plr", ref$folds3, nlam = 20, nfin = 3)
  expect_identical(dim(r$pred), c(600L, 2L, 3L))
  expect_identical(dimnames(r$pred)[[2]], c("l", "m"))
  expect_named(r$reps, c("coef", "se"))
  expect_lt(abs(r$coef - 0.5), 4 * r$se)
  expect_identical(r$coef, median(r$reps$coef))
  # the same seed, the same inner folds and the same result
  expect_identical(dmlx(ref$yc, ref$dc, x, "plr", ref$folds3, nlam = 20,
                        nfin = 3), r)
  e <- dmlx(ref$y, ref$d, x, "didcs", ref$fold, t = ref$s, lrn = "ridge",
            lrnd = "enet", nlam = 10, nfin = 2)
  expect_identical(dimnames(e$pred)[[2]],
                   c("g00", "g01", "g10", "g11", "m"))
  expect_true(is.finite(e$coef))
  expect_gt(e$se, 0)
  ex <- dmlx(ref$y, ref$d, x, "did", ref$fold, score = "exp", lrn = "glm")
  expect_identical(dimnames(ex$pred)[[2]], c("g0", "g1"))
  ec <- dmlx(ref$y, ref$d, x, "didcs", ref$fold, t = ref$s, score = "exp",
             lrn = "glm")
  expect_identical(dimnames(ec$pred)[[2]], c("g00", "g01", "g10", "g11"))
  hf <- dmlx(ref$y, ref$d, x, "irm", ref$fold, lrn = "forest", ntree = 50,
             hon = TRUE)
  expect_lt(abs(hf$coef - 1), 4 * hf$se)
  fr <- dmlx(ref$y, ref$d, x, "irm", ref$fold, lrn = "forest", ntree = 50,
             mtry = 9)
  expect_lt(abs(fr$coef - 1), 4 * fr$se)
})

test_that("dmlx stops on bad input, naming the argument", {
  y <- ref$yc
  d <- ref$dc
  f <- ref$fold
  errs("dmlx", list(
    list("`model` must be one of", y, d, x, "xyz", f),
    list("`x` must be a numeric matrix", y, d, y, "plr", f),
    list("four rows", y[1:3], d[1:3], x[1:3, ], "plr", f[1:3]),
    list("`y` must have length", y[-1], d, x, "plr", f),
    list("`d` must be 0 or 1", y, d, x, "irm", f),
    list("`z` must be finite", y, d, x, "pliv", f),
    list("`z` must be 0 or 1", ref$yz, ref$dz, x, "iivm", f, z = d),
    list("`s` must be 0 or 1", y, ref$d, x, "ssm", f, s = d),
    list("`y` must be numbers", "a", ref$d, x, "ssm", f, s = ref$s),
    list("`y` must be finite where", NA * y, ref$d, x, "ssm", f, s = ref$s),
    list("`t` must be 0 or 1", y, ref$d, x, "didcs", f, t = d),
    list("`score` must be one of", y, d, x, "plr", f, score = "ate"),
    list("`score` must be one of", y, ref$d, x, "irm", f, score = "po"),
    list("`score` must be one of", y, ref$d, x, "did", f, score = "ate"),
    list("`score` must be NULL", y, ref$d, x, "aipw", f, score = "ate"),
    list("one row per row", y, d, x, "plr", f[-1]),
    list("`fold` must be finite", y, d, x, "plr", as.character(f)),
    list("same folds in every column", y, d, x, "plr",
         cbind(f, rep(1:2, 300))),
    list("`clu` is for models", y, ref$d, x, "irm", f, clu = f),
    list("constant within each cluster", y, d, x, "plr", f,
         clu = rep(1:2, 300)),
    list("two-way `clu` needs", y, d, x, "plr", f, clu = ref$two$cl),
    list("constant within each cluster", y, d, x, "plr",
         cbind(ref$two$fold[, 1], rep(1:3, 200)), clu = ref$two$cl),
    list("`alpha`", y, d, x, "plr", f, alpha = 2),
    list("`nlam`", y, d, x, "plr", f, nlam = 0),
    list("`nfin`", y, d, x, "plr", f, nfin = 1),
    list("`tol`", y, d, x, "plr", f, tol = 0),
    list("`scr`", y, d, x, "plr", f, scr = NA),
    list("`hon`", y, d, x, "plr", f, hon = "yes"),
    list("`seed`", y, d, x, "plr", f, seed = -1),
    list("`lrn` must be one of", y, d, x, "plr", f, lrn = "tree"),
    list("`ntree`", y, d, x, "plr", f, lrn = "forest", ntree = 0),
    list("`mtry`", y, d, x, "plr", f, lrn = "forest", mtry = 0),
    list("`lrnd` must be one of", y, d, x, "plr", f, lrnd = 1),
    list("`trim` must be at least 0", y, ref$d, x, "irm", f, trim = -1),
    list("`trim` must be below 0.5", y, ref$d, x, "irm", f, trim = 0.5),
    list("`pred` must be an array", y, d, x, "plr", f,
         pred = matrix(0, 600, 3)),
    list("`pred` must be an array", y, d, x, "plr", f, pred = 1:3),
    list("`pred` must be an array", y, d, x, "plr", f,
         pred = array(0, c(600, 2, 2))),
    list("`pred` must be finite", y, d, x, "plr", f,
         pred = matrix(NA_real_, 600, 2)),
    list("no estimate", y, d, x, "plr", f, pred = cbind(0, d))
  ))
})

test_that("dmlx() refuses a path longer than its bound", {
  expect_error(dmlx(ref$yc, ref$dc, x, "plr", ref$clu$fold, nlam = 1e9),
               "dmlx: `nlam` must be at most 67108864.", fixed = TRUE)
})

test_that("dmlx() refuses more inner folds than rows", {
  expect_error(dmlx(ref$yc, ref$dc, x, "plr", ref$clu$fold, nfin = 1e9),
               sprintf("dmlx: `nfin` must be at most the %d rows of `x`.",
                       nrow(x)), fixed = TRUE)
})

# fold = NULL and x = NULL with the nuisances given; the arm means
armdat <- function(n = 300) {
  set.seed(11)
  w <- rnorm(n)
  d <- rbinom(n, 1, plogis(0.5 * w))
  y <- 1 + d + w + rnorm(n)
  list(y = y, d = d, pr = cbind(g0 = 0.9 * w + 1.1, g1 = 2 + 1.1 * w,
                                m = plogis(0.4 * w)))
}

test_that("dmlx() takes the nuisances without folds or covariates", {
  a <- armdat()
  m <- pmin(pmax(a$pr[, 3], 0.025), 0.975)
  p1 <- a$pr[, 2] + a$d * (a$y - a$pr[, 2]) / m
  p0 <- a$pr[, 1] + (1 - a$d) * (a$y - a$pr[, 1]) / (1 - m)
  n <- length(a$y)
  r <- dmlx(a$y, a$d, model = "aipw", pred = a$pr, arm = TRUE)
  expect_equal(r$coef, mean(p1 - p0), tolerance = 1e-12)
  expect_equal(r$se, sd(p1 - p0) / sqrt(n), tolerance = 1e-12)
  expect_identical(r$arm$term, c("mu1", "mu0"))
  expect_equal(r$arm$est, c(mean(p1), mean(p0)), tolerance = 1e-12)
  expect_equal(r$arm$se, c(sd(p1), sd(p0)) / sqrt(n), tolerance = 1e-12)
  # x given or not: the same numbers, x is not read
  xm <- matrix(rnorm(2 * n), n)
  b <- dmlx(a$y, a$d, xm, "aipw", pred = a$pr, arm = TRUE)
  expect_identical(b, r)
  # the default result has no arm means
  expect_named(dmlx(a$y, a$d, model = "aipw", pred = a$pr),
               c("coef", "se", "reps", "psia", "psib", "pred"))
})

test_that("dmlx() arm means of the IRM scores follow DoubleML's rule", {
  a <- armdat()
  n <- length(a$y)
  m <- pmin(pmax(a$pr[, 3], 1e-12), 1 - 1e-12)
  r <- dmlx(a$y, a$d, model = "irm", pred = a$pr, arm = TRUE)
  p1 <- a$pr[, 2] + a$d * (a$y - a$pr[, 2]) / m
  p0 <- a$pr[, 1] + (1 - a$d) * (a$y - a$pr[, 1]) / (1 - m)
  expect_equal(r$arm$est, c(mean(p1), mean(p0)), tolerance = 1e-12)
  expect_equal(r$arm$se, sqrt(c(mean((p1 - mean(p1))^2),
                                mean((p0 - mean(p0))^2)) / n),
               tolerance = 1e-12)
  # on the treated with one fold: the overall treated share
  t <- dmlx(a$y, a$d, model = "irm", score = "atte", pred = a$pr,
            arm = TRUE)
  r0 <- a$y - a$pr[, 1]
  b0 <- a$d * a$pr[, 1] + m * (1 - a$d) * r0 / (1 - m)
  expect_equal(t$coef, sum(a$d * r0 - m * (1 - a$d) * r0 / (1 - m)) /
                 sum(a$d), tolerance = 1e-12)
  expect_equal(t$arm$est, c(mean(a$y[a$d == 1]), sum(b0) / sum(a$d)),
               tolerance = 1e-12)
  expect_equal(t$arm$est[[1]] - t$arm$est[[2]], t$coef, tolerance = 1e-12)
  # TMLE: the plug-in means, their difference the estimate
  s <- dmlx(a$y, a$d, model = "tmle", pred = a$pr, arm = TRUE)
  expect_equal(s$arm$est[[1]] - s$arm$est[[2]], s$coef, tolerance = 1e-12)
  expect_true(all(s$arm$se > 0))
})

test_that("dmlx() arm means equal aipwx() on the same nuisances", {
  skip_if_not(exists("aipwx", envir = asNamespace("crimlab")),
              "aipwx() is not in this build")
  a <- armdat()
  r <- dmlx(a$y, a$d, model = "aipw", pred = a$pr, arm = TRUE)
  b <- aipwx(a$y, a$d, ps = a$pr[, 3], m1 = a$pr[, 2], m0 = a$pr[, 1])$tab
  expect_equal(b$est, c(r$arm$est, r$coef), tolerance = 1e-12)
  expect_equal(b$se, c(r$arm$se, r$se), tolerance = 1e-12)
})

test_that("dmlx() refuses arm means and missing folds where they are not", {
  a <- armdat()
  pr <- a$pr
  expect_error(dmlx(a$y, a$d, model = "plr", pred = pr[, 1:2], arm = TRUE),
               "dmlx: `arm` is for models \"irm\", \"aipw\" and \"tmle\".",
               fixed = TRUE)
  f <- rep(1:3, 100)
  expect_error(dmlx(a$y, a$d, model = "aipw", fold = cbind(f, rev(f)),
                    pred = array(pr, c(300, 3, 2)), arm = TRUE),
               "dmlx: `arm` needs one column of `fold`.", fixed = TRUE)
  expect_error(dmlx(a$y, a$d, model = "aipw", pred = pr, arm = NA), "`arm`")
  # without fold or pred: five folds dealt from seed
  set.seed(5)
  xx <- matrix(rnorm(600), 300)
  f5 <- crimlab:::.dmlfold(xx, a$y, 1)
  expect_identical(sort(unique(f5)), 1:5)
  expect_identical(as.vector(table(f5)), rep(60L, 5))
  expect_false(identical(f5, crimlab:::.dmlfold(xx, a$y, 2)))
  expect_identical(dmlx(a$y, a$d, xx, "aipw", lrn = "glm", lrnd = "glm"),
                   dmlx(a$y, a$d, xx, "aipw", f5, lrn = "glm",
                        lrnd = "glm"))
  i4 <- c(which(a$d == 1)[1:2], which(a$d == 0)[1:2])
  expect_error(dmlx(a$y[i4], a$d[i4], xx[i4, ], "aipw"),
               "dmlx: `fold` must be a vector, got NULL.", fixed = TRUE)
  expect_error(dmlx(a$y, a$d, model = "aipw", fold = f),
               "dmlx: `x` must be a numeric matrix", fixed = TRUE)
  expect_error(dmlx(1:3, c(0, 1, 0), model = "aipw", pred = pr[1:3, ]),
               "dmlx: `y` must have at least four values.", fixed = TRUE)
  expect_error(dmlx(a$y, a$d, model = "irm", pred = cbind(0, 0, a$d),
                    arm = TRUE, trim = 0), "dmlx: no ")
})

test_that("dmlx(arm = TRUE) returns the n x 2 doubly robust scores", {
  a <- armdat()
  n <- length(a$y)
  # AIPW: the propensity clipped to [0.025, 0.975], from the definition
  m <- pmin(pmax(a$pr[, 3], 0.025), 0.975)
  g1 <- a$pr[, 2] + a$d * (a$y - a$pr[, 2]) / m
  g0 <- a$pr[, 1] + (1 - a$d) * (a$y - a$pr[, 1]) / (1 - m)
  r <- dmlx(a$y, a$d, model = "aipw", pred = a$pr, arm = TRUE)
  expect_identical(dim(r$score), c(n, 2L))
  expect_identical(colnames(r$score), c("g0", "g1"))
  expect_equal(unname(r$score), unname(cbind(g0, g1)), tolerance = 1e-14)
  expect_equal(colMeans(r$score), c(g0 = r$arm$est[2], g1 = r$arm$est[1]),
               tolerance = 1e-12)
  expect_equal(mean(r$score[, 2] - r$score[, 1]), r$coef, tolerance = 1e-12)
  # IRM: DoubleML's clipping, 1e-12; a trim given is the one applied
  m <- pmin(pmax(a$pr[, 3], 0.2), 0.8)
  s <- dmlx(a$y, a$d, model = "irm", pred = a$pr, arm = TRUE, trim = 0.2)
  expect_equal(unname(s$score[, 2]),
               a$pr[, 2] + a$d * (a$y - a$pr[, 2]) / m, tolerance = 1e-14)
  expect_equal(unname(s$score[, 1]),
               a$pr[, 1] + (1 - a$d) * (a$y - a$pr[, 1]) / (1 - m),
               tolerance = 1e-14)
  # TMLE: each column's mean the plug-in arm mean (at the convergence of
  # the fluctuation) and its sd over sqrt(n) the arm's standard error
  t <- dmlx(a$y, a$d, model = "tmle", pred = a$pr, arm = TRUE)
  expect_equal(unname(colMeans(t$score)), t$arm$est[2:1], tolerance = 1e-9)
  expect_equal(unname(apply(t$score, 2, sd)) / sqrt(n), t$arm$se[2:1],
               tolerance = 1e-12)
  # on the treated there are no per-row arm scores
  e <- dmlx(a$y, a$d, model = "irm", score = "atte", pred = a$pr,
            arm = TRUE)
  expect_true("score" %in% names(e))
  expect_null(e$score)
})

test_that("the policy and heterogeneity functions take dmlx() itself", {
  a <- armdat()
  n <- length(a$y)
  r <- dmlx(a$y, a$d, model = "aipw", pred = a$pr, arm = TRUE)
  set.seed(3)
  pol <- runif(n) > 0.5
  pri <- runif(n)
  x <- cbind(w = rnorm(n))
  tau <- rnorm(n)
  fold <- rep(1:5, length.out = n)
  s <- r$score
  expect_identical(polval(pol = pol, score = r), polval(pol = pol, score = s))
  expect_identical(ratetc(pri, score = r, nboot = 20),
                   ratetc(pri, score = s, nboot = 20))
  expect_identical(cateq(tau, fold, score = r, nrep = 50),
                   cateq(tau, fold, score = s, nrep = 50))
  expect_identical(catcal(tau = tau, score = r), catcal(tau = tau, score = s))
  expect_identical(blproj(x, score = r), blproj(x, score = s))
  expect_identical(poltr(x, score = r), poltr(x, score = s))
  expect_identical(cstcrv(pri, score = r, nboot = 20),
                   cstcrv(pri, score = s, nboot = 20))
  # the value of treating everyone is mean(g1), from the definition
  v <- polval(pol = rep(1, n), score = r)$est
  expect_equal(v$est[1], mean(s[, 2]), tolerance = 1e-12)
  # a result without scores is refused in words
  m <- "`score` from dmlx() must come from `arm = TRUE`"
  expect_error(polval(pol = pol, score = dmlx(a$y, a$d, model = "aipw",
                                              pred = a$pr)), m, fixed = TRUE)
  expect_error(blproj(x, score = dmlx(a$y, a$d, model = "irm",
                                      score = "atte", pred = a$pr,
                                      arm = TRUE)), m, fixed = TRUE)
})
