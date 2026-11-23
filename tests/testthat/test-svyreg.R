# svyreg(): the worked example; the three families, the finite
# population correction, the jackknife and bootstrap replicates and a
# sample without a design against stored values of survey 4.5
# (dev/ref-svyr.R) and survey::svyglm() when installed; Wald tests;
# missing values, zero weights, separation and the refusals.

s <- data.frame(
  st = rep(1:2, each = 6), psu = rep(1:6, each = 2),
  w = c(2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6), x = rep(1:6, 2),
  y = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
  z = c(2.1, 2.9, 4.2, 4.8, 6.1, 7.2, 1.8, 3.5, 3.9, 5.5, 6.0, 6.6)
)
d <- svrdata()
RW <- svrboot(d)
cs <- function(r) c(r$coef$est, r$coef$se)

test_that("the worked example is reproduced", {
  r <- svyreg(s$z, s["x"], s$w, s$st, s$psu)
  expect_equal(cs(r), c(1.119685, 0.972205, 0.108771, 0.049064),
               tolerance = 1e-5)
  expect_identical(r$df, 4)
  expect_identical(r$coef$term, c("(Intercept)", "x"))
  # the linear fit is weighted least squares
  expect_equal(r$coef$est, unname(coef(lm(z ~ x, s, weights = w))),
               tolerance = 1e-12)
  expect_equal(r$coef$hi, r$coef$est + qt(0.975, 4) * r$coef$se,
               tolerance = 1e-14)
  expect_equal(r$coef$p, 2 * pt(-abs(r$coef$t), 4), tolerance = 1e-14)
  l <- svyreg(s$y, s["x"], s$w, s$st, s$psu, fam = "binomial")
  expect_equal(cs(l), c(-1.492688, 0.348294, 1.003603, 0.323967),
               tolerance = 1e-5)
  expect_equal(l$coef$or, exp(l$coef$est), tolerance = 1e-14)
  expect_true(l$conv)
  expect_output(print(l), "svyreg: binomial, 12 respondents, 4 degrees")
})

test_that("the families agree with the stored values of survey", {
  r <- svyreg(d$yg, d[c("a", "sex")], d$w, d$region, d$block)
  expect_equal(cs(r), c(0.874075221544442, 2.04493304577229,
                        1.07406923466464, 0.122605961995123,
                        0.0817032007302395, 0.230018597307787),
               tolerance = 1e-11)
  expect_identical(r$coef$term, c("(Intercept)", "a", "sexm"))
  expect_identical(c(r$df, r$n), c(15, 180L))
  b <- svyreg(d$yb, d[c("a", "age")], d$w, d$region, d$block,
              fam = "binomial")
  expect_equal(cs(b), c(-0.418728586092743, 0.829132860172305,
                        0.960519350869948, 0.022823875079706,
                        0.255818342582001, 0.215328753114024,
                        0.308034331556764, 0.434509145352231),
               tolerance = 1e-9)
  # Wald's test of the two age indicators
  expect_identical(b$wald$term, c("a", "age"))
  expect_equal(b$wald$chi2[2], 12.7335681447085, tolerance = 1e-9)
  expect_identical(b$wald$q, c(1, 2))
  expect_equal(b$wald$f[2], 14 / 30 * b$wald$chi2[2], tolerance = 1e-14)
  expect_equal(b$wald$p[2], pf(b$wald$f[2], 2, 14, lower.tail = FALSE),
               tolerance = 1e-14)
  expect_equal(b$wald$p[1], b$coef$p[2], tolerance = 1e-12)
  p <- svyreg(d$yc, d[c("a", "sex")], d$w, d$region, d$block,
              fam = "poisson", expo = d$e)
  expect_equal(cs(p), c(0.179003031801231, 0.325887968480768,
                        -0.233117458102928, 0.0411657478877222,
                        0.0582789129347142, 0.0939041096958681),
               tolerance = 1e-9)
  expect_equal(p$coef$irr, exp(p$coef$est), tolerance = 1e-14)
  f <- svyreg(d$yg, d[c("a", "sex")], d$w, d$region, d$block, d$N)
  expect_equal(f$coef$se, c(0.11251085495225, 0.075348502948267,
                            0.208238333881843), tolerance = 1e-11)
  # no design: each respondent a unit
  n <- svyreg(d$yg, d["a"], d$w)
  expect_equal(cs(n), c(1.40086335185736, 2.1106719870247,
                        0.0928009502720528, 0.0878088652799851),
               tolerance = 1e-11)
  expect_identical(n$df, 179)
  # a numeric matrix is a data frame; no predictors: the weighted mean
  expect_equal(svyreg(d$yg, cbind(a = d$a), d$w)$coef$est, n$coef$est,
               tolerance = 1e-14)
  m <- svyreg(d$y, w = d$w, strata = d$region, psu = d$block)
  e <- svymx(d$y, d$w, d$region, d$block)$est
  expect_equal(c(m$coef$est, m$coef$se), c(e$est, e$se), tolerance = 1e-12)
  expect_null(m$wald)
})

test_that("replicate weights give the replicate variance", {
  j <- svyreg(d$yb, d[c("a", "age")], d$w, d$region, d$block,
              fam = "binomial", type = "jkn")
  expect_equal(j$coef$se, c(0.255687804548362, 0.219341330636949,
                            0.305263326348917, 0.441955417295238),
               tolerance = 1e-8)
  expect_identical(c(j$df, j$rdrop, j$var), c("15", "0", "jkn"))
  b <- svyreg(d$yc, d[c("a", "sex")], d$w, rep = RW, fam = "poisson")
  expect_equal(cs(b), c(0.823102850483292, 0.326027840596894,
                        -0.18009504319376, 0.0652117576089442,
                        0.0573307607055984, 0.0890898073355996),
               tolerance = 1e-8)
  expect_identical(b$df, 29)
  # the intercept alone: the replicate variance of svyrep()
  m <- svyreg(d$y, w = d$w, rep = RW, mean = 3)
  expect_equal(m$coef$se, svyrep(d$y, d$w, RW, mean = 3)$est$se,
               tolerance = 1e-12)
  expect_error(svyreg(d$y, w = d$w, rep = RW, kind = "jk1"),
               "`...` takes the replicate options")
  expect_error(svyreg(d$y, w = d$w, rep = RW, fpc = d$N),
               "`fpc` is not used with replicates")
})

test_that("the fits agree with survey::svyglm", {
  skip_if_not_installed("survey")
  ds <- survey::svydesign(ids = ~block, strata = ~region, weights = ~w,
                          data = d)
  ck <- function(m, r, tol = 1e-8) {
    expect_equal(r$coef$est, unname(coef(m)), tolerance = tol)
    expect_equal(r$coef$se, unname(survey::SE(m)), tolerance = tol)
  }
  ck(survey::svyglm(yg ~ a + age + sex, ds),
     svyreg(d$yg, d[c("a", "age", "sex")], d$w, d$region, d$block))
  ck(survey::svyglm(yb ~ a + sex, ds, family = quasibinomial(),
                    epsilon = 1e-14, maxit = 100),
     svyreg(d$yb, d[c("a", "sex")], d$w, d$region, d$block, fam = "b"))
  ck(survey::svyglm(yc ~ a + age + offset(log(e)), ds,
                    family = quasipoisson(), epsilon = 1e-14, maxit = 100),
     svyreg(d$yc, d[c("a", "age")], d$w, d$region, d$block, fam = "p",
            expo = d$e))
  dr <- survey::svrepdesign(data = d, weights = ~w, repweights = RW,
                            type = "Fay", rho = 0.2, mse = TRUE,
                            combined.weights = TRUE)
  ck(survey::svyglm(yb ~ a, dr, family = quasibinomial(), epsilon = 1e-14,
                    maxit = 100),
     svyreg(d$yb, d["a"], d$w, rep = RW, fam = "b", type = "fay",
            fay = 0.2))
})

test_that("missing values and zero weights keep the design", {
  yn <- d$yg
  yn[c(5, 77)] <- NA
  expect_error(svyreg(yn, d["a"], d$w), "`narm = TRUE` drops their rows")
  xa <- d["a"]
  xa$a[9] <- NA
  expect_error(svyreg(d$yg, xa, d$w), "`x` has missing or infinite values")
  r <- svyreg(yn, d["a"], d$w, d$region, d$block, narm = TRUE)
  expect_identical(c(r$nna, r$n), c(2L, 178L))
  # a row left out is a row of no weight: the design keeps its unit
  w0 <- d$w
  w0[c(5, 77)] <- 0
  z <- svyreg(d$yg, d["a"], w0, d$region, d$block)
  expect_equal(cs(r), cs(z), tolerance = 1e-14)
  expect_identical(c(z$n, z$df), c(178L, 15))
  # stored: survey's domain estimate, subset(ds, !is.na(yn))
  expect_equal(cs(r), cs(svyreg(yn[-c(5, 77)], d[-c(5, 77), "a", drop = FALSE],
                                d$w[-c(5, 77)], d$region[-c(5, 77)],
                                d$block[-c(5, 77)])), tolerance = 1e-12)
  # a whole unit of no weight still counts in the degrees of freedom
  w1 <- d$w
  w1[d$block == 1] <- 0
  expect_identical(svyreg(d$yg, d["a"], w1, d$region, d$block)$df, 15)
  # row order
  set.seed(3)
  i <- sample(180)
  a <- svyreg(d$yb, d[c("a", "age")], d$w, d$region, d$block, fam = "b")
  b <- svyreg(d$yb[i], d[i, c("a", "age")], d$w[i], d$region[i],
              d$block[i], fam = "b")
  expect_equal(cs(a), cs(b), tolerance = 1e-10)
  # text and factor predictors are one term
  f <- svyreg(d$yb, data.frame(a = d$a, age = factor(d$age)), d$w,
              d$region, d$block, fam = "b")
  expect_equal(cs(a), cs(f), tolerance = 1e-14)
})

test_that("separation, non-convergence and bad input are refused", {
  expect_error(
    svyreg(c(0, 0, 0, 1, 1, 1), data.frame(x = 1:6), fam = "binomial"),
    "svyreg: fitted probabilities reached 0 or 1 after [0-9]+ iterations"
  )
  expect_warning(
    r <- svyreg(d$yb, d["a"], d$w, fam = "binomial", maxit = 2),
    "svyreg: the fit did not converge in 2 iterations"
  )
  expect_false(r$conv)
  expect_error(svyreg(d$yg, cbind(d["a"], b = 2 * d$a)),
               "linearly dependent")
  expect_error(svyreg(numeric(0)), "`y` must be a numeric vector")
  expect_error(svyreg(d$yg, d$a), "`x` must be a data frame")
  expect_error(svyreg(d$yg, d[1:5, "a", drop = FALSE]),
               "`x` must be a data frame")
  expect_error(svyreg(d$yg, d["a"], -d$w), "`w` must be at least 0")
  expect_error(svyreg(d$yg, d["a"], 0 * d$w), "no complete row")
  expect_error(svyreg(d$yg, d["a"], fam = "binomial"), "needs `y` of 0 and 1")
  expect_error(svyreg(-d$yc, d["a"], fam = "poisson"), "needs `y` from 0")
  expect_error(svyreg(d$yg, d["a"], expo = d$e), "`expo` is for")
  expect_error(svyreg(d$yc, d["a"], fam = "poisson", expo = -d$e),
               "`expo` must be positive")
  expect_error(svyreg(d$yg, d["a"], d$w, d$region, d$region),
               "a stratum has one first-stage unit")
  expect_error(svyreg(d$yg, d["a"], d$w, d$region, d$block, rep(3, 180)),
               "`fpc` must be at least the first-stage units")
  expect_error(svyreg(d$yg, d["a"], d$w, d$region, d$block, d$w),
               "`fpc` must be constant within each stratum")
  expect_error(svyreg(d$yg[1:2], d[1:2, c("a", "e", "x")]),
               "2 complete rows cannot give 4 coefficients")
  expect_error(svyreg(d$yg, d["a"], fam = "gamma"), "`fam` must be one of")
  expect_error(svyreg(d$yg, d["a"], level = 0), "`level`")
  expect_error(svyreg(d$yg, d["a"], maxit = 0), "`maxit`")
  expect_error(svyreg(d$yg, d["a"], df = 0), "`df` must be at least 1")
})

test_that("strata of one unit: fail, certainty, adjust as in survey", {
  st <- ifelse(d$block == 18, "lone", ifelse(d$block == 17, "lone2",
                                             d$region))
  f <- function(...) {
    svyreg(d$yg, d[c("a", "sex")], d$w, st, d$block, ...)
  }
  expect_error(f(), "a stratum has one first-stage unit")
  # stored: survey 4.5 with options(survey.lonely.psu = )
  expect_equal(f(lonely = "certainty")$coef$se,
               c(0.1138064632435, 0.0702570461575, 0.2126072166513),
               tolerance = 1e-11)
  expect_equal(f(lonely = "adjust")$coef$se,
               c(0.124598405474, 0.0813667334911, 0.2280999274203),
               tolerance = 1e-11)
  expect_identical(f(lonely = "adjust")$df, 13)
  m <- function(...) {
    svyreg(d$y, w = d$w, strata = st, psu = d$block, ...)$coef$se
  }
  expect_equal(c(m(lonely = "certainty"), m(lonely = "adjust")),
               c(0.138436785844, 0.140161984863), tolerance = 1e-11)
  N <- ifelse(st %in% c("lone", "lone2"), 4, d$N)
  expect_equal(c(m(fpc = N, lonely = "certainty"),
                 m(fpc = N, lonely = "adjust")),
               c(0.127898215677, 0.129299776944), tolerance = 1e-11)
  # without such a stratum the choice changes nothing
  expect_identical(
    cs(svyreg(d$yg, d["a"], d$w, d$region, d$block, lonely = "adjust")),
    cs(svyreg(d$yg, d["a"], d$w, d$region, d$block))
  )
  expect_error(f(lonely = "average"), "`lonely` must be one of")
  expect_error(f(lonely = "adjust", type = "jkn"),
               "`lonely` is for the variance by linearisation")
  skip_if_not_installed("survey")
  op <- options(survey.lonely.psu = "adjust")
  on.exit(options(op))
  dd <- cbind(d, st = st)
  ds <- survey::svydesign(ids = ~block, strata = ~st, weights = ~w,
                          data = dd)
  g <- survey::svyglm(yb ~ a + sex, ds, family = quasibinomial(),
                      epsilon = 1e-14, maxit = 100)
  r <- svyreg(d$yb, d[c("a", "sex")], d$w, st, d$block, fam = "binomial",
              lonely = "adjust")
  expect_equal(r$coef$se, unname(survey::SE(g)), tolerance = 1e-8)
})

test_that("mean bootstrap weights and a keyed table pass through", {
  a <- svyreg(d$yb, d["a"], d$w, rep = RW, fam = "binomial")
  b <- svyreg(d$yb, d["a"], d$w, rep = RW, fam = "binomial", mean = 12)
  expect_equal(b$coef$se, sqrt(12) * a$coef$se, tolerance = 1e-13)
  expect_identical(b$var, "boot")
  id <- 1:180
  tab <- data.frame(id = rev(id), RW[180:1, ])
  k <- svyreg(d$yb, d["a"], d$w, rep = tab, fam = "binomial", mean = 12,
              id = id)
  expect_identical(cs(k), cs(b))
})

test_that("the documented equations, sandwich and tests, literally", {
  r <- svyreg(d$yb, d[c("a", "age")], d$w, d$region, d$block, d$N,
              fam = "binomial")
  X <- cbind(1, d$a, d$age == "a2", d$age == "a3")
  b <- r$coef$est
  mu <- as.vector(plogis(X %*% b))
  # the estimating equations hold at the estimate
  expect_lt(max(abs(crossprod(X, d$w * (d$yb - mu)))), 1e-7)
  # A^-1 B A^-1 with B from the unit totals of the scores
  A <- crossprod(X, X * (d$w * mu * (1 - mu)))
  B <- matrix(0, 4, 4)
  for (h in unique(d$region)) {
    i <- d$region == h
    U <- rowsum(X[i, ] * (d$w * (d$yb - mu))[i], d$block[i])
    nh <- nrow(U)
    B <- B + (1 - nh / d$N[i][1]) * nh / (nh - 1) *
      crossprod(sweep(U, 2, colMeans(U)))
  }
  V <- solve(A) %*% B %*% solve(A)
  expect_equal(unname(r$vcov), V, tolerance = 1e-8)
  expect_equal(r$coef$se, sqrt(diag(V)), tolerance = 1e-8)
  # t on units less strata; Wald's W and the adjusted F of a term
  expect_identical(r$df, 18 - 3)
  expect_equal(r$coef$p, 2 * pt(-abs(b / sqrt(diag(V))), 15),
               tolerance = 1e-7)
  W <- drop(b[3:4] %*% solve(V[3:4, 3:4]) %*% b[3:4])
  expect_equal(r$wald$chi2[2], W, tolerance = 1e-7)
  expect_equal(r$wald$f[2], (15 - 2 + 1) / (15 * 2) * W, tolerance = 1e-7)
  expect_identical(r$wald$df2[2], 14)
  expect_equal(r$wald$f[1], r$coef$t[2]^2, tolerance = 1e-10)
  # Poisson: the equations with the offset
  p <- svyreg(d$yc, d["a"], d$w, fam = "poisson", expo = d$e)
  mp <- d$e * exp(p$coef$est[1] + p$coef$est[2] * d$a)
  expect_lt(max(abs(crossprod(cbind(1, d$a), d$w * (d$yc - mp)))), 1e-6)
  # a stratum of one unit, "adjust": centred at the mean of all totals
  st <- ifelse(d$block == 18, "lone", d$region)
  m <- svyreg(d$y, w = d$w, strata = st, psu = d$block, lonely = "adjust")
  u <- d$w * (d$y - m$coef$est)
  U <- tapply(u, d$block, sum)
  sh <- tapply(st, d$block, `[`, 1)
  v <- (U[["18"]] - mean(U))^2
  for (h in c("n", "s", "e")) {
    k <- U[sh == h]
    v <- v + length(k) / (length(k) - 1) * sum((k - mean(k))^2)
  }
  expect_equal(m$coef$se, sqrt(v) / sum(d$w), tolerance = 1e-12)
  ce <- svyreg(d$y, w = d$w, strata = st, psu = d$block,
               lonely = "certainty")
  expect_equal(ce$coef$se, sqrt(v - (U[["18"]] - mean(U))^2) / sum(d$w),
               tolerance = 1e-12)
  # replicates: c sum_r (b_r - b)(b_r - b)' with the model refitted
  g <- svyreg(d$yg, d["a"], d$w, rep = RW, mean = 2)
  Xg <- cbind(1, d$a)
  br <- apply(RW, 2, function(v) coef(lm.wfit(Xg, d$yg, v)))
  e <- br - g$coef$est
  expect_equal(unname(g$vcov), unname(2 / 30 * tcrossprod(e)),
               tolerance = 1e-10)
})
