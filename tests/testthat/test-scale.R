# A fit must not depend on the origin or the units of a covariate: a
# shifted column changes only the intercept, a column times s divides its
# slope by s. The kernels fit on the columns centred and scaled
# (src/dstd.h) and map the fit back; designs that are exactly collinear are
# refused by name. Reference numbers from lme4 1.1, MASS 7.3 (polr),
# quantreg 6.1 (rq) and survey 4.4 (svyglm), computed once and stored.

sdat <- function() {
  set.seed(21)
  n <- 200
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 - 0.5 * x2 + rnorm(n)
  list(n = n, x1 = x1, x2 = x2, X = cbind(a = x1, b = x2), y = y,
       yb = rbinom(n, 1, plogis(0.3 + x1 - 0.5 * x2)),
       yc = rpois(n, exp(0.3 + 0.4 * x1 - 0.2 * x2)),
       g = rep(1:20, 10), yo = cut(y, c(-Inf, 0, 1.5, Inf)))
}

# est and se of the slopes of fit f on X and on X * s + sh
tr_ok <- function(f, X, sh, s, tol = 1e-7, stol = 1e-6) {
  a <- f(X)
  b <- f(X * s + sh)
  expect_equal(b$est * s, a$est, tolerance = tol)
  expect_equal(b$se * s, a$se, tolerance = stol)
  if (!is.null(a$ll)) expect_equal(b$ll, a$ll, tolerance = tol)
}

test_that("hlmfit: a covariate with an offset of 1e8 gives lme4's fit", {
  set.seed(1)
  g <- rep(1:20, each = 10)
  x <- rnorm(200)
  z <- runif(200)
  y <- 1 + 2 * x - z + rnorm(20)[g] + rnorm(200)
  # lme4::lmer(y ~ x + (1 | g)) on x as drawn: coef, se, sd(g), sd, logLik
  h01 <- c(0.661240579098382, 1.84019920108501, 0.218865988453498,
           0.0878735431766436, 0.914972715380742, 1.09852758838728,
           -324.411038631581)
  for (sh in c(0, 1e6, 1e8, 1.7e9)) {
    r <- hlmfit(y ~ x + (1 | g), data.frame(g, x = x + sh, y))
    expect_equal(unname(r$coefficients[2]), h01[2], tolerance = 1e-6)
    expect_equal(unname(r$se[2]), h01[4], tolerance = 1e-6)
    expect_equal(r$sigma_b, h01[5], tolerance = 1e-6)
    expect_equal(r$sigma_e, h01[6], tolerance = 1e-6)
    expect_equal(r$logLik, h01[7], tolerance = 1e-6)
  }
  r <- hlmfit(y ~ x + (1 | g), data.frame(g, x, y))
  expect_equal(unname(r$coefficients[1]), h01[1], tolerance = 1e-6)
  expect_equal(unname(r$se[1]), h01[3], tolerance = 1e-6)
  # ML, and x in other units
  h01ml <- c(0.661239721621207, 1.84022332842699, 0.213244901071091,
             0.0876027723889315, 0.88840218654893, 1.09551563181971,
             -322.282995248193)
  for (s in c(1e-9, 1, 1e9)) {
    r <- hlmfit(y ~ x + (1 | g), data.frame(g, x = x * s, y), REML = FALSE)
    expect_equal(unname(r$coefficients[2]) * s, h01ml[2], tolerance = 1e-6)
    expect_equal(unname(r$se[2]) * s, h01ml[4], tolerance = 1e-6)
    expect_equal(r$logLik, h01ml[7], tolerance = 1e-6)
  }
})

test_that("hlmfit: a variance ratio above 1e8 is estimated, not the bound", {
  set.seed(2)
  g <- rep(1:20, each = 10)
  x <- rnorm(200)
  y <- 1 + 2 * x + rnorm(20, 0, 1e5)[g] + rnorm(200)
  # nlme::lme(y ~ x, ~ 1 | g, method = "REML"): coef, se, sd, logLik. lme4
  # stops short of this maximum here (logLik -522.135960 at its theta,
  # -522.136007 by its own criterion at nlme's): nlme is the reference
  m01 <- c(1.90640843533676, 0.065557998301575, 0.9608488,
           -522.136028654862)
  r <- hlmfit(y ~ x + (1 | g), data.frame(g, x, y))
  expect_equal(unname(r$coefficients[2]), m01[1], tolerance = 1e-8)
  expect_equal(unname(r$se[2]), m01[2], tolerance = 1e-6)
  expect_equal(r$sigma_e, m01[3], tolerance = 1e-6)
  expect_equal(r$logLik, m01[4], tolerance = 1e-10)
  # no group variance at all: the boundary, sigma_b 0, not 1e-4
  set.seed(3)
  d <- data.frame(g = rep(1:10, each = 10), x = rnorm(100))
  d$y <- 1 + d$x + rnorm(100)
  d$y <- d$y - ave(d$y, d$g) + mean(d$y)
  r <- hlmfit(y ~ x + (1 | g), d, REML = FALSE)
  expect_identical(r$sigma_b, 0)
})

test_that("hlmfit refuses a collinear design and unidentified groups", {
  set.seed(1)
  d <- data.frame(g = rep(1:20, each = 10), x = rnorm(200), z = runif(200))
  d$x3 <- d$x + d$z
  d$y <- d$x + rnorm(200)
  expect_error(hlmfit(y ~ x + z + x3 + (1 | g), d),
               "^hlmfit: column\\(s\\) x3 of the design: constant")
  d$x2 <- 2 * d$x
  expect_error(hlmfit(y ~ x + x2 + (1 | g), d), "x2 of the design")
  s <- data.frame(g = 1:30, x = rnorm(30), y = rnorm(30))
  expect_error(hlmfit(y ~ x + (1 | g), s), "not separately identified")
})

test_that("gologt: proportional odds as MASS::polr, shifted and rescaled", {
  d <- sdat()
  # polr(yo ~ x1 + x2): slopes, cut points, their se, logLik
  polr <- c(1.83883460825246, -1.0302169513916, -2.02516199958987,
            0.772011734043892, 0.219660943625206, 0.177794116803977,
            0.244006957033605, 0.193768745616715, -146.122577231101)
  for (t in list(c(0, 1), c(1e6, 1), c(1e8, 1), c(0, 1e9), c(0, 1e-9))) {
    r <- gologt(data.frame(o = d$yo, d$X * t[2] + t[1]), "o", c("a", "b"),
                par = c("a", "b"))
    cf <- r$coef
    expect_equal(cf$est[3:4] * t[2], polr[1:2], tolerance = 1e-5)
    expect_equal(cf$se[3:4] * t[2], polr[5:6], tolerance = 1e-4)
    expect_equal(r$fit[["loglik"]], polr[9], tolerance = 1e-8)
  }
  f <- function(fam) {
    function(X) {
      r <- gologt(data.frame(o = d$yo, X), "o", c("a", "b"), fam = fam)
      k <- r$coef$term != "(Intercept)"
      list(est = r$coef$est[k], se = r$coef$se[k], ll = r$fit[["loglik"]])
    }
  }
  for (fam in c("cum", "acat")) {
    tr_ok(f(fam), d$X, 1e6, 1)
    tr_ok(f(fam), d$X, 0, 1e9)
    tr_ok(f(fam), d$X, 0, 1e-9)
  }
  Xc <- cbind(d$X, c = d$x1 + d$x2)
  expect_error(gologt(data.frame(o = d$yo, Xc), "o", c("a", "b", "c")),
               "^gologt: column\\(s\\) c of the design")
  expect_error(gologt(data.frame(o = d$yo, d$X, k = 3), "o", c("a", "k")),
               "^gologt: column\\(s\\) k of the design")
})

test_that("acatlg, zicnt, cmpreg, mlvlgt, mnlogt, nstlgt: invariant fits", {
  d <- sdat()
  sl <- function(r, ll) {
    cf <- r$coef
    k <- !grepl("Intercept", cf$term, ignore.case = TRUE)
    list(est = cf$est[k], se = cf$se[k], ll = ll)
  }
  fs <- list(
    acatlg = function(X) {
      r <- acatlg(data.frame(o = d$yo, X), "o", c("a", "b"))
      sl(r, r$fit[["loglik"]])
    },
    zicnt = function(X) sl(r <- zicnt(d$yc, X), r$loglik),
    hurdle = function(X) sl(r <- zicnt(d$yc, X, type = "hurdle"), r$loglik),
    cmpreg = function(X) sl(r <- cmpreg(d$yc, X), r$loglik),
    mnlogt = function(X) {
      r <- mnlogt(data.frame(o = d$yo, X), "o", c("a", "b"))
      sl(r, r$fit[[1L]])
    },
    mlvlgt = function(X) {
      r <- mlvlgt(d$yb, X, d$g)
      list(est = r$coef$est[-1], se = r$coef$se[-1],
           ll = r$fit[["loglik"]])
    },
    nbreg = function(X) sl(r <- nbreg(d$yc, X), r$loglik),
    nstlgt = function(X) {
      set.seed(4)
      g3 <- matrix(-log(-log(runif(3 * d$n))), d$n)
      u <- cbind(0, 0.8 * d$x1, -0.6 * d$x2) + g3
      yy <- factor(c("p", "q", "r")[max.col(u)])
      sl(r <- nstlgt(yy, X, nest = list(A = "p", B = c("q", "r"))), r$loglik)
    }
  )
  for (nm in names(fs)) {
    # optimisers with a numerical Hessian: the standard errors to 1e-4
    tol <- if (nm %in% c("nstlgt", "zicnt", "hurdle", "cmpreg")) 1e-6 else 1e-7
    for (t in list(c(1e6, 1), c(1e8, 1), c(0, 1e9), c(0, 1e-9))) {
      tr_ok(fs[[nm]], d$X, t[1], t[2], tol = tol, stol = 1e-4)
    }
  }
})

test_that("qntreg: rq's fit on covariates of any scale", {
  set.seed(3)
  n <- 60
  X <- cbind(a = rnorm(n), b = rnorm(n))
  y <- drop(1 + X %*% c(1, -0.5) + rnorm(n))
  rq <- c(1.09697225221058, 1.09324889462563, -0.175294671859347)
  # the standard errors (crimlab's "iid" sparsity is not rq's): the same
  # on every scale
  s0 <- qntreg(y, X, 0.5, se = "iid")$coef$se
  for (t in list(c(0, 1), c(1e6, 1), c(1e8, 1), c(0, 1e9), c(0, 1e-9))) {
    r <- qntreg(y, X * t[2] + t[1], 0.5, se = "iid")
    expect_equal(r$coef$est[2:3] * t[2], rq[2:3], tolerance = 1e-6)
    expect_equal(r$coef$se[2:3] * t[2], s0[2:3], tolerance = 1e-6)
    expect_equal(unname(r$ols[2:3]) * t[2],
                 unname(stats::lm.fit(cbind(1, X), y)$coefficients[2:3]),
                 tolerance = 1e-6)
  }
})

test_that("svyglr and panatt: Taylor variances on any scale, as svyglm", {
  d <- sdat()
  svy <- c(1.1822929367809, 1.01222170992372, -0.489980034326942,
           0.0718693349770727, 0.0647993327084688, 0.0724639831354986)
  svyb <- c(0.420543239227927, 0.862659084709382, -0.348999769106083,
            0.159075172338287, 0.185345732194657, 0.161010039119379)
  for (t in list(c(0, 1), c(1e6, 1), c(1e8, 1), c(0, 1e9))) {
    Z <- d$X * t[2] + t[1]
    r <- svyglr(d$y, Z)$coef
    expect_equal(r$est[2:3] * t[2], svy[2:3], tolerance = 1e-7)
    expect_equal(r$se[2:3] * t[2], svy[5:6], tolerance = 1e-6)
    r <- svyglr(d$yb, Z, fam = "binomial")$coef
    expect_equal(r$est[2:3] * t[2], svyb[2:3], tolerance = 1e-7)
    # svyglm() stops its IRLS at glm()'s epsilon 1e-8: 3e-6 apart
    expect_equal(r$se[2:3] * t[2], svyb[5:6], tolerance = 1e-5)
  }
})

test_that("fepnl: a covariate with a large offset is not taken as absorbed", {
  d <- sdat()
  tt <- rep(1:10, each = 20)
  f <- function(X) {
    r <- fepnl(d$y, X, d$g, tt)$coef
    list(est = r$est, se = r$se)
  }
  tr_ok(f, d$X, 1e8, 1)
  tr_ok(f, d$X, 0, 1e9)
})

test_that("the rank test judges columns in their own units", {
  X <- cbind(1, a = rnorm(50) + 1e8, b = rnorm(50))
  expect_identical(.mdlrk(X, "f"), X)
  X <- cbind(X, c = X[, "a"] + X[, "b"])
  expect_error(.mdlrk(X, "f"), "^f: column\\(s\\) c of the design")
  expect_error(.mdlrk(cbind(1, k = rep(2, 50)), "f"), "column\\(s\\) k")
  # an intercept outside the design (gologt's thresholds)
  expect_error(.mdlrk(cbind(k = rep(2, 50)), "f", ext = TRUE),
               "column\\(s\\) k")
})

test_that("lgtreg: columns of 1e150 or 1e-150 give the same slopes", {
  d <- sdat()
  f <- function(X) {
    r <- lgtreg(X, d$yb)
    list(est = unname(r$coef[-1]), se = unname(r$se[-1]), ll = -r$dev / 2)
  }
  tr_ok(f, d$X, 0, 1e150)
  tr_ok(f, d$X, 0, 1e-150)
  tr_ok(f, d$X, 1e6, 1)
})
