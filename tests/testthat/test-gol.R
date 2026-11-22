# The generalised ordered logit written out: P(y > j) = plogis(a_j + x b_j),
# b_j one slope for a parallel column, maximised by optim().
golref <- function(yc, X, par) {
  M <- max(yc)
  J <- M - 1L
  k <- ncol(X)
  nb <- ifelse(par, 1L, J)
  ll <- function(u) {
    a <- u[seq_len(J)]
    b <- split(u[-seq_len(J)], rep(seq_len(k), nb))
    eta <- vapply(seq_len(J), function(j) {
      a[j] + drop(X %*% vapply(b, function(s) s[min(j, length(s))], 0))
    }, numeric(nrow(X)))
    up <- cbind(1, stats::plogis(eta), 0)
    pr <- up[cbind(seq_along(yc), yc)] - up[cbind(seq_along(yc), yc + 1L)]
    if (any(pr <= 0)) return(-1e10)
    sum(log(pr))
  }
  st <- c(stats::qlogis(1 - cumsum(tabulate(yc, M))[-M] / length(yc)),
          rep(0, sum(nb)))
  o <- stats::optim(st, ll, method = "BFGS", hessian = TRUE,
                    control = list(fnscale = -1, reltol = 1e-14,
                                   maxit = 5000))
  list(est = o$par, ll = o$value, se = sqrt(diag(solve(-o$hessian))))
}

sim <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
  u <- runif(n)
  d$y <- 1 + (u < plogis(0.6 + 0.9 * d$race - 0.5 * d$age)) +
    (u < plogis(-0.8 + 0.1 * d$race - 0.5 * d$age))
  d
}

test_that("gologt() maximises the likelihood written out", {
  d <- sim(500, 61)
  X <- cbind(d$race, d$age)
  for (par in list(NULL, "age", c("race", "age"))) {
    r <- gologt(d, "y", c("race", "age"), par = par)
    w <- golref(d$y, X, c("race", "age") %in% par)
    expect_equal(r$coef$est, w$est, tolerance = 1e-5)
    expect_equal(r$fit[["loglik"]], w$ll, tolerance = 1e-9)
    expect_equal(r$coef$se, w$se, tolerance = 1e-3)
    expect_identical(r$fit[["conv"]], 1)
  }
  r <- gologt(d, "y", c("race", "age"), par = "age")
  expect_identical(r$coef$term,
                   c("(Intercept)", "(Intercept)", "race", "race", "age"))
  expect_identical(r$coef$thr, c("1|2", "2|3", "1|2", "2|3", "all"))
  expect_identical(r$lev, c("1", "2", "3"))
  z <- stats::qnorm(0.975)
  expect_equal(r$coef$lo, r$coef$est - z * r$coef$se, tolerance = 1e-14)
  expect_equal(r$coef$p, 2 * stats::pnorm(-abs(r$coef$est / r$coef$se)),
               tolerance = 1e-12)
  # the likelihood-ratio test against proportional odds
  po <- gologt(d, "y", c("race", "age"), par = c("race", "age"))
  lr <- 2 * (r$fit[["loglik"]] - po$fit[["loglik"]])
  expect_equal(r$lr[["stat"]], lr, tolerance = 1e-12)
  expect_identical(r$lr[["df"]], 1)
  expect_equal(r$lr[["p"]], stats::pchisq(lr, 1, lower.tail = FALSE),
               tolerance = 1e-12)
  expect_true(is.na(po$lr[["stat"]]))
  # the Wald test that race has one slope
  b <- r$coef$est[3:4]
  v <- r$vcov[3:4, 3:4]
  wd <- (b[1] - b[2])^2 / (v[1, 1] + v[2, 2] - 2 * v[1, 2])
  expect_equal(r$wald$stat[1L], wd, tolerance = 1e-10)
  expect_true(is.na(r$wald$stat[2L]))
  expect_identical(r$fit[["aic"]], -2 * r$fit[["loglik"]] + 10)
})

test_that("gologt() reads the order of the levels", {
  d <- sim(300, 62)
  a <- gologt(d, "y", "race")
  d$f <- factor(c("lo", "mid", "hi")[d$y], c("lo", "mid", "hi"))
  b <- gologt(d, "f", "race")
  expect_identical(b$coef$est, a$coef$est)
  expect_identical(b$coef$thr[1:2], c("lo|mid", "mid|hi"))
  d$s <- as.character(d$f)
  expect_identical(
    gologt(d, "s", "race", lev = c("lo", "mid", "hi"))$coef$est, a$coef$est
  )
})

test_that("gologt() refuses bad input in words", {
  d <- sim(60, 63)
  d$s <- c("a", "b", "c")[d$y]
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(gologt(d, "s", "race"),
    "gologt: `lev` must give the order of the levels of column `s`, text.")
  e(gologt(d, "s", "race", lev = c("a", "b")),
    "gologt: column `s` has values not in its levels: c.")
  e(gologt(d, "s", "race", lev = c("a", "b", "c", "d")),
    "gologt: column `s` has no rows at level(s) d.")
  e(gologt(transform(d, y = pmin(y, 2)), "y", "race"),
    "gologt: column `y` must have at least three levels.")
  e(gologt(d, "y", "race", par = "age"),
    "gologt: `par` must name columns of `x`, each once.")
  e(gologt(d, "y", "race", level = 1),
    "gologt: `level` must be strictly between 0 and 1.")
  e(gologt(d, "y", "race", maxit = 0),
    "gologt: `maxit` must be between 1 and 2147483647.")
  e(gologt(d, "y", "zz"), "gologt: `x` names columns not in `data`: zz.")
})

test_that("gocoef() lays the coefficients out by threshold", {
  set.seed(64)
  n <- 300
  d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
  u <- runif(n)
  d$y <- 1 + (u < plogis(0.5 + 0.8 * d$race)) +
    (u < plogis(-1 + 0.1 * d$race - 0.3 * d$age))
  r <- gologt(d, "y", c("race", "age"), par = "age")
  g <- gocoef(r)
  cf <- r$coef
  expect_identical(dimnames(g$est),
                   list(c("1|2", "2|3"), c("(Intercept)", "race", "age")))
  expect_identical(g$est[, "race"], setNames(cf$est[3:4], c("1|2", "2|3")))
  expect_identical(unname(g$est[, "age"]), rep(cf$est[5L], 2))
  expect_identical(unname(g$se[, "(Intercept)"]), cf$se[1:2])
  expect_identical(g$wald, r$wald)
  h <- gocoef(r, "race")
  expect_identical(colnames(h$est), "race")
  expect_identical(h$wald$term, "race")
  expect_error(gocoef(r, "sex"),
               paste("gocoef: `v` must name terms of the fit: (Intercept),",
                     "race, age."),
               fixed = TRUE)
  expect_error(gocoef(list()), "gocoef: `object` must be a result of gologt().",
               fixed = TRUE)
})

test_that("gologt(fam = \"acat\") fits the adjacent-category logit", {
  set.seed(7)
  n <- 400
  d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
  e1 <- 0.5 + 0.8 * d$race - 0.5 * d$age
  e2 <- -1 + 0.1 * d$race - 0.5 * d$age
  u <- runif(n)
  d$risk <- factor(1 + (u < plogis(e1)) + (u < plogis(e2)), 1:3,
                   c("low", "med", "high"))
  # VGAM 1.1.14, vglm(risk ~ race + age, acat(parallel = FALSE)) and
  # acat(parallel = FALSE ~ race), epsilon 1e-15: coefficients in the
  # order (Intercept):1, (Intercept):2, race:1, race:2, age:1[, age:2]
  r <- gologt(d, "risk", c("race", "age"), fam = "acat")
  expect_equal(r$coef$est, c(-0.125993452817181, -0.0593556950487516,
                             0.811863016219544, -0.434493382067697,
                             -0.433630918486796, -0.351541024053138),
               tolerance = 1e-6)
  expect_equal(r$coef$se, c(0.1656049521162, 0.172705107558324,
                            0.253208812546838, 0.248090727907757,
                            0.126926187204666, 0.128528678439342),
               tolerance = 1e-6)
  expect_equal(r$fit[["loglik"]], -414.87252964793, tolerance = 1e-10)
  a <- gologt(d, "risk", c("race", "age"), par = "age", fam = "acat")
  expect_equal(a$coef$est, c(-0.129422360291718, -0.0654232677655295,
                             0.808859385868174, -0.436671919080148,
                             -0.393110209556842), tolerance = 1e-6)
  expect_equal(a$coef$se, c(0.164887483123153, 0.172448796281158,
                            0.252345613949717, 0.24866642964353,
                            0.0702042332264219), tolerance = 1e-6)
  expect_equal(a$fit[["loglik"]], -414.946524069253, tolerance = 1e-10)
  # the likelihood written out: P(y = m) = exp(S_m) / sum exp(S_l)
  b <- r$coef$est
  S <- cbind(0, b[1] + b[3] * d$race + b[5] * d$age)
  S <- cbind(S, S[, 2] + b[2] + b[4] * d$race + b[6] * d$age)
  ll <- sum(S[cbind(seq_len(n), as.integer(d$risk))] - log(rowSums(exp(S))))
  expect_equal(r$fit[["loglik"]], ll, tolerance = 1e-12)
  # the test against parallel slopes; VGAM's acat(parallel = TRUE) gives
  # the log-likelihood -419.374921126026
  expect_equal(r$lr[["stat"]], 2 * (r$fit[["loglik"]] + 419.374921126026),
               tolerance = 1e-8)
  expect_identical(r$lr[["df"]], 2)
  expect_identical(r$fam, "acat")
  expect_null(gologt(d, "risk", "race")$fam)
  expect_output(print(a), "^gologt: adjacent-category logit, 400 rows")
  expect_output(print(r), "against parallel slopes: LR ")
  expect_identical(rownames(gocoef(r, "race")$est), c("low|med", "med|high"))
  # one 0/1 covariate, slopes free: the shares within each value
  tb <- table(d$race, d$risk)
  a0 <- log(tb[1, -1] / tb[1, -3])
  b1 <- log(tb[2, -1] / tb[2, -3]) - a0
  s <- gologt(d, "risk", "race", fam = "acat")
  expect_equal(s$coef$est, unname(c(a0, b1)), tolerance = 1e-7)
  errs("gologt", list(
    list("`fam` must be one of", d, "risk", "race", fam = "probit")
  ))
})
