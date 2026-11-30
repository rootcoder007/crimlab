# The multinomial logit (mnlogt()), checked against values derived
# outside the package (multinom() of nnet at a tight tolerance, kept as
# numbers here and in ref/mnlogt.txt), a hand-coded likelihood maximised
# by optim(), stats::glm() for two categories, and numerical derivatives
# for the delta-method errors.

mnd <- function() {
  data.frame(
    y = c("a", "a", "a", "b", "b", "c", "a", "b", "b", "c", "c", "c", "a",
          "b", "c", "c", "a", "b"),
    x = c(1, 2, 1, 3, 2, 4, 1, 3, 4, 5, 4, 6, 2, 2, 5, 3, 3, 5),
    z = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1)
  )
}

# a larger synthetic sample: three outcomes, a number, a 0/1 and a factor
mns <- function(n = 300, seed = 11) {
  set.seed(seed)
  d <- data.frame(
    age = round(rnorm(n), 2), night = rbinom(n, 1, 0.4),
    area = sample(c("north", "south", "west"), n, TRUE),
    off = sample(1:25, n, TRUE)
  )
  e2 <- -0.2 + 0.7 * d$night - 0.5 * d$age + 0.4 * (d$area == "south")
  e3 <- -0.8 + 1.1 * d$night + 0.3 * d$age - 0.5 * (d$area == "west")
  u <- runif(n) * (1 + exp(e2) + exp(e3))
  d$out <- c("warn", "cite", "arrest")[1 + (u > 1) + (u > 1 + exp(e2))]
  d
}

# the log-likelihood written out, th category-major, reference first level
mnll <- function(th, X, yc, w = rep(1, nrow(X))) {
  e <- cbind(0, X %*% matrix(th, ncol(X)))
  sum(w * (e[cbind(seq_along(yc), yc)] - log(rowSums(exp(e)))))
}

test_that("mnlogt() reproduces the worked example", {
  d <- mnd()
  r <- mnlogt(d, "y", c("x", "z"))
  # nnet's multinom(y ~ x + z, reltol = 1e-12, maxit = 1000), nnet 7.3-20
  expect_equal(r$coef$est,
               c(-5.18824, 2.02305, 1.10443, -11.28705, 3.36010, 2.66819),
               tolerance = 1e-5)
  expect_equal(r$coef$se,
               c(3.01753, 1.15624, 1.63235, 4.65721, 1.39726, 2.20936),
               tolerance = 1e-5)
  expect_equal(r$fit[["loglik"]], -10.93618, tolerance = 1e-6)
  expect_equal(r$coef$out, rep(c("b", "c"), each = 3),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$term, rep(c("(Intercept)", "x", "z"), 2),
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["conv"]], 1, tolerance = testthat_tolerance())
  expect_s3_class(r, "mnlogt")
  # the null model: 6 rows in each of 3 categories
  expect_equal(r$fit[["null"]], 18 * log(1 / 3),
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["r2"]], 1 - r$fit[["loglik"]] / (18 * log(1 / 3)),
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["aic"]], -2 * r$fit[["loglik"]] + 12,
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["bic"]], -2 * r$fit[["loglik"]] + 6 * log(18),
      tolerance = testthat_tolerance())
  expect_equal(r$lr[["stat"]], 2 * (r$fit[["loglik"]] - 18 * log(1 / 3)),
      tolerance = testthat_tolerance())
  expect_equal(r$lr[["df"]], 4, tolerance = testthat_tolerance())
  expect_equal(r$lr[["p"]], pchisq(r$lr[["stat"]], 4, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$rrr, exp(r$coef$est), tolerance = testthat_tolerance())
  expect_equal(r$coef$lo, exp(r$coef$est - qnorm(0.975) * r$coef$se),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$p, 2 * pnorm(-abs(r$coef$est / r$coef$se)),
      tolerance = testthat_tolerance())
  r9 <- mnlogt(d, "y", c("x", "z"), level = 0.9)
  expect_equal(r9$coef$hi, exp(r$coef$est + qnorm(0.95) * r$coef$se),
      tolerance = testthat_tolerance())
})

test_that("mnlogt() is at the maximum of a hand-coded likelihood", {
  d <- mnd()
  r <- mnlogt(d, "y", c("x", "z"))
  X <- cbind(1, d$x, d$z)
  yc <- match(d$y, c("a", "b", "c"))
  expect_equal(mnll(r$coef$est, X, yc), r$fit[["loglik"]],
      tolerance = testthat_tolerance())
  # the gradient vanishes
  gr <- vapply(1:6, function(i) {
    e <- replace(numeric(6), i, 1e-5)
    (mnll(r$coef$est + e, X, yc) - mnll(r$coef$est - e, X, yc)) / 2e-5
  }, 0)
  expect_lt(max(abs(gr)), 1e-6)
  o <- optim(rep(0, 6), function(th) -mnll(th, X, yc), method = "BFGS",
             control = list(reltol = 1e-14, maxit = 2000))
  expect_equal(r$coef$est, o$par, tolerance = 1e-4)
  expect_gte(r$fit[["loglik"]], -o$value - 1e-12)
  # the covariance is the inverse of the Hessian of that likelihood
  h <- optimHess(r$coef$est, function(th) -mnll(th, X, yc))
  expect_equal(unname(r$vcov), solve(h), tolerance = 1e-5)
  expect_identical(rownames(r$vcov)[c(1, 5)], c("b:(Intercept)", "c:x"))
  # the score and the information of the help page, block by block
  e <- exp(cbind(0, X %*% matrix(r$coef$est, 3)))
  P <- e / rowSums(e)
  U <- unlist(lapply(2:3, function(k) colSums(((yc == k) - P[, k]) * X)))
  expect_lt(max(abs(U)), 1e-8)
  A <- matrix(0, 6, 6)
  for (k in 2:3) {
    for (l in 2:3) {
      A[(k - 2) * 3 + 1:3, (l - 2) * 3 + 1:3] <-
        crossprod(X * (P[, k] * ((k == l) - P[, l])), X)
    }
  }
  expect_equal(unname(r$vcov), solve(A), tolerance = 1e-9)
})

test_that("mnlogt() agrees with multinom() of nnet", {
  d <- mns()
  r <- mnlogt(d, "out", c("age", "night", "area"), ref = "warn")
  # multinom(reltol = 1e-14) of nnet with and without area, stored in
  # ref/mnlogt.txt by dev/ref/mnlogt.R
  f <- refget("mnlogt")
  expect_equal(c(sum(d$age), sum(d$night)), f$inp, tolerance = 1e-12,
               info = "inputs changed")
  expect_equal(r$coef$est, f$est, tolerance = 1e-5)
  expect_equal(r$coef$se, f$se, tolerance = 1e-4)
  expect_equal(r$fit[["loglik"]], f$ll, tolerance = 1e-9)
  expect_gte(r$fit[["loglik"]], f$ll - 1e-10)
  expect_identical(r$coef$term[1:5],
               c("(Intercept)", "age", "night", "areasouth", "areawest"))
  # the test of a covariate: the fit without it
  t3 <- r$test[r$test$term == "area", ]
  expect_equal(t3$lr, 2 * (f$ll - f$ll0), tolerance = 1e-7)
  expect_equal(t3$df, 4, tolerance = testthat_tolerance())
})

test_that("mnlogt() with two categories is the logistic regression", {
  d <- mns()
  d$arr <- as.integer(d$out == "arrest")
  r <- mnlogt(d, "arr", c("age", "night"))
  g <- glm(arr ~ age + night, binomial, d,
           control = glm.control(epsilon = 1e-13, maxit = 100))
  expect_equal(r$coef$est, unname(coef(g)), tolerance = 1e-8)
  expect_equal(r$coef$se, unname(sqrt(diag(vcov(g)))), tolerance = 1e-7)
  expect_equal(r$fit[["loglik"]], as.numeric(logLik(g)), tolerance = 1e-10)
  expect_identical(r$lev, c("0", "1"))
  g0 <- glm(arr ~ night, binomial, d)
  expect_equal(r$test$lr[1], 2 * as.numeric(logLik(g) - logLik(g0)),
               tolerance = 1e-8)
  expect_equal(r$test$wald[1], (r$coef$est[2] / r$coef$se[2])^2,
      tolerance = testthat_tolerance())
  expect_equal(r$test$p, pchisq(r$test$lr, r$test$df, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  expect_equal(r$test$pw, pchisq(r$test$wald, 1, lower.tail = FALSE),
      tolerance = testthat_tolerance())
})

test_that("mnlogt() re-expresses the fit with another reference", {
  d <- mns()
  a <- mnlogt(d, "out", c("age", "night"))
  b <- mnlogt(d, "out", c("age", "night"), ref = "warn")
  expect_identical(a$lev, c("arrest", "cite", "warn"))
  expect_identical(b$lev, c("warn", "arrest", "cite"))
  expect_equal(a$fit[["loglik"]], b$fit[["loglik"]],
      tolerance = testthat_tolerance())
  # warn against arrest is minus arrest against warn
  expect_equal(a$coef$est[a$coef$out == "warn"],
               -b$coef$est[b$coef$out == "arrest"], tolerance = 1e-8)
  expect_equal(a$coef$se[a$coef$out == "warn"],
               b$coef$se[b$coef$out == "arrest"], tolerance = 1e-8)
  # cite against arrest: the difference of the two against warn
  expect_equal(a$coef$est[a$coef$out == "cite"],
               b$coef$est[b$coef$out == "cite"] -
                 b$coef$est[b$coef$out == "arrest"], tolerance = 1e-8)
  # effects on probabilities do not depend on the reference
  ka <- a$ame[order(a$ame$term, a$ame$lev), ]
  kb <- b$ame[order(b$ame$term, b$ame$lev), ]
  expect_equal(ka$est, kb$est, tolerance = 1e-8)
  expect_equal(ka$se, kb$se, tolerance = 1e-7)
  expect_equal(a$test$lr, b$test$lr, tolerance = 1e-8)
  expect_equal(a$test$wald, b$test$wald, tolerance = 1e-7)
  # numbers as categories; ref given as a number
  d$k <- match(d$out, c("warn", "cite", "arrest"))
  n <- mnlogt(d, "k", c("age", "night"), ref = 1)
  expect_equal(n$coef$est, b$coef$est[c(4:6, 1:3)], tolerance = 1e-8)
})

test_that("mnlogt() weights are case weights; row order is immaterial", {
  d <- mns(120)
  d$w <- rep(c(1, 2, 3), 40)
  r <- mnlogt(d, "out", c("age", "night"), w = "w")
  d2 <- d[rep(seq_len(120), d$w), ]
  r2 <- mnlogt(d2, "out", c("age", "night"))
  expect_equal(r$coef$est, r2$coef$est, tolerance = 1e-9)
  expect_equal(r$coef$se, r2$coef$se, tolerance = 1e-9)
  expect_equal(r$fit[["loglik"]], r2$fit[["loglik"]],
      tolerance = testthat_tolerance())
  expect_equal(r$fit[["bic"]], r2$fit[["bic"]],
      tolerance = testthat_tolerance())
  expect_equal(r$ame$est, r2$ame$est, tolerance = 1e-9)
  expect_equal(r$ame$se, r2$ame$se, tolerance = 1e-8)
  expect_equal(r$n, 120, tolerance = testthat_tolerance())
  expect_equal(r2$n, 240, tolerance = testthat_tolerance())
  # rows of weight 0 are left out
  d$w0 <- rep(c(1, 0), 60)
  r3 <- mnlogt(d, "out", c("age", "night"), w = "w0")
  r4 <- mnlogt(d[d$w0 > 0, ], "out", c("age", "night"))
  expect_equal(r3$coef, r4$coef, tolerance = testthat_tolerance())
  expect_equal(r3$n, 60, tolerance = testthat_tolerance())
  # rows shuffled
  set.seed(2)
  r5 <- mnlogt(d[sample(120), ], "out", c("age", "night"), w = "w")
  expect_equal(r5$coef$est, r$coef$est, tolerance = 1e-9)
  expect_equal(r5$coef$se, r$coef$se, tolerance = 1e-9)
  expect_equal(r5$ame$est, r$ame$est, tolerance = 1e-9)
})

test_that("mnlogt() cluster sandwich matches the scores by hand", {
  d <- mns()
  r <- mnlogt(d, "out", c("age", "night"), ref = "warn", clus = "off")
  r0 <- mnlogt(d, "out", c("age", "night"), ref = "warn")
  expect_equal(r$coef$est, r0$coef$est, tolerance = testthat_tolerance())
  expect_equal(r$ncl, 25, tolerance = testthat_tolerance())
  expect_true(is.na(r0$ncl))
  X <- cbind(1, d$age, d$night)
  yc <- match(d$out, c("warn", "arrest", "cite"))
  th <- r$coef$est
  # each row's score by differencing its own log-likelihood
  S <- t(vapply(seq_len(nrow(d)), function(i) {
    vapply(1:6, function(k) {
      e <- replace(numeric(6), k, 1e-5)
      (mnll(th + e, X[i, , drop = FALSE], yc[i]) -
         mnll(th - e, X[i, , drop = FALSE], yc[i])) / 2e-5
    }, 0)
  }, numeric(6)))
  Sg <- rowsum(S, d$off)
  v <- unname(r0$vcov) %*% crossprod(Sg) %*% unname(r0$vcov) * 25 / 24
  expect_equal(unname(r$vcov), v, tolerance = 1e-6)
  expect_equal(r$coef$se, sqrt(diag(v)), tolerance = 1e-6)
  # the Wald test uses the clustered covariance, the LR test does not
  expect_equal(r$test$lr, r0$test$lr, tolerance = testthat_tolerance())
  expect_false(isTRUE(all.equal(r$test$wald, r0$test$wald)))
  i <- c(2, 5)
  expect_equal(r$test$wald[1],
               sum(th[i] * solve(r$vcov[i, i], th[i])),
                   tolerance = testthat_tolerance())
  # labels of any type: text clusters give the same
  d$offc <- paste0("o", d$off)
  rc <- mnlogt(d, "out", c("age", "night"), ref = "warn", clus = "offc")
  expect_equal(rc$coef$se, r$coef$se, tolerance = testthat_tolerance())
})

test_that("mnlogt() marginal effects and probabilities are right", {
  d <- mns()
  at <- data.frame(age = c(0, 1), night = c(0, 1), area = c("north", "west"))
  r <- mnlogt(d, "out", c("age", "night", "area"), ref = "warn", at = at)
  B <- matrix(r$coef$est, 5)
  Xf <- function(d) {
    cbind(1, d$age, d$night, d$area == "south", d$area == "west")
  }
  pr <- function(B, X) {
    e <- exp(cbind(0, X %*% B))
    e / rowSums(e)
  }
  X <- Xf(d)
  # the effects of a column sum to 0 over the categories
  expect_lt(max(abs(tapply(r$ame$est, r$ame$term, sum))), 1e-12)
  expect_identical(r$ame$lev[1:3], c("warn", "arrest", "cite"))
  expect_identical(unique(r$ame$term),
               c("age", "night", "areasouth", "areawest"))
  # by hand: derivative for age, differences for night and area
  am <- function(th) {
    B <- matrix(th, 5)
    h <- 1e-5
    Xp <- Xm <- X
    Xp[, 2] <- X[, 2] + h
    Xm[, 2] <- X[, 2] - h
    X1 <- X0 <- X
    X1[, 3] <- 1
    X0[, 3] <- 0
    Xs <- Xw <- Xn <- X
    Xn[, 4:5] <- 0
    Xs[, 4] <- 1
    Xs[, 5] <- 0
    Xw[, 4] <- 0
    Xw[, 5] <- 1
    c(colMeans(pr(B, Xp) - pr(B, Xm)) / (2 * h),
      colMeans(pr(B, X1) - pr(B, X0)), colMeans(pr(B, Xs) - pr(B, Xn)),
      colMeans(pr(B, Xw) - pr(B, Xn)))
  }
  th <- r$coef$est
  expect_equal(r$ame$est, am(th), tolerance = 1e-8)
  J <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(10), i, 1e-5)
    (am(th + e) - am(th - e)) / 2e-5
  }, numeric(12))
  se <- sqrt(diag(J %*% r$vcov %*% t(J)))
  expect_equal(r$ame$se, se, tolerance = 1e-6)
  expect_equal(r$ame$lo, r$ame$est - qnorm(0.975) * r$ame$se,
      tolerance = testthat_tolerance())
  expect_equal(r$ame$p, 2 * pnorm(-abs(r$ame$z)),
      tolerance = testthat_tolerance())
  # the probabilities at the profiles
  xa <- Xf(at)
  expect_equal(r$prob$p, as.vector(t(pr(B, xa))), tolerance = 1e-12)
  expect_equal(r$prob$prof, rep(1:2, each = 3),
      tolerance = testthat_tolerance())
  expect_equal(r$prob$lev, rep(c("warn", "arrest", "cite"), 2),
      tolerance = testthat_tolerance())
  Jp <- vapply(seq_along(th), function(i) {
    e <- replace(numeric(10), i, 1e-5)
    as.vector(t(pr(matrix(th + e, 5), xa) - pr(matrix(th - e, 5), xa))) /
      2e-5
  }, numeric(6))
  expect_equal(r$prob$se, sqrt(diag(Jp %*% r$vcov %*% t(Jp))),
               tolerance = 1e-6)
  expect_true(all(r$prob$lo >= 0 & r$prob$hi <= 1))
  expect_null(mnlogt(d, "out", "age")$prob)
})

test_that("mnlogt() takes factors, text and logicals as covariates", {
  d <- mns()
  d$south <- as.numeric(d$area == "south")
  d$west <- as.numeric(d$area == "west")
  a <- mnlogt(d, "out", c("age", "area"))
  b <- mnlogt(d, "out", c("age", "south", "west"))
  expect_equal(a$coef$est, b$coef$est, tolerance = testthat_tolerance())
  expect_equal(a$test$df, c(2, 4), tolerance = testthat_tolerance())
  # a factor's level order sets its reference level
  d$af <- factor(d$area, c("west", "north", "south"))
  f <- mnlogt(d, "out", c("age", "af"))
  expect_identical(f$coef$term[3:4], c("afnorth", "afsouth"))
  expect_equal(f$fit[["loglik"]], a$fit[["loglik"]],
      tolerance = testthat_tolerance())
  # an unused level of a factor is no column
  d$ag <- factor(d$area, c("north", "south", "west", "east"))
  expect_equal(mnlogt(d, "out", c("age", "ag"))$coef$est, a$coef$est,
      tolerance = testthat_tolerance())
  # text levels are in the order of their bytes in every locale: B, a
  d$cs <- ifelse(d$area == "north", "a", "B")
  expect_identical(mnlogt(d, "out", "cs")$coef$term[2], "csa")
  d$nl <- d$night == 1
  expect_equal(mnlogt(d, "out", "nl")$coef$est,
               mnlogt(d, "out", "night")$coef$est,
                   tolerance = testthat_tolerance())
  # an outcome that is a factor with an empty level: dropped with a note
  d$of <- factor(d$out, c("warn", "cite", "arrest", "none"))
  e <- mnlogt(d, "of", "age")
  expect_identical(e$lev, c("warn", "cite", "arrest"))
  expect_match(e$notes, "category with no rows dropped: none")
})

test_that("mnlogt() names what separates the outcome", {
  d <- mnd()
  d$s <- as.numeric(d$y == "c")
  expect_warning(r <- mnlogt(d, "y", c("x", "s")), "separated: .*c:s")
  expect_equal(r$fit[["conv"]], 0, tolerance = testthat_tolerance())
  expect_match(r$notes, "c:s")
  expect_lt(r$fit[["iter"]], 100)
  # quasi-separation: x above 4 is always c, but c also occurs below
  q <- data.frame(y = c("a", "b", "a", "b", "c", "a", "b", "c", "c", "c"),
                  h = c(0, 0, 0, 0, 0, 0, 0, 0, 1, 1))
  expect_warning(r <- mnlogt(q, "y", "h"), "separated")
  expect_equal(r$fit[["conv"]], 0, tolerance = testthat_tolerance())
  # too few steps: said so
  expect_warning(r <- mnlogt(mnd(), "y", c("x", "z"), maxit = 2),
                 "no convergence in 2 steps")
  expect_equal(r$fit[["iter"]], 2, tolerance = testthat_tolerance())
  out <- capture.output(print(r))
  expect_match(out[1], "not converged")
})

test_that("mnlogt() refuses bad input in words", {
  d <- mnd()
  d$x2 <- 2 * d$x
  d$one <- 1
  d$na <- replace(d$x, 3, NA)
  d$neg <- -1
  d$g1 <- "a"
  errs("mnlogt", list(
    list("must be a data frame", 1, "y", "x"),
    list("has no rows", d[0, ], "y", "x"),
    list("names columns not in `data`: q", d, "y", "q"),
    list("`y` must name 1 column", d, c("y", "x"), "x"),
    list("column `na` has missing values", d, "y", "na"),
    list("column `na` has missing values", d, "na", "x"),
    list("`ref` must be one of the categories: a, b, c", d, "y", "x", "d"),
    list("`ref` must be one of", d, "y", "x", c("a", "b")),
    list("column\\(s\\) x2 of the design: constant, or a combination", d,
         "y", c("x", "x2")),
    list("column\\(s\\) one of the design", d, "y", c("x", "one")),
    list("at least two categories", d, "g1", "x"),
    list("`w` must be at least 0", d, "y", "x", w = "neg"),
    list("`w` must be numeric", d, "y", "x", w = "y"),
    list("at least two clusters", d, "y", "x", clus = "g1"),
    list("`level` must be one number strictly between 0 and 1", d, "y",
         "x", level = 1),
    list("`maxit` must be between 1 and 10000", d, "y", "x", maxit = 0),
    list("`at` has no column for z", d, "y", c("x", "z"),
         at = data.frame(x = 1)),
    list("`at` must be a data frame", d, "y", "x", at = 1),
    list("column `x` of `at` must be finite numbers", d, "y", "x",
         at = data.frame(x = "a")),
    list("column `y` of `at` must be one of a, b, c",
         data.frame(o = d$z, y = d$y, x = d$x), "o", c("x", "y"),
         at = data.frame(x = 1, y = "q"))
  ))
  d$w0 <- 0
  expect_error(mnlogt(d, "y", "x", w = "w0"), "`w` is 0 throughout")
  dl <- d
  dl$l <- I(as.list(d$x))
  expect_error(mnlogt(dl, "y", "l"), "mnlogt: ")
})

test_that("print.mnlogt() shows the fit", {
  d <- mns()
  r <- mnlogt(d, "out", c("age", "night"), ref = "warn", clus = "off")
  out <- capture.output(p <- print(r))
  expect_identical(p, r)
  expect_match(out[1], "mnlogt: multinomial logit, 300 rows, 3 categories")
  expect_match(out[1], "reference warn")
  expect_true(any(grepl("McFadden R2", out, fixed = TRUE)))
  expect_true(any(grepl("clustered, 25 clusters", out, fixed = TRUE)))
})
