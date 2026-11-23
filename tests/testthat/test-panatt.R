# panatt(): the weights, the weighted mean and the bounds of a
# three-wave panel against stored values from stats::glm()
# (dev/ref-svyr.R) and by hand; weighting classes; trimming; the
# diagnostics; missing values, edge cases and the refusals.

p <- svrpanel()
b <- p[p$wave == 1, ]
run <- function(...) panatt(p, "id", "wave", ...)

test_that("the weights and the bounds are those of the response models", {
  r <- run(x = c("age", "sex"), y = "y", base = "bw", trim = NULL)
  expect_identical(r$per$elig, c(200L, 200L, 139L))
  expect_identical(r$per$resp, c(200L, 139L, 103L))
  expect_identical(c(r$n, r$ndrop), c(200L, 0L))
  # stored: stats::glm() fits of waves 2 and 3
  c3 <- r$coef[r$coef$time == 3, ]
  expect_identical(c3$term, c("(Intercept)", "age", "sexm"))
  expect_equal(c3$est, c(0.329007089260422, 0.0188098560428543,
                         -0.0082152321440876), tolerance = 1e-8)
  expect_equal(c3$or, exp(c3$est), tolerance = 1e-14)
  l <- r$per[3, ]
  expect_equal(c(l$est, l$raw, l$cum, l$deff, l$lo, l$hi),
               c(0.385187649102143, 0.3813655502579, 0.520721179793622,
                 1.14176563117557, 0.198585119262937, 0.677863939469316),
               tolerance = 1e-9)
  w3 <- r$w[r$w$time == 3, ]
  expect_equal(c(sum(w3$w), w3$w[1:3]),
               c(204.807859576186, 2.7391105763722, 4.67524770673914,
                 2.28338008979772), tolerance = 1e-9)
  expect_identical(w3$id[1:3], c("12", "14", "18"))
  # the first period: everyone, at the baseline weights
  w1 <- r$w[r$w$time == 1, ]
  expect_identical(w1$w, b$bw)
  expect_identical(c(w1$p[1], w1$a[1]), c(1, 1))
  expect_equal(r$per$effn, r$per$resp / r$per$deff, tolerance = 1e-14)
  expect_equal(r$per$cv, 100 * sqrt(r$per$deff - 1), tolerance = 1e-14)
  # the bounds by hand, and their conservative limits
  o <- b$id %in% p$id[p$wave == 2 & !is.na(p$y)]
  y2 <- p$y[p$wave == 2][match(b$id, p$id[p$wave == 2])]
  lo <- sum(b$bw * ifelse(o, y2, 0)) / sum(b$bw)
  hi <- sum(b$bw * ifelse(o, y2, 1)) / sum(b$bw)
  expect_equal(c(r$per$lo[2], r$per$hi[2]), c(lo, hi), tolerance = 1e-14)
  expect_equal(hi - lo, 1 - r$per$cum[2], tolerance = 1e-14)
  v <- ifelse(o, y2, 0)
  sl <- sqrt(200 / 199 * sum((b$bw * (v - lo))^2)) / sum(b$bw)
  expect_equal(r$per$blo[2], lo - qnorm(0.975) * sl, tolerance = 1e-13)
  expect_true(all(r$per$blo >= 0 & r$per$bhi <= 1))
  expect_true(all(r$per$blo <= r$per$lo & r$per$bhi >= r$per$hi))
  expect_output(print(r), "200 persons at baseline, 3 periods")
})

test_that("unstabilised, per-period and class weights by hand", {
  u <- run(x = "sex", y = "y", base = "bw", trim = NULL, stab = FALSE,
           meth = "class")
  # weighting classes: the inverse of the class response rate
  o2 <- b$id %in% p$id[p$wave == 2 & !is.na(p$y)]
  rt <- tapply(b$bw * o2, b$sex, sum) / tapply(b$bw, b$sex, sum)
  w2 <- u$w[u$w$time == 2, ]
  expect_equal(w2$p, as.vector(rt[b$sex[o2]]), tolerance = 1e-14)
  expect_equal(w2$a, 1 / w2$p, tolerance = 1e-14)
  # unstabilised class weights restore the baseline total in each class
  expect_equal(sum(w2$w), sum(b$bw), tolerance = 1e-12)
  expect_null(u$coef)
  expect_equal(u$rr$rate[u$rr$time == 2], as.vector(rt), tolerance = 1e-14)
  expect_identical(u$rr$lev[1:2], c("f", "m"))
  # with the classes of the model, the classes are balanced exactly
  expect_equal(u$bal$smd1[u$bal$time == 2], 0, tolerance = 1e-12)
  # each period on its own: everyone eligible, no products
  s <- run(x = "sex", y = "y", base = "bw", trim = NULL, mono = FALSE,
           meth = "class")
  expect_identical(s$per$elig, c(200L, 200L, 200L))
  expect_equal(s$per$rate, s$per$cum, tolerance = 1e-14)
  # no covariates: every respondent the same factor, est is raw
  n <- run(y = "y")
  expect_equal(n$per$est, n$per$raw, tolerance = 1e-14)
  expect_equal(n$per$deff, c(1, 1, 1), tolerance = 1e-14)
  expect_null(n$bal)
  expect_null(n$rr)
})

test_that("trimming cuts the factors at their quantiles", {
  r0 <- run(x = c("age", "sex"), y = "y", trim = NULL)
  r1 <- run(x = c("age", "sex"), y = "y", trim = c(0.1, 0.9))
  a0 <- r0$w$a[r0$w$time == 3]
  q <- quantile(a0, c(0.1, 0.9), names = FALSE)
  expect_equal(r1$w$a[r1$w$time == 3], pmin(pmax(a0, q[1]), q[2]),
               tolerance = 1e-14)
  expect_lt(r1$per$deff[3], r0$per$deff[3])
  expect_error(run(y = "y", trim = c(0.9, 0.1)), "two increasing numbers")
  expect_error(run(y = "y", trim = c(0, 2)), "from 0 to 1")
})

test_that("response columns, returns, missing rows and row order", {
  q <- p
  q$r <- !is.na(q$y)
  a <- run(x = "age", y = "y")
  expect_equal(panatt(q, "id", "wave", resp = "r", x = "age", y = "y")$per,
               a$per, tolerance = 1e-14)
  q$r <- as.numeric(q$r)
  expect_equal(panatt(q, "id", "wave", resp = "r", x = "age")$per,
               a$per[1:8], tolerance = 1e-14)
  # a person who returns after a miss is not a monotone respondent
  back <- data.frame(id = rep(1:4, 3), t = rep(1:3, each = 4),
                     y = c(1, 0, 1, 0, NA, 0, 1, 1, 1, 0, NA, 1))
  m <- panatt(back, "id", "t", y = "y")
  expect_identical(m$per$resp, c(4L, 3L, 2L))
  f <- panatt(back, "id", "t", y = "y", mono = FALSE)
  expect_identical(f$per$resp, c(4L, 3L, 3L))
  # a row that is absent is no response; text periods sort as labels
  back$t <- c("a", "b", "c")[back$t]
  g <- panatt(back[-12, ], "id", "t", y = "y", mono = FALSE)
  expect_identical(g$per$resp, c(4L, 3L, 2L))
  expect_identical(g$per$time, c("a", "b", "c"))
  # those who miss the first period are left out and counted
  late <- rbind(back, data.frame(id = 9, t = "b", y = 1))
  expect_identical(panatt(late, "id", "t", y = "y")$ndrop, 1L)
  # row order
  set.seed(5)
  i <- sample(nrow(p))
  z <- panatt(p[i, ], "id", "wave", x = "age", y = "y")
  expect_equal(z$per, a$per, tolerance = 1e-10)
  expect_equal(z$bal, a$bal, tolerance = 1e-10)
  # a bounded outcome needs its range for the bounds
  q$s <- ifelse(is.na(q$y), NA, q$y * 3 + 1)
  expect_true(all(is.na(panatt(q, "id", "wave", y = "s")$per$lo)))
  h <- panatt(q, "id", "wave", y = "s", rng = c(1, 4))$per
  expect_equal(h$hi - h$lo, 3 * (1 - h$cum), tolerance = 1e-13)
  expect_error(panatt(q, "id", "wave", y = "s", rng = c(2, 4)),
               "`rng` must hold every value of `y`")
})

test_that("bad input is refused in words", {
  expect_error(panatt(1, "id", "wave"), "`d` must be a data frame")
  expect_error(panatt(p[0, ], "id", "wave"), "`d` must be a data frame")
  expect_error(run(), "give `resp`, the response column, or `y`")
  expect_error(panatt(p, "who", "wave", y = "y"), "no column named who")
  expect_error(panatt(p, 1, "wave", y = "y"), "`id` must be the name")
  expect_error(run(y = "sex"), "`y` must be numeric")
  expect_error(run(y = "y", x = "zip"), "no column named zip")
  expect_error(run(y = "y", x = 3), "`x` must be the names")
  expect_error(run(y = "y", resp = "age"), "`resp` must be 0 and 1")
  expect_error(panatt(rbind(p, p[1, ]), "id", "wave", y = "y"),
               "a person has two rows in one period: 1")
  expect_error(panatt(p[p$wave == 1, ], "id", "wave", y = "y"),
               "two periods or more")
  q <- p
  q$y[q$wave == 1] <- NA
  expect_error(panatt(q, "id", "wave", y = "y"),
               "no person responds in the first period")
  q <- p
  q$age[3] <- NA
  expect_error(panatt(q, "id", "wave", y = "y", x = "age"),
               "the baseline covariate age has missing values")
  q <- p
  q$bw[2] <- 0
  expect_error(panatt(q, "id", "wave", y = "y", base = "bw"),
               "`base` must be positive numbers")
  q <- p
  q$id[5] <- NA
  expect_error(panatt(q, "id", "wave", y = "y"), "no missing values")
  # a covariate that separates the respondents
  q <- p
  q$sep <- as.numeric(q$id %in% q$id[q$wave == 2 & !is.na(q$y)])
  expect_error(panatt(q, "id", "wave", y = "y", x = "sep"),
               "the response model did not converge")
  expect_error(run(y = "y", meth = "probit"), "`meth` must be one of")
  expect_error(run(y = "y", mono = NA), "`mono` must be TRUE or FALSE")
  expect_error(run(y = "y", level = 1), "`level`")
})

test_that("the documented weights and diagnostics, literally", {
  r <- run(x = c("age", "sex"), y = "y", base = "bw", trim = NULL)
  ctl <- glm.control(epsilon = 1e-13, maxit = 100)
  R2 <- b$id %in% p$id[p$wave == 2 & !is.na(p$y)]
  R3 <- R2 & b$id %in% p$id[p$wave == 3 & !is.na(p$y)]
  m2 <- suppressWarnings(glm(R2 ~ age + sex, binomial, b, weights = bw,
                             control = ctl))
  e <- b[R2, ]
  e$R3 <- R3[R2]
  m3 <- suppressWarnings(glm(R3 ~ age + sex, binomial, e, weights = bw,
                             control = ctl))
  rb2 <- sum(b$bw * R2) / sum(b$bw)
  rb3 <- sum(e$bw * e$R3) / sum(e$bw)
  # A_i3 = (rbar_2 / p_i2)(rbar_3 / p_i3), w = b A
  A3 <- (rb2 / fitted(m2)[R2] * rb3 / fitted(m3))[e$R3]
  w3 <- r$w[r$w$time == 3, ]
  expect_equal(w3$a, unname(A3), tolerance = 1e-9)
  expect_equal(w3$w, unname(e$bw[e$R3] * A3), tolerance = 1e-9)
  expect_equal(w3$p, unname(fitted(m3)[e$R3]), tolerance = 1e-9)
  expect_equal(r$per$rate[2:3], c(rb2, rb3), tolerance = 1e-14)
  # Kish's design effect of the weights
  expect_equal(r$per$deff[3], nrow(w3) * sum(w3$w^2) / sum(w3$w)^2,
               tolerance = 1e-14)
  # the sandwich of the response model, each person a unit
  X <- cbind(1, e$age, e$sex == "m")
  pr <- fitted(m3)
  A <- crossprod(X, X * (e$bw * pr * (1 - pr)))
  u <- X * (e$bw * (e$R3 - pr))
  B <- nrow(u) / (nrow(u) - 1) * crossprod(sweep(u, 2, colMeans(u)))
  V <- solve(A) %*% B %*% solve(A)
  expect_equal(r$coef$se[r$coef$time == 3], sqrt(diag(V)), tolerance = 1e-7)
  # balance: means and standardised differences of age at wave 3
  m0 <- sum(b$bw * b$age) / sum(b$bw)
  sd0 <- sqrt(sum(b$bw * (b$age - m0)^2) / sum(b$bw))
  m1 <- sum((b$bw * b$age)[R3]) / sum(b$bw[R3])
  ma <- sum(w3$w * e$age[e$R3]) / sum(w3$w)
  bl <- r$bal[r$bal$time == 3 & r$bal$term == "age", ]
  expect_equal(c(bl$base, bl$raw, bl$adj, bl$smd0, bl$smd1),
               c(m0, m1, ma, (m1 - m0) / sd0, (ma - m0) / sd0),
               tolerance = 1e-9)
  # response rates by covariate: sex, and age at its baseline median
  rr <- r$rr[r$rr$time == 2, ]
  lo <- b$age <= median(b$age)
  expect_equal(rr$rate[rr$var == "age"],
               c(sum((b$bw * R2)[!lo]) / sum(b$bw[!lo]),
                 sum((b$bw * R2)[lo]) / sum(b$bw[lo])), tolerance = 1e-14)
  expect_identical(rr$lev[rr$var == "age"], c("high", "low"))
  # the weighted mean
  y3 <- p$y[p$wave == 3][match(e$id[e$R3], p$id[p$wave == 3])]
  expect_equal(r$per$est[3], sum(w3$w * y3) / sum(w3$w), tolerance = 1e-14)
})
