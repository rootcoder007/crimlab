# cartr(): hand-computed trees, every documented formula computed from its
# definition, and the trees, tables and cross-validated errors of 'rpart'
# 4.1.27 (hard-coded, and compared live when 'rpart' is installed).

# the data of the 'rpart' comparisons
cdat <- function() {
  set.seed(42)
  n <- 300
  x <- round(cbind(a = rnorm(n), b = runif(n), c = rnorm(n)), 3)
  eta <- 1.5 * x[, 1] - 2 * (x[, 2] > 0.5) + x[, 3]^2
  y3 <- cut(eta + round(rlogis(n), 3), c(-Inf, -1, 1, Inf),
            labels = c("lo", "mid", "hi"))
  yr <- round(eta + rnorm(n), 3)
  w <- round(runif(n, 0.5, 2), 2)
  list(x = x, y3 = y3, yr = yr, w = w, fd = rep(1:5, 60),
       pr = c(0.5, 0.3, 0.2),
       L = matrix(c(0, 1, 4, 2, 0, 1, 5, 1, 0), 3, byrow = TRUE),
       Ls = matrix(c(0, 1, 3, 1, 0, 2, 3, 2, 0), 3))
}
gini <- function(v) sum(v) - sum(v^2) / sum(v)
entr <- function(v) {
  v <- v[v > 0]
  -sum(v * log(v / sum(v)))
}

test_that("cartr: a two-split Gini tree by hand", {
  x <- matrix(1:8, 8, dimnames = list(NULL, "x"))
  y <- c("a", "a", "a", "b", "b", "b", "a", "a")
  f <- cartr(x, y, minsplit = 2, minbkt = 1, cp = 0)
  # root (5 a, 3 b): I = 8 - 34 / 8 = 3.75; x <= 3.5 leaves (3 a) and
  # (2 a, 3 b), I = 0 and 5 - 13 / 5 = 2.4: gain 1.35, the largest
  # (x <= 6.5: 0.75; x <= 5.5: 3.75 - 2.4 - 4 / 3). Then (2 a, 3 b) at
  # x <= 6.5 is pure on both sides: gain 2.4.
  expect_identical(f$tree$node, c(1, 2, 3, 6, 7))
  expect_identical(f$tree$var, c("x", "<leaf>", "x", "<leaf>", "<leaf>"))
  expect_equal(f$tree$cut, c(3.5, NA, 6.5, NA, NA))
  expect_equal(f$tree$gain, c(1.35, NA, 2.4, NA, NA), tolerance = 1e-12)
  expect_equal(f$tree$risk, c(3, 0, 2, 0, 0))
  expect_identical(f$tree$yval, c("a", "a", "b", "b", "a"))
  expect_equal(f$tree$a, c(5 / 8, 1, 0.4, 0, 1))
  # complexities: node 3 (2 - 0) / 1 = 2, root (3 - 0) / 2 = 1.5, so the
  # whole tree goes at once: cp 1.5 / 3
  expect_equal(f$cptab$cp, c(0.5, 0))
  expect_identical(f$cptab$nsplit, c(0L, 2L))
  expect_equal(f$cptab$relerr, c(1, 0))
  expect_identical(as.character(f$pred), y)
  expect_identical(predict(f, x, cp = 0.5),
                   factor(rep("a", 8), levels = c("a", "b")))
  expect_identical(predict(f, x, "node"), c(2, 2, 2, 6, 6, 6, 7, 7))
})

test_that("cartr: a regression split by hand", {
  x <- matrix(1:4, 4)
  f <- cartr(x, c(1, 2, 6, 7), minsplit = 2, minbkt = 1, cp = 0.5)
  # SS 26 about the mean 4; x <= 2.5 leaves 0.5 + 0.5: gain 25
  expect_equal(f$tree$risk, c(26, 0.5, 0.5))
  expect_equal(f$tree$gain[1], 25)
  expect_equal(f$tree$cut[1], 2.5)
  expect_equal(f$tree$yval, c(4, 1.5, 6.5))
  expect_equal(f$cptab$cp, c(25 / 26, 0.5))
  expect_equal(f$pred, c(1.5, 1.5, 6.5, 6.5))
})

test_that("cartr: shares, risk and the gain from their definitions", {
  d <- cdat()
  k <- as.integer(d$y3)
  for (crit in c("gini", "entropy")) {
    f <- cartr(d$x, d$y3, w = d$w, prior = d$pr, loss = d$L, crit = crit,
               maxdepth = 1, cp = 0)
    W <- sum(d$w)
    Nk <- as.numeric(tapply(d$w, k, sum))
    fk <- d$pr * W / Nk
    Nt <- function(i) {
      as.numeric(tapply(d$w[i], factor(k[i], 1:3), sum, default = 0))
    }
    risk <- function(i) min(colSums(d$L * fk * Nt(i)))
    shr <- function(i) fk * Nt(i) / sum(fk * Nt(i))
    lf <- predict(f, d$x, "node") == 2
    expect_equal(f$tree$risk, c(risk(rep(TRUE, 300)), risk(lf), risk(!lf)),
                 tolerance = 1e-12)
    expect_equal(unname(unlist(f$tree[2, c("lo", "mid", "hi")])),
                 as.numeric(shr(lf)), tolerance = 1e-12)
    expect_equal(unname(unlist(f$tree[1, c("lo", "mid", "hi")])), d$pr,
                 tolerance = 1e-12)
    # altered priors and the gain of every admissible cut of every column
    Lk <- rowSums(d$L)
    v <- d$w * (d$pr * Lk / sum(d$pr * Lk) * W / Nk)[k]
    im <- if (crit == "gini") gini else entr
    V <- function(i) tapply(v[i], factor(k[i], 1:3), sum, default = 0)
    best <- c(0, 0, 0)
    for (j in 1:3) {
      u <- sort(unique(d$x[, j]))
      for (s in (u[-1] + u[-length(u)]) / 2) {
        l <- d$x[, j] <= s
        if (min(sum(l), sum(!l)) < 7) next
        g <- im(V(TRUE | l)) - im(V(l)) - im(V(!l))
        if (g > best[1] * (1 + 1e-10)) best <- c(g, j, s)
      }
    }
    expect_equal(f$tree$gain[1], best[1], tolerance = 1e-10)
    expect_identical(f$tree$var[1], colnames(d$x)[best[2]])
    expect_equal(f$tree$cut[1], best[3])
  }
})

test_that("cartr: the table is the weakest-link sequence", {
  d <- cdat()
  f <- cartr(d$x, d$y3, cp = 0, minsplit = 10, minbkt = 3)
  t <- f$tree
  lf <- t$var == "<leaf>"
  R0 <- t$risk[1]
  # Breiman et al.: prune the nodes of least g(t) = (R(t) - R(T_t)) /
  # (leaves of T_t - 1), again and again
  alive <- rep(TRUE, nrow(t))
  leaf <- lf
  desc <- function(i) {
    which(vapply(t$node, function(v) {
      while (v > t$node[i]) v <- v %/% 2
      v == t$node[i]
    }, NA))
  }
  out <- NULL
  repeat {
    int <- which(alive & !leaf)
    if (!length(int)) break
    g <- vapply(int, function(i) {
      b <- desc(i)
      b <- b[alive[b]]
      (t$risk[i] - sum(t$risk[b][leaf[b]])) / (sum(leaf[b]) - 1)
    }, 0)
    for (i in int[g <= min(g) * (1 + 1e-12)]) {
      alive[setdiff(desc(i), i)] <- FALSE
      leaf[i] <- TRUE
    }
    out <- rbind(out, c(min(g) / R0, sum(alive & !leaf),
                        sum(t$risk[alive & leaf]) / R0))
  }
  n <- nrow(f$cptab)
  # the same nested trees; the thresholds agree except where a branch
  # holds a sub-branch weaker than its parent and stronger than the node
  # (rows 6 and 11 here), where the recursion of 'rpart' gives a lower
  # one
  ex <- rev(out[, 1])
  expect_equal(f$cptab$cp[-n][-c(6, 11)], ex[-c(6, 11)], tolerance = 1e-12)
  expect_true(all(f$cptab$cp[-n] <= ex + 1e-12))
  expect_equal(f$cptab$nsplit, c(rev(out[, 2]), sum(!lf)))
  expect_equal(f$cptab$relerr, c(rev(out[, 3]), sum(t$risk[lf]) / R0),
               tolerance = 1e-12)
  # and each subtree minimises R + alpha |T| among those of the sequence
  al <- 0.9 * f$cptab$cp[4] * R0
  cost <- f$cptab$relerr * R0 + al * f$cptab$nsplit
  expect_identical(which.min(cost), 5L)
})

test_that("cartr: the trees and tables of rpart (hard-coded)", {
  d <- cdat()
  f1 <- cartr(d$x, d$y3, fold = d$fd)
  expect_equal(f1$cptab$cp,
               c(0.1526315789, 0.1157894737, 0.05263157895, 0.02368421053,
                 0.02105263158, 0.01754385965, 0.01578947368, 0.01052631579,
                 0.01), tolerance = 1e-9)
  expect_identical(f1$cptab$nsplit, c(0L, 1L, 2L, 3L, 5L, 6L, 11L, 12L, 16L))
  expect_equal(f1$cptab$relerr,
               c(1, 0.8473684211, 0.7315789474, 0.6789473684, 0.6315789474,
                 0.6105263158, 0.5210526316, 0.5052631579, 0.4631578947),
               tolerance = 1e-9)
  expect_equal(f1$cptab$xerr,
               c(1, 0.9315789474, 0.8421052632, 0.7684210526, 0.7263157895,
                 0.7210526316, 0.7210526316, 0.7210526316, 0.7263157895),
               tolerance = 1e-9)
  expect_equal(f1$cptab$xstd,
               c(0.04392976851, 0.04483580386, 0.04547888209, 0.0455640752,
                 0.04543419338, 0.04540878247, 0.04540878247, 0.04540878247,
                 0.04543419338), tolerance = 1e-9)
  # least xerr 0.7211 first met at row 6; 0.7211 + 0.0454 admits row 5
  # (0.7263) and not row 4 (0.7684)
  expect_equal(f1$cp, f1$cptab$cp[6])
  expect_equal(cartr(d$x, d$y3, fold = d$fd, rule = "1se")$cp,
               f1$cptab$cp[5])
  # weights, priors and an asymmetric loss matrix
  f2 <- cartr(d$x, d$y3, w = d$w, prior = d$pr, loss = d$L, cp = 0.005)
  expect_equal(f2$cptab$cp,
               c(0.1235987491, 0.03781848979, 0.02451118705, 0.01765224499,
                 0.01536893814, 0.005074565278, 0.005), tolerance = 1e-9)
  expect_identical(f2$cptab$nsplit, c(0L, 1L, 3L, 10L, 12L, 14L, 17L))
  expect_equal(f2$cptab$relerr,
               c(1, 0.8764012509, 0.8007642713, 0.629185962, 0.593881472,
                 0.5631435957, 0.5479198999), tolerance = 1e-9)
  expect_equal(sort(f2$tree$cut),
               c(-1.365, -1.351, -1.0675, -0.7875, -0.663, -0.0745, 0.1655,
                 0.216, 0.2235, 0.3265, 0.4885, 0.5145, 0.6255, 0.647, 0.873,
                 0.8845, 1.254))
  expect_equal(f2$tree$risk[1:2], c(264.943, 62.06644342), tolerance = 1e-9)
  expect_equal(unname(unlist(f2$tree[2, c("lo", "mid", "hi")])),
               c(0.7871165894, 0.1747255477, 0.03815786297),
               tolerance = 1e-9)
  # a symmetric loss matrix, cross-validated
  f4 <- cartr(d$x, d$y3, prior = d$pr, loss = d$Ls, fold = d$fd)
  expect_equal(f4$cptab$xerr,
               c(1.042796385, 0.9580010633, 0.8562998405, 0.7729399256,
                 0.7381711855, 0.7389686337, 0.7202551834), tolerance = 1e-9)
  expect_equal(f4$cptab$xstd,
               c(0.04502402723, 0.05403722453, 0.05207515413, 0.04924637105,
                 0.05036548378, 0.05196117602, 0.05223085464),
               tolerance = 1e-9)
  # the entropy
  f5 <- cartr(d$x, d$y3, crit = "entropy", cp = 0.005)
  expect_identical(f5$cptab$nsplit,
                   c(0L, 1L, 2L, 3L, 4L, 7L, 8L, 10L, 14L, 18L, 20L))
  expect_equal(f5$cptab$relerr,
               c(1, 0.8473684211, 0.7315789474, 0.6789473684, 0.6526315789,
                 0.5894736842, 0.5736842105, 0.5526315789, 0.5157894737,
                 0.4894736842, 0.4789473684), tolerance = 1e-9)
  # regression with weights, cross-validated
  f3 <- cartr(d$x, d$yr, w = d$w, fold = d$fd, cp = 0.02)
  expect_equal(f3$cptab$cp,
               c(0.2703501197, 0.1334657058, 0.05662255247, 0.04939405562,
                 0.03949976012, 0.03542930061, 0.03082598337, 0.02988833629,
                 0.02279717831, 0.02), tolerance = 1e-9)
  expect_equal(f3$cptab$xerr,
               c(1.001570554, 0.8209147844, 0.6770409993, 0.6352434572,
                 0.6074060621, 0.5409142134, 0.5469618771, 0.54620991,
                 0.5552013281, 0.5366144335), tolerance = 1e-9)
  expect_equal(f3$cptab$xstd,
               c(0.1090461395, 0.1018539263, 0.08801289, 0.08541352234,
                 0.08218722054, 0.074014023, 0.07554101256, 0.07569543201,
                 0.07711811782, 0.0769287258), tolerance = 1e-9)
  expect_equal(sort(unique(predict(f3, d$x, cp = 0))),
               c(-4.037450146, -1.914712729, -1.110088618, 0.3614721851,
                 0.9340977897, 1.664289183, 2.47380732, 4.283952135,
                 5.146052743, 5.353532404), tolerance = 1e-9)
})

test_that("cartr: rpart, live", {
  skip_if_not_installed("rpart")
  d <- cdat()
  ctl <- function(...) {
    utils::modifyList(rpart::rpart.control(maxcompete = 0, maxsurrogate = 0,
                                           xval = 0), list(...))
  }
  same <- function(f, r, dd, reg = FALSE) {
    k <- ncol(r$cptable)
    expect_equal(unname(as.matrix(f$cptab[, seq_len(k)])),
                 unname(r$cptable), tolerance = 1e-10)
    expect_equal(sort(f$mdl$cut[f$mdl$var >= 0]),
                 sort(unname(r$splits[, "index"])))
    if (reg) {
      expect_equal(predict(f, d$x, cp = 0), unname(predict(r, dd)),
                   tolerance = 1e-12)
    } else {
      expect_equal(unname(predict(f, d$x, "prob", cp = 0)),
                   unname(predict(r, dd, type = "prob")), tolerance = 1e-12)
    }
  }
  dc <- data.frame(y = d$y3, d$x)
  dr <- data.frame(y = d$yr, d$x)
  same(cartr(d$x, d$y3, fold = d$fd),
       rpart::rpart(y ~ ., dc, control = ctl(xval = d$fd)), dc)
  same(cartr(d$x, d$y3, w = d$w, prior = d$pr, loss = d$L, cp = 0.005),
       rpart::rpart(y ~ ., dc, weights = d$w,
                    parms = list(prior = d$pr, loss = d$L),
                    control = ctl(cp = 0.005)), dc)
  same(cartr(d$x, d$y3, prior = d$pr, loss = d$Ls, fold = d$fd),
       rpart::rpart(y ~ ., dc, parms = list(prior = d$pr, loss = d$Ls),
                    control = ctl(xval = d$fd)), dc)
  same(cartr(d$x, d$y3, crit = "entropy", cp = 0.005),
       rpart::rpart(y ~ ., dc, parms = list(split = "information"),
                    control = ctl(cp = 0.005)), dc)
  same(cartr(d$x, d$yr, w = d$w, fold = d$fd, cp = 0.02),
       rpart::rpart(y ~ ., dr, weights = d$w,
                    control = ctl(xval = d$fd, cp = 0.02)), dr, TRUE)
  same(cartr(d$x, d$yr, minsplit = 6, minbkt = 2, maxdepth = 4, cp = 0),
       rpart::rpart(y ~ ., dr, control = ctl(minsplit = 6, minbucket = 2,
                                             maxdepth = 4, cp = 0)), dr,
       TRUE)
})

test_that("cartr: the cross-validated error from its definition", {
  d <- cdat()
  k <- as.integer(d$y3)
  f <- cartr(d$x, d$y3, w = d$w, prior = d$pr, loss = d$L, fold = d$fd,
             cp = 0.02)
  tab <- f$cptab
  nc <- nrow(tab)
  W <- sum(d$w)
  R0 <- f$tree$risk[1]
  fk <- d$pr * W / as.numeric(tapply(d$w, k, sum))
  be <- c(10 * tab$cp[1], sqrt(tab$cp[-nc] * tab$cp[-1])) * R0
  s1 <- s2 <- numeric(nc)
  for (v in 1:5) {
    tr <- d$fd != v
    sh <- sum(d$w[tr]) / W
    # the factors f_k of the whole sample: priors that give them on the
    # training rows, rescaled to sum to 1 (which divides every risk by cc)
    pf <- fk * as.numeric(tapply(d$w[tr], k[tr], sum)) / sum(d$w[tr])
    cc <- sum(pf)
    g0 <- cartr(d$x[tr, ], d$y3[tr], w = d$w[tr], prior = pf / cc,
                loss = d$L, cp = 0)
    Rk <- g0$tree$risk[1] * cc
    g <- cartr(d$x[tr, ], d$y3[tr], w = d$w[tr], prior = pf / cc,
               loss = d$L, cp = 0.02 * R0 * sh / Rk)
    for (r in seq_len(nc)) {
      p <- predict(g, d$x[!tr, ], cp = be[r] * sh / Rk)
      e <- fk[k[!tr]] * d$L[cbind(k[!tr], as.integer(p))]
      s1[r] <- s1[r] + sum(d$w[!tr] * e)
      s2[r] <- s2[r] + sum(d$w[!tr] * e^2)
    }
  }
  expect_equal(tab$xerr, s1 / R0, tolerance = 1e-10)
  expect_equal(tab$xstd, sqrt(s2 - s1^2 / W) / R0, tolerance = 1e-10)
})

test_that("cartr: whole weights are copies of rows", {
  d <- cdat()
  i <- 1:120
  w <- rep(1:3, 40)
  a <- cartr(d$x[i, ], d$y3[i], w = w, minsplit = 1, minbkt = 1, cp = 0.02)
  j <- rep(i, w)
  b <- cartr(d$x[j, ], d$y3[j], minsplit = 1, minbkt = 1, cp = 0.02)
  expect_equal(a$cptab, b$cptab, tolerance = 1e-12)
  expect_identical(predict(a, d$x), predict(b, d$x))
  # weight 0 leaves a row out
  w0 <- c(rep(1, 100), rep(0, 20))
  expect_equal(cartr(d$x[i, ], d$yr[i], w = w0)$cptab,
               cartr(d$x[1:100, ], d$yr[1:100])$cptab)
})

test_that("cartr: categories split into the best two sets", {
  set.seed(7)
  n <- 240
  g <- sample(letters[1:6], n, TRUE)
  z <- round(rnorm(n), 2)
  eff <- c(a = -1, b = 1, c = 0, d = 2, e = -2, f = 0.5)
  y2 <- ifelse(eff[g] + rnorm(n) > 0, "yes", "no")
  y3 <- cut(eff[g] + z + rnorm(n), c(-Inf, -1, 1, Inf),
            labels = c("lo", "mid", "hi"))
  x <- data.frame(g = g, z = z)
  # every division of the six levels, from the definition
  brute <- function(k, K) {
    best <- c(0, 0)
    for (m in 1:31) {
      l <- g %in% letters[1:5][bitwAnd(m, 2^(0:4)) > 0]
      if (min(sum(l), sum(!l)) < 7) next
      V <- function(i) tabulate(k[i], K)
      d <- gini(V(TRUE | l)) - gini(V(l)) - gini(V(!l))
      if (d > best[1] + 1e-9) best <- c(d, m)
    }
    best
  }
  for (y in list(y2, y3)) {
    k <- as.integer(factor(y))
    f <- cartr(x[, 1, drop = FALSE], y, maxdepth = 1, cp = 0)
    b <- brute(k, max(k))
    expect_equal(f$tree$gain[1], b[1], tolerance = 1e-10)
    l <- letters[1:5][bitwAnd(b[2], 2^(0:4)) > 0]
    lf <- strsplit(f$tree$left[1], ",", fixed = TRUE)[[1]]
    expect_true(setequal(lf, l) || setequal(lf, setdiff(letters[1:6], l)))
  }
  # regression: the levels ordered by their mean, cut once
  yr <- eff[g] + rnorm(n)
  f <- cartr(x[, 1, drop = FALSE], yr, maxdepth = 1, cp = 0)
  mu <- sort(tapply(yr, g, mean))
  ss <- function(v) sum((v - mean(v))^2)
  gn <- vapply(1:5, function(u) {
    l <- g %in% names(mu)[1:u]
    ss(yr) - ss(yr[l]) - ss(yr[!l])
  }, 0)
  expect_equal(f$tree$gain[1], max(gn), tolerance = 1e-10)
  expect_setequal(strsplit(f$tree$left[1], ",", fixed = TRUE)[[1]],
                  names(mu)[1:which.max(gn)])
  # more levels than maxcat: the heuristic never beats the search
  h <- cartr(x[, 1, drop = FALSE], y3, maxdepth = 1, cp = 0, maxcat = 3)
  e <- cartr(x[, 1, drop = FALSE], y3, maxdepth = 1, cp = 0)
  expect_lte(h$tree$gain[1], e$tree$gain[1] + 1e-12)
  # a level not seen goes with most rows of the node; a number is not a
  # category
  f <- cartr(x, y3, cp = 0.02)
  nw <- data.frame(g = c("zz", "a"), z = c(0, 0))
  big <- if (f$tree$n[2] >= f$tree$n[f$tree$node == 3]) 2 else 3
  if (f$tree$var[1] == "g") {
    expect_identical(predict(f, nw, "node", cp = f$cptab$cp[1] * 0.99)[1],
                     big)
  }
  expect_error(predict(f, data.frame(g = 1:2, z = 0)),
               "column `g` of `newx` must be categories")
  expect_error(predict(f, cbind(1:2, 0)), "must be a data frame")
})

test_that("cartr: rpart with factors, live", {
  skip_if_not_installed("rpart")
  set.seed(7)
  n <- 400
  d <- data.frame(g = factor(sample(letters[1:8], n, TRUE)),
                  h = factor(sample(c("u", "v", "w"), n, TRUE)),
                  z = round(rnorm(n), 3))
  eff <- c(-1, 1, 0, 2, -2, 0.5, 1.5, -0.5)
  eta <- eff[as.integer(d$g)] + d$z + (d$h == "w")
  y3 <- cut(eta + rlogis(n), c(-Inf, -1, 1, Inf), labels = c("l", "m", "h"))
  yr <- round(eta + rnorm(n), 3)
  ctl <- rpart::rpart.control(maxcompete = 0, maxsurrogate = 0, xval = 0,
                              cp = 0.005)
  f <- cartr(d, y3, cp = 0.005)
  r <- rpart::rpart(y ~ ., cbind(y = y3, d), control = ctl)
  expect_equal(unname(as.matrix(f$cptab[, 1:3])), unname(r$cptable),
               tolerance = 1e-10)
  expect_equal(unname(predict(f, d, "prob")),
               unname(predict(r, d, type = "prob")), tolerance = 1e-12)
  f <- cartr(d, yr, cp = 0.005)
  r <- rpart::rpart(y ~ ., cbind(y = yr, d), control = ctl)
  expect_equal(unname(as.matrix(f$cptab[, 1:3])), unname(r$cptable),
               tolerance = 1e-10)
  expect_equal(predict(f, d), unname(predict(r, d)), tolerance = 1e-12)
})

test_that("cartr: order of rows, ties, constant columns, seeds", {
  d <- cdat()
  f <- cartr(d$x, d$y3, w = d$w, cp = 0.005)
  o <- sample(300)
  g <- cartr(d$x[o, ], d$y3[o], w = d$w[o], cp = 0.005)
  expect_equal(f$cptab, g$cptab, tolerance = 1e-12)
  expect_identical(predict(f, d$x), predict(g, d$x))
  # equal splits: the first column and the lowest cut
  x <- cbind(u = c(1, 2, 3, 4), v = c(1, 2, 3, 4), k = 5)
  t <- cartr(x, c(0, 1, 0, 1), minsplit = 2, minbkt = 1, maxdepth = 1,
             cp = 0)
  expect_identical(t$tree$var[1], "u")
  expect_equal(t$tree$cut[1], 1.5)
  # a constant column is never split on
  expect_false("k" %in% cartr(x, c(0, 1, 5, 9), minsplit = 2, minbkt = 1,
                              cp = 0)$tree$var)
  # folds from a seed
  a <- cartr(d$x, d$yr, fold = 5, seed = 3)
  expect_identical(cartr(d$x, d$yr, fold = 5, seed = 3)$cptab, a$cptab)
  expect_false(identical(cartr(d$x, d$yr, fold = 5, seed = 4)$cptab$xerr,
                         a$cptab$xerr))
  # classes as a factor, text or logical: the same tree
  b <- cartr(d$x, as.character(d$y3))
  expect_equal(cartr(d$x, d$y3)$cptab, b$cptab)
  expect_identical(levels(b$pred), c("hi", "lo", "mid"))
  expect_identical(levels(cartr(d$x, d$y3 == "lo")$pred), c("FALSE", "TRUE"))
  # one tree, printed and drawn
  expect_output(print(f), "Classification tree: [0-9]+ leaves, cp 0.005")
  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(f))
})

test_that("cartr: refusals", {
  x <- matrix(c(1, 2, 3, 4, 5, 6), 3, dimnames = list(NULL, c("p", "q")))
  y <- c("a", "b", "a")
  expect_error(cartr(x[0, , drop = FALSE], character(0)),
               "at least two rows")
  expect_error(cartr(x[1, , drop = FALSE], "a"), "at least two rows")
  xn <- x
  xn[2, 2] <- NA
  expect_error(cartr(xn, y), "column `q` has some")
  expect_error(cartr(x, c("a", NA, "b")), "`y` must have no missing values")
  expect_error(cartr(x, c("a", "a", "a")), "`y` is constant")
  expect_error(cartr(x, c(2, 2, 2)), "`y` is constant")
  expect_error(cartr(x, y[1:2]), "one value per row")
  expect_error(cartr(x, y, w = c(1, -1, 1)), "`w` must be at least 0")
  expect_error(cartr(x, y, w = c(1, 0, 1)),
               "every class of `y` needs a row of positive weight")
  expect_error(cartr(x, y, prior = c(0.5, 0.6)), "sum to 1")
  expect_error(cartr(x, y, prior = c(u = 0.5, b = 0.5)),
               "the names of `prior` must be the classes")
  expect_error(cartr(x, y, loss = matrix(c(1, 1, 1, 0), 2)),
               "0 on its diagonal")
  expect_error(cartr(x, c(1, 2, 4), prior = c(0.5, 0.5)),
               "are for classes")
  expect_error(cartr(x, y, cp = -1), "`cp` must be at least 0")
  expect_error(cartr(x, y, maxdepth = 31), "between 0 and 30")
  expect_error(cartr(x, y, fold = 1), "`fold` must be from 2")
  expect_error(cartr(x, y, fold = c(1, 1, 3)), "at least two folds")
  expect_error(cartr(x, y, crit = "mse"), "crit")
  expect_error(cartr(x, y, newx = x[, 1, drop = FALSE]),
               "with the 2 columns of `x`")
  expect_error(cartr(list(1, 2), y), "numeric matrix or a data frame")
})
