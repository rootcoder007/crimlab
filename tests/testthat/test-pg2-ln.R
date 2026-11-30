# The formulas of the help pages of R/lnkpr.R, R/lnroc.R, R/locqt.R and
# R/lrc.R, computed from their definitions in plain R and compared with the
# functions.

test_that("lnkpr() Jaccard similarity and distance AUC", {
  set.seed(7)
  n <- 30
  x <- runif(n)
  y <- runif(n)
  t <- runif(n, 0, 100)
  s <- rep(c("a", "b", "c"), each = 10)
  x[s == "a"] <- x[s == "a"] / 5
  mo <- matrix(rbinom(n * 4, 1, 0.5), n, 4)
  r <- lnkpr(x, y, t, s, mo)
  p <- r$pairs
  a <- mo[p$i, , drop = FALSE]
  b <- mo[p$j, , drop = FALSE]
  u <- rowSums(a | b)
  jac <- ifelse(u > 0, rowSums(a & b) / u, 0)
  expect_equal(p$jac, jac, tolerance = 1e-14)
  l <- p$linked == 1
  rk <- rank(-p$dist)
  n1 <- sum(l)
  n0 <- sum(!l)
  auc <- (sum(rk[l]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  expect_equal(r$auc[["dist"]], auc, tolerance = 1e-12)
})

test_that("lnroc() rates and lnsize() effective sizes", {
  tp <- c(1, 1, 1, 1, 0, 0, 0, 0)
  pick <- c("suspect", "suspect", "filler", "none", "suspect", "filler",
            "none", "none")
  conf <- c(90, 60, 80, 50, 70, 40, 30, 20)
  r <- lnroc(tp, pick, conf)
  roc <- r$roc
  h <- vapply(roc$conf, function(c) {
    sum(tp == 1 & pick == "suspect" & conf >= c) / 4
  }, 0)
  f <- vapply(roc$conf, function(c) {
    sum(tp == 0 & pick == "suspect" & conf >= c) / 4
  }, 0)
  expect_equal(roc$hr, h, tolerance = testthat_tolerance())
  expect_equal(roc$far, f, tolerance = testthat_tolerance())
  ch <- c(1, 1, 1, 2, 2, 3, 4, 4, 4, 4, 0)
  z <- lnsize(ch, k = 5, susp = 4)
  o <- tabulate(ch[ch > 0], 5)
  m <- sum(o)
  ka <- sum(o > 0)
  ea <- m / ka
  expect_equal(z$stat[["esize"]], ka - sum(abs(o[o > 0] - ea)) / (2 * ea),
               tolerance = 1e-12)
  expect_equal(z$stat[["etr"]], 1 / sum((o / m)^2), tolerance = 1e-12)
  expect_equal(z$stat[["fsize"]], 11 / 4, tolerance = testthat_tolerance())
  expect_equal(z$stat[["pbin"]],
               stats::pbinom(3, m, 1 / 5, lower.tail = FALSE),
               tolerance = 1e-12)
})

test_that("locqt() quotient and delta variance", {
  area <- rep(c("A", "B", "B", "C"), c(10, 15, 5, 20))
  type <- rep(c("x", "y", "x", "y"), c(10, 15, 5, 20))
  q <- locqt(area, type)
  tab <- table(area, type)
  n <- sum(tab)
  e <- outer(rowSums(tab), colSums(tab)) / n
  lq <- tab / e
  r <- q$tab[q$tab$area == "B" & q$tab$type == "x", ]
  expect_equal(r$lq, lq["B", "x"], tolerance = 1e-12)
  s2 <- 1 / 5 - 1 / 20 - 1 / 15 - 1 / 50 + 2 * 5 / (20 * 15)
  z <- stats::qnorm(0.975)
  expect_equal(r$lo, lq["B", "x"] * exp(-z * sqrt(s2)), tolerance = 1e-12)
})

test_that("lrcce() mean group long-run effect", {
  b <- data.frame(x = c(0.2, 0.3, 0.1, 0.4), L1.y = c(0.5, 0.4, 0.6, 0.2))
  r <- lrcce(b, "x")
  th <- b$x / (1 - b$L1.y)
  tab <- r[r$term == "theta" | r$term == "x", ][1, ]
  expect_equal(tab$est, mean(th), tolerance = 1e-12)
  expect_equal(tab$se, sqrt(sum((th - mean(th))^2) / (4 * 3)),
               tolerance = 1e-12)
})
