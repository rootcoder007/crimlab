# cnftab(): against the first table of Berk (2019, sec. 7.1), tables worked
# by hand, the formulas of the help page written out here, prop.test() for
# the Wilson limits, a bootstrap written here, edge cases and refusals.

# cases from a table of counts (rows actual, columns forecast)
cases <- function(n, lev = seq_len(nrow(n)) - 1) {
  i <- rep(row(n), n)
  j <- rep(col(n), n)
  list(y = lev[i], p = lev[j])
}
wil <- function(x, m, level = 0.95) {
  suppressWarnings(
    prop.test(x, m, conf.level = level, correct = FALSE)$conf.int[1:2]
  )
}
bk <- cases(matrix(c(12674, 99, 1536, 153), 2))

test_that("the book's table is reproduced", {
  r <- cnftab(bk$y, bk$p)
  expect_s3_class(r, "cnftab")
  expect_equal(unname(r$tab), matrix(c(12674, 99, 1536, 153), 2),
               ignore_attr = TRUE)
  # the values printed in the book and in the specification
  expect_equal(round(r$cls$cacc, 4), c(0.8919, 0.6071))
  expect_equal(round(r$cls$facc, 4), c(0.9922, 0.0906))
  expect_equal(round(r$pair$ratio, 3), 15.515)
  expect_equal(round(r$cls$use[2], 4), 0.1168)
  expect_equal(round(r$cls$base[2], 5), 0.01742)
  expect_equal(round(r$cls$ferr[1], 4), 0.0078)
  expect_equal(round(1 - r$cls$base[1], 4), 0.0174)
  # exact fractions
  expect_equal(r$cls$cacc, c(12674 / 14210, 153 / 252), tolerance = 1e-14)
  expect_equal(r$cls$facc, c(12674 / 12773, 153 / 1689), tolerance = 1e-14)
  expect_equal(r$pair$ratio, 1536 / 99, tolerance = 1e-14)
  # wrong forecasts per right one, and the ceiling 1 / (1 + r)
  expect_equal(r$cls$fpt, c(99 / 12674, 1536 / 153), tolerance = 1e-14)
  expect_equal(1 / (1 + r$cls$fpt), r$cls$facc, tolerance = 1e-14)
  # Berk and Hyatt (2015): two false positives per true positive, 0.333
  bh <- cnftab(rep(c(0, 1, 0), c(5, 3, 6)), rep(c(0, 1), c(5, 9)))
  expect_equal(bh$cls$fpt[2], 2, tolerance = testthat_tolerance())
  expect_equal(round(bh$cls$facc[2], 3), 0.333)
  expect_equal(r$cls$n, c(14210, 252), tolerance = testthat_tolerance())
  expect_equal(r$cls$nf, c(12773, 1689), tolerance = testthat_tolerance())
  expect_equal(r$cls$skill,
               1 - c(99 / 12773, 1536 / 1689) / c(252, 14210) * 14462,
               tolerance = 1e-13)
  expect_equal(r$sum$acc, 12827 / 14462, tolerance = 1e-14)
  expect_equal(r$sum$loss, 1635 / 14462, tolerance = 1e-14)
  expect_equal(r$sum$lossk, 252 / 14462, tolerance = 1e-14)
  expect_equal(r$sum$skill, 1 - 1635 / 252, tolerance = 1e-13)
  expect_null(r$dif)
  expect_identical(r$ci, "wilson")
})

test_that("Wilson limits are those of prop.test() and of the formula", {
  r <- cnftab(bk$y, bk$p, level = 0.9)
  cl <- r$cls
  expect_equal(c(cl$cacclo[1], cl$cacchi[1]), wil(12674, 14210, 0.9),
               tolerance = 1e-10)
  expect_equal(c(cl$cacclo[2], cl$cacchi[2]), wil(153, 252, 0.9),
               tolerance = 1e-10)
  expect_equal(c(cl$facclo[2], cl$facchi[2]), wil(153, 1689, 0.9),
               tolerance = 1e-10)
  expect_equal(c(cl$baselo[2], cl$basehi[2]), wil(252, 14462, 0.9),
               tolerance = 1e-10)
  expect_equal(c(cl$uselo[1], cl$usehi[1]), wil(12773, 14462, 0.9),
               tolerance = 1e-10)
  expect_equal(c(r$sum$acclo, r$sum$acchi), wil(12827, 14462, 0.9),
               tolerance = 1e-10)
  # the formula of the help page, literally
  z <- qnorm(0.95)
  x <- 153
  m <- 252
  f <- (x + z^2 / 2) / (m + z^2) +
    c(-1, 1) * z / (m + z^2) * sqrt(x * (m - x) / m + z^2 / 4)
  expect_equal(c(cl$cacclo[2], cl$cacchi[2]), f, tolerance = 1e-13)
  # the ratio: odds of the Wilson limits of n_ab / (n_ab + n_ba)
  w <- wil(1536, 1635, 0.9)
  expect_equal(c(r$pair$lo, r$pair$hi), w / (1 - w), tolerance = 1e-9)
  expect_true(all(is.nan(c(cl$skilllo, r$sum$losslo, r$sum$skillhi))))
})

test_that("it agrees with fair() on two classes", {
  set.seed(3)
  y <- rbinom(300, 1, 0.3)
  s <- plogis(rnorm(300, y))
  g <- sample(c("u", "v"), 300, TRUE)
  f <- fair(s, y, g, cut = 0.6)
  r <- cnftab(y, as.integer(s > 0.6), g)
  pos <- r$cls[r$cls$class == "1", ]
  neg <- r$cls[r$cls$class == "0", ]
  expect_equal(pos$cacc, f$met$tpr, tolerance = 1e-12)
  expect_equal(neg$cacc, f$met$tnr, tolerance = 1e-12)
  expect_equal(pos$facc, f$met$ppv, tolerance = 1e-12)
  expect_equal(neg$facc, f$met$npv, tolerance = 1e-12)
  expect_equal(neg$cerr, f$met$fpr, tolerance = 1e-12)
  expect_equal(pos$cacclo, f$lo$tpr, tolerance = 1e-10)
  expect_equal(pos$facchi, f$hi$ppv, tolerance = 1e-10)
  expect_equal(r$pair$ratio, f$cnt$fp / f$cnt$fn, tolerance = 1e-12)
})

test_that("three classes by hand, with a loss matrix", {
  n <- matrix(c(50, 4, 1, 10, 20, 5, 2, 6, 12), 3)
  d <- cases(n, c("lo", "mid", "hi"))
  l <- matrix(c(0, 2, 5, 1, 0, 2, 1, 1, 0), 3)
  r <- cnftab(factor(d$y, c("lo", "mid", "hi")), d$p, loss = l)
  expect_identical(r$lev, c("lo", "mid", "hi"))
  expect_equal(r$cls$cacc, c(50 / 62, 20 / 30, 12 / 18), tolerance = 1e-14)
  expect_equal(r$cls$facc, c(50 / 55, 20 / 35, 12 / 20), tolerance = 1e-14)
  expect_equal(r$cls$base, c(62, 30, 18) / 110, tolerance = 1e-14)
  expect_equal(r$cls$use, c(55, 35, 20) / 110, tolerance = 1e-14)
  expect_identical(paste(r$pair$a, r$pair$b), c("lo mid", "lo hi", "mid hi"))
  expect_equal(r$pair$ratio, c(10 / 4, 2 / 1, 6 / 5), tolerance = 1e-14)
  expect_equal(r$pair$nab, c(10, 2, 6), tolerance = testthat_tolerance())
  expect_equal(r$pair$nba, c(4, 1, 5), tolerance = testthat_tolerance())
  # the loss is 41: 4 times 2, 1 times 5, 10, 5 times 2, 2 and 6
  expect_equal(r$sum$loss, 41 / 110, tolerance = 1e-14)
  # one forecast for all: lo 30*2 + 18*5 = 150, mid 62 + 36 = 98,
  # hi 62 + 30 = 92
  expect_equal(r$sum$lossk, 92 / 110, tolerance = 1e-14)
  expect_equal(r$sum$skill, 1 - 41 / 92, tolerance = 1e-14)
  expect_equal(r$sum$err, 28 / 110, tolerance = 1e-14)
})

test_that("group differences have Newcombe limits", {
  na <- matrix(c(40, 10, 5, 15), 2)
  nb <- matrix(c(30, 6, 20, 24), 2)
  a <- cases(na)
  b <- cases(nb)
  y <- c(a$y, b$y)
  p <- c(a$p, b$p)
  g <- rep(c("a", "b"), c(70, 80))
  r <- cnftab(y, p, g)
  expect_named(r$tab, c("a", "b"))
  expect_identical(r$base, "a")
  d <- r$dif
  expect_true(all(d$group == "b"))
  one <- function(st, cl) d[d$stat == st & d$class == cl, ]
  newc <- function(x1, m1, x2, m2) {
    u <- wil(x1, m1)
    v <- wil(x2, m2)
    p1 <- x1 / m1
    p2 <- x2 / m2
    c(p1 - p2 - sqrt((p1 - u[1])^2 + (v[2] - p2)^2),
      p1 - p2 + sqrt((u[2] - p1)^2 + (p2 - v[1])^2))
  }
  # facc of class 1: b 24 / 44, a 15 / 20
  q <- one("facc", "1")
  expect_equal(q$est, 24 / 44 - 15 / 20, tolerance = 1e-14)
  expect_equal(c(q$lo, q$hi), newc(24, 44, 15, 20), tolerance = 1e-9)
  # cacc of class 0: b 30 / 50, a 40 / 45
  q <- one("cacc", "0")
  expect_equal(q$est, 30 / 50 - 40 / 45, tolerance = 1e-14)
  expect_equal(c(q$lo, q$hi), newc(30, 50, 40, 45), tolerance = 1e-9)
  q <- one("base", "1")
  expect_equal(c(q$est, q$lo, q$hi),
               c(30 / 80 - 25 / 70, newc(30, 80, 25, 70)), tolerance = 1e-9)
  # the other base group, by label and by position
  r2 <- cnftab(y, p, g, base = "b")
  r3 <- cnftab(y, p, g, base = 2)
  expect_equal(r2$dif, r3$dif, tolerance = testthat_tolerance())
  expect_equal(r2$dif$est, -d$est, tolerance = 1e-14)
  # factor, character and numeric groups, and the order of the cases
  gf <- factor(g, levels = c("b", "a"))
  r4 <- cnftab(y, p, gf)
  expect_identical(r4$base, "b")
  expect_equal(r4$dif$est, d$est * -1, tolerance = 1e-14)
  o <- sample(length(y))
  r5 <- cnftab(y[o], p[o], g[o])
  expect_equal(r5[c("cls", "pair", "sum", "dif")],
               r[c("cls", "pair", "sum", "dif")],
                   tolerance = testthat_tolerance())
  r6 <- cnftab(y, p, ifelse(g == "a", 1, 2))
  expect_equal(r6$dif$est, d$est, tolerance = testthat_tolerance())
})

test_that("the bootstrap is the multinomial resampling it documents", {
  n <- matrix(c(40, 10, 5, 15), 2)
  d <- cases(n)
  set.seed(11)
  old <- .Random.seed
  r <- cnftab(d$y, d$p, nboot = 400, seed = 7)
  expect_identical(.Random.seed, old)
  expect_identical(r$ci, "bootstrap")
  expect_equal(cnftab(d$y, d$p, nboot = 400, seed = 7)$cls, r$cls,
      tolerance = testthat_tolerance())
  # set.seed() fixes the draws when seed is NULL
  set.seed(5)
  a <- cnftab(d$y, d$p, nboot = 50)
  set.seed(5)
  b <- cnftab(d$y, d$p, nboot = 50)
  expect_equal(a$cls, b$cls, tolerance = testthat_tolerance())
  # with groups: each resampled apart, limits of the difference
  g <- rep(c("a", "b"), length.out = 70)
  rg <- cnftab(d$y, d$p, g, nboot = 200, seed = 1)
  expect_true(all(rg$dif$lo <= rg$dif$hi, na.rm = TRUE))
  expect_true(all(rg$dif$lo <= rg$dif$est + 0.2))
})

test_that("the bootstrap draws are R's own rmultinom() draws", {
  # R for Windows on arm64 is compiled with clang, which fuses a * b + c
  # into one rounding; crimlab's port of R's binomial sampler is compiled
  # with -ffp-contract=off (src/Makevars) so that its draws are the same
  # on every platform. Where R's own rbinom() fuses, a last-bit difference
  # can take an accept/reject step the other way, so R's draws, not
  # crimlab's, differ there.
  skip_on_os("windows", arch = "aarch64")
  n <- matrix(c(40, 10, 5, 15), 2)
  d <- cases(n)
  r <- cnftab(d$y, d$p, nboot = 400, seed = 7)
  # by hand: 400 multinomial tables with the generator set the same way
  set.seed(7L)
  dr <- rmultinom(400, 70, as.vector(n))
  q <- function(v) quantile(v[is.finite(v)], c(0.025, 0.975), names = FALSE)
  cacc1 <- dr[4, ] / (dr[2, ] + dr[4, ])
  expect_equal(c(r$cls$cacclo[2], r$cls$cacchi[2]), q(cacc1),
               tolerance = 1e-12)
  facc1 <- dr[4, ] / (dr[3, ] + dr[4, ])
  expect_equal(c(r$cls$facclo[2], r$cls$facchi[2]), q(facc1),
               tolerance = 1e-12)
  pi <- q(dr[3, ] / (dr[3, ] + dr[2, ]))
  expect_equal(c(r$pair$lo, r$pair$hi), pi / (1 - pi), tolerance = 1e-12)
  err <- (dr[2, ] + dr[3, ]) / 70
  lk <- pmin(dr[1, ] + dr[3, ], dr[2, ] + dr[4, ]) / 70
  expect_equal(c(r$sum$skilllo, r$sum$skillhi), q(1 - err / lk),
               tolerance = 1e-12)
  expect_equal(c(r$sum$losslo, r$sum$losshi), q(err), tolerance = 1e-12)
})

test_that("bootstrap and Wilson limits agree in a large sample", {
  r1 <- cnftab(bk$y, bk$p)
  r2 <- cnftab(bk$y, bk$p, nboot = 2000, seed = 3)
  expect_equal(r2$cls$cacclo, r1$cls$cacclo, tolerance = 0.01)
  expect_equal(r2$cls$facchi, r1$cls$facchi, tolerance = 0.02)
  expect_equal(r2$pair$lo, r1$pair$lo, tolerance = 0.03)
  expect_equal(r2$pair$hi, r1$pair$hi, tolerance = 0.03)
})

test_that("edge cases", {
  # one case
  r <- cnftab(1, 1)
  expect_equal(r$sum$acc, 1, tolerance = testthat_tolerance())
  expect_identical(r$lev, "1")
  expect_equal(nrow(r$pair), 0L, tolerance = testthat_tolerance())
  # constant forecast: a class never forecast has no forecasting accuracy
  r <- cnftab(c(0, 0, 1, 1), c(0, 0, 0, 0))
  expect_equal(r$cls$cacc, c(1, 0), tolerance = testthat_tolerance())
  expect_true(is.nan(r$cls$facc[2]))
  expect_true(is.nan(r$cls$fpt[2]))
  expect_equal(r$cls$facc[1], 0.5)
  expect_identical(r$pair$ratio, 0)
  expect_equal(r$sum$skill, 0, tolerance = testthat_tolerance())
  # no errors either way: the ratio is undefined; one way only: infinite
  expect_true(is.nan(cnftab(c(0, 1), c(0, 1))$pair$ratio))
  expect_identical(cnftab(c(0, 0, 1), c(0, 1, 1))$pair$ratio, Inf)
  # a class forecast but never observed
  r <- cnftab(c("a", "a", "b"), c("a", "c", "b"))
  expect_identical(r$lev, c("a", "b", "c"))
  expect_true(is.nan(r$cls$cacc[3]))
  expect_equal(r$cls$facc[3], 0, tolerance = testthat_tolerance())
  # logical and factor labels; labels sort as text, as in fair()
  r <- cnftab(c(TRUE, FALSE, TRUE), c(TRUE, TRUE, FALSE))
  expect_identical(r$lev, c("FALSE", "TRUE"))
  expect_identical(cnftab(c(10, 2, 2), c(2, 10, 2))$lev, c("10", "2"))
  expect_identical(
    cnftab(factor(c("z", "a"), c("z", "a")), c("a", "a"))$lev, c("z", "a")
  )
  # a group of one case
  r <- cnftab(c(0, 1, 1), c(0, 1, 0), c("a", "a", "b"))
  expect_equal(r$sum$n, c(2, 1), tolerance = testthat_tolerance())
  expect_output(print(r), "Group b")
  expect_output(print(cnftab(bk$y, bk$p)), "15.5152")
})

test_that("refusals name the argument", {
  expect_error(cnftab(c(0, NA), c(0, 1)), "cnftab: `y` must have no missing")
  expect_error(cnftab(c(0, 1), c(0, NA)), "`pred` must have no missing")
  expect_error(cnftab(numeric(0), numeric(0)), "`y` must hold at least one")
  expect_error(cnftab(c(0, 1), 1), "`pred` must have one value per case")
  expect_error(cnftab(c(0, 1), c(0, 1), c("a", NA)), "`grp` must have no")
  expect_error(cnftab(c(0, 1), c(0, 1), level = 1), "`level` must be strictly")
  expect_error(cnftab(c(0, 1), c(0, 1), nboot = -1), "`nboot`")
  expect_error(cnftab(c(0, 1), c(0, 1), nboot = 2.5), "whole number")
  expect_error(cnftab(c(0, 1), c(0, 1), loss = diag(2)), "0 on its diagonal")
  expect_error(cnftab(c(0, 1), c(0, 1), loss = matrix(0, 3, 3)),
               "2 x 2 matrix")
  expect_error(cnftab(c(0, 1), c(0, 1), c("a", "b"), base = "c"),
               "`base` must be one group")
  expect_error(cnftab(list(1), 1), "`y` must be a vector of labels")
  expect_error(cnftab(c(0, 1), c(0, 1), nboot = 5, seed = 1.5), "`seed`")
})
