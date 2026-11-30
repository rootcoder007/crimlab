# locqt(): references the values of the specification, the delta-method
# variance derived by hand, binom.test() for the exact limits, and a
# simulation of the multinomial variance.

lm3 <- matrix(c(30, 10, 5, 20, 40, 15, 10, 10, 60), 3, byrow = TRUE,
              dimnames = list(c("A", "B", "C"),
                              c("theft", "assault", "burglary")))

test_that("locqt: quotients and the delta interval", {
  q <- locqt(lm3)
  expect_output(print(q))
  expect_equal(unname(q$lq), matrix(c(2.222222, 0.740741, 0.277778,
                                      0.888889, 1.777778, 0.5,
                                      0.416667, 0.416667, 1.875), 3,
                                    byrow = TRUE), tolerance = 1e-6)
  ri <- rowSums(lm3)
  cj <- colSums(lm3)
  n <- sum(lm3)
  e <- outer(ri, cj) / n
  v <- 1 / lm3 - 1 / ri - outer(rep(1, 3), 1 / cj) - 1 / n +
    2 * lm3 / outer(ri, cj)
  expect_equal(q$tab$expd, as.vector(t(e)), tolerance = testthat_tolerance())
  expect_equal(q$tab$se, sqrt(as.vector(t(v))),
      tolerance = testthat_tolerance())
  # A, theft: sqrt(1/30 - 1/45 - 1/60 - 1/200 + 2 * 30 / (45 * 60))
  expect_equal(q$tab$se[1], 0.1080123, tolerance = 1e-6)
  z <- qnorm(0.975)
  expect_equal(q$tab$lo, q$tab$lq * exp(-z * q$tab$se),
      tolerance = testthat_tolerance())
  expect_equal(q$tab$hi, q$tab$lq * exp(z * q$tab$se),
      tolerance = testthat_tolerance())
  expect_identical(q$tab$area[1:3], rep("A", 3))
  expect_identical(q$tab$type[1:3], colnames(lm3))
  expect_false(any(q$tab$small))
  # the multinomial delta variance against a simulation
  set.seed(11)
  p <- as.vector(lm3) / n
  sims <- replicate(4000, {
    m <- matrix(rmultinom(1, 2000, p), 3)
    log(m[1, 1] / sum(m[1, ]) / (sum(m[, 1]) / 2000))
  })
  big <- locqt(lm3 * 2000 / n)
  expect_equal(sd(sims), big$tab$se[1], tolerance = 0.05)
  # an area that is the whole table: quotient 1, variance 0
  one <- locqt(matrix(c(3, 7), 1))
  expect_equal(one$tab$lq, c(1, 1), tolerance = testthat_tolerance())
  expect_equal(one$tab$se, c(0, 0), tolerance = testthat_tolerance())
})

test_that("locqt: zero cells, exact limits, ref and pop", {
  m <- lm3
  m[1, 3] <- 0
  q <- locqt(m)
  i <- which(q$tab$area == "A" & q$tab$type == "burglary")
  ex <- sum(m[1, ]) * sum(m[, 3]) / sum(m)
  expect_equal(q$tab$lq[i], 0, tolerance = testthat_tolerance())
  expect_equal(q$tab$lo[i], 0, tolerance = testthat_tolerance())
  expect_equal(q$tab$hi[i], -log(0.025) / ex, tolerance = testthat_tolerance())
  expect_true(is.na(q$tab$se[i]))
  # exact: Clopper-Pearson of n_ij / n_i. over the type's share
  x <- locqt(lm3, ci = "exact", level = 0.9)
  b <- binom.test(30, 45, conf.level = 0.9)$conf.int
  expect_equal(c(x$tab$lo[1], x$tab$hi[1]),
               as.vector(b) / (sum(lm3[, 1]) / sum(lm3)),
                   tolerance = testthat_tolerance())
  x0 <- locqt(m, ci = "exact")
  b <- binom.test(0, sum(m[1, ]))$conf.int
  expect_equal(x0$tab$hi[i], b[2] / (sum(m[, 3]) / sum(m)),
      tolerance = testthat_tolerance())
  # reference counts of an independent population
  rf <- c(theft = 500, assault = 300, burglary = 200)
  r <- locqt(lm3, ref = rf[c(3, 1, 2)])
  expect_equal(r$tab$lq[1], (30 / 45) / (500 / 1000),
      tolerance = testthat_tolerance())
  expect_equal(r$tab$se[1], sqrt(1 / 30 - 1 / 45 + 1 / 500 - 1 / 1000),
      tolerance = testthat_tolerance())
  expect_identical(r$base, "ref")
  # shares taken as known
  s <- locqt(lm3, ref = c(0.5, 0.3, 0.2))
  expect_equal(s$tab$lq[1], (30 / 45) / 0.5, tolerance = testthat_tolerance())
  expect_equal(s$tab$se[1], sqrt(1 / 30 - 1 / 45),
      tolerance = testthat_tolerance())
  # populations: ratio of rates
  pp <- c(A = 1000, B = 3000, C = 2500)
  r <- locqt(lm3, pop = pp)
  rate <- lm3 / pp
  expect_equal(unname(r$lq), unname(rate / outer(rep(1, 3),
                                                 colSums(lm3) / sum(pp))),
    tolerance = testthat_tolerance())
  expect_equal(r$tab$se[1], sqrt(1 / 30 - 1 / 60),
      tolerance = testthat_tolerance())
  x <- locqt(lm3, pop = pp, ci = "exact")
  b <- binom.test(30, 60)$conf.int
  expect_equal(x$tab$lo[1], b[1] / (1000 / 6500),
      tolerance = testthat_tolerance())
})

test_that("locqt: events, weights, missing labels, print, plot, errors", {
  ev <- data.frame(area = rep(rownames(lm3), rowSums(lm3)),
                   type = rep(rep(colnames(lm3), 3), as.vector(t(lm3))))
  a <- locqt(ev$area, ev$type)
  b <- locqt(lm3[, sort(colnames(lm3))])
  expect_equal(a$lq, b$lq, tolerance = testthat_tolerance())
  o <- sample(nrow(ev))
  expect_equal(locqt(ev$area[o], ev$type[o])$lq, a$lq,
      tolerance = testthat_tolerance())
  w <- locqt(rep(rownames(lm3), 3), rep(colnames(lm3), each = 3),
             w = as.vector(lm3))
  expect_equal(w$lq, b$lq, tolerance = testthat_tolerance())
  na <- locqt(c(ev$area, NA, "A"), c(ev$type, "theft", NA))
  expect_equal(na$miss, 2, tolerance = testthat_tolerance())
  expect_equal(na$lq, a$lq, tolerance = testthat_tolerance())
  f <- locqt(factor(ev$area), factor(ev$type))
  expect_equal(f$lq, a$lq, tolerance = testthat_tolerance())
  # a type without events has no quotient
  z <- cbind(lm3, none = 0)
  expect_true(all(is.na(locqt(z)$lq[, "none"])))
  expect_output(print(locqt(lm3)), "locqt: 3 areas by 3 types")
  pdf(NULL)
  plot(locqt(lm3))
  dev.off()
  errs("locqt", list(
    list("`area`", 1:3),
    list("`type`", c("a", "b"), "x"),
    list("`w`", c("a", "b"), c("x", "y"), w = 1),
    list("`w` goes with `type`", lm3, w = 1),
    list("`area`", -lm3),
    list("no events", lm3 * 0),
    list("not both", lm3, ref = 1:3, pop = 1:3),
    list("`ref`", lm3, ref = 1:2),
    list("`pop`", lm3, pop = c(A = 1, B = 2, Z = 3)),
    list("`ci`", lm3, ci = "wald"),
    list("`level`", lm3, level = 2)
  ))
})
