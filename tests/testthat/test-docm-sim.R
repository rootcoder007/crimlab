# Simulators and rules checked against the formulas of their help.

test_that("hwksim() mean count matches the formula of its help", {
  nu <- 0.5
  eta <- 0.4
  b <- 2
  tt <- 20
  n <- vapply(1:400, function(s) {
    nrow(hwksim(c(a0 = log(nu), eta = eta, beta = b), tt, seed = s))
  }, 0)
  en <- nu * tt / (1 - eta) -
    nu * eta / (b * (1 - eta)^2) * (1 - exp(-b * (1 - eta) * tt))
  expect_lt(abs(mean(n) - en), 4 * sd(n) / 20)
  z <- hwksim(c(a0 = log(nu), eta = 0, beta = b), tt, seed = 1)
  expect_true(all(z$gen == 0))
})

test_that("dirsim() is gamma draws closed to the total", {
  a <- c(p = 2, q = 0.5, r = 4)
  set.seed(5)
  g <- matrix(rgamma(6 * 3, rep(a, each = 6)), 6)
  expect_equal(unname(dirsim(6, a, total = 100, seed = 5)),
               unname(g / rowSums(g) * 100), tolerance = 1e-12)
})

test_that("rndalc() blocks hold the arms in the ratio", {
  s <- rndalc(arms = c("x", "y"), ratio = c(2, 1), block = c(3, 6),
              strata = c(s1 = 31, s2 = 20), seed = 9)
  al <- s$alloc
  for (st in c("s1", "s2")) {
    a <- al[al$stratum == st, ]
    bl <- split(a$arm, a$block)
    full <- bl[-length(bl)]
    expect_true(all(vapply(full, function(v) {
      sum(v == "x") == 2 * sum(v == "y")
    }, TRUE)))
    expect_lte(abs(sum(a$arm == "x") - 2 * sum(a$arm == "y")), 2 * 6 / 3)
  }
})

test_that("svyqual() grades by the rule of its help", {
  cv <- c(8, 20, 40, 8, 8, NA)
  n <- c(120, 60, 30, 6, 40, 50)
  d <- c(900, 500, 300, 200, 45, 60)
  g <- ifelse(n < 10 | d < 50 | cv > 33.3, "unacceptable",
              ifelse(cv > 16.6, "marginal", "acceptable"))
  expect_identical(svyqual(cv, n, d), g)
})
