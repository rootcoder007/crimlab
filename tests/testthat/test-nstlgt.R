nldat <- function(n = 1200) {
  set.seed(3)
  x1 <- round(rnorm(n), 3)
  x2 <- round(rnorm(n), 3)
  lam <- c(0.4, 0.6)
  v <- cbind(0, 1 + 1.5 * x1 - x2, 0.5 - x1 + x2, -0.5 + x1 + x2)
  s1 <- exp(v[, 1] / lam[1]) + exp(v[, 2] / lam[1])
  s2 <- exp(v[, 3] / lam[2]) + exp(v[, 4] / lam[2])
  pr <- cbind(exp(v[, 1:2] / lam[1]) * s1^(lam[1] - 1),
              exp(v[, 3:4] / lam[2]) * s2^(lam[2] - 1)) /
    (s1^lam[1] + s2^lam[2])
  y <- apply(pr, 1, function(p) sample(c("a", "b", "c", "d"), 1, prob = p))
  list(y = y, x = data.frame(x1 = x1, x2 = x2))
}

# the nested logit likelihood written out for nests {a, b}, {c, d}
nlnll <- function(t, y, x) {
  v <- cbind(0, t[1] + t[2] * x$x1 + t[3] * x$x2,
             t[4] + t[5] * x$x1 + t[6] * x$x2,
             t[7] + t[8] * x$x1 + t[9] * x$x2)
  l <- exp(t[10:11])
  s1 <- exp(v[, 1] / l[1]) + exp(v[, 2] / l[1])
  s2 <- exp(v[, 3] / l[2]) + exp(v[, 4] / l[2])
  pr <- cbind(exp(v[, 1:2] / l[1]) * s1^(l[1] - 1),
              exp(v[, 3:4] / l[2]) * s2^(l[2] - 1)) / (s1^l[1] + s2^l[2])
  -sum(log(pr[cbind(seq_along(y), match(y, c("a", "b", "c", "d")))]))
}

test_that("nstlgt matches a direct maximisation of the nested logit", {
  d <- nldat()
  r <- nstlgt(d$y, d$x, nest = list(n1 = c("a", "b"), n2 = c("c", "d")))
  expect_true(r$conv)
  o <- optim(c(1, 1.5, -1, 0.5, -1, 1, -0.5, 1, 1, log(0.4), log(0.6)),
             nlnll, y = d$y, x = d$x,
             control = list(maxit = 30000, reltol = 1e-14))
  o <- optim(o$par, nlnll, y = d$y, x = d$x, method = "BFGS",
             control = list(reltol = 1e-14, maxit = 2000))
  expect_equal(r$loglik, -o$value, tolerance = 1e-8)
  expect_equal(c(r$coef$est, log(r$lambda$est)), o$par, tolerance = 1e-4)
  expect_identical(r$lambda$nest, c("n1", "n2"))
  expect_true(all(r$lambda$rum))
  expect_equal(r$lambda$t, (r$lambda$est - 1) / r$lambda$se,
      tolerance = testthat_tolerance())
  expect_equal(r$lr, 2 * (r$loglik - r$llmnl), tolerance = 1e-12)
  expect_equal(r$plr, pchisq(r$lr, 2, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  expect_equal(rowSums(r$prob), rep(1, 1200), tolerance = 1e-12)
  expect_identical(colnames(r$prob), c("a", "b", "c", "d"))
})

test_that("nstlgt with one-category nests is the multinomial logit", {
  d <- nldat(600)
  r <- nstlgt(d$y, d$x, nest = list("a"))
  expect_equal(nrow(r$lambda), 0L, tolerance = testthat_tolerance())
  expect_true(is.na(r$lr))
  expect_equal(r$loglik, r$llmnl, tolerance = testthat_tolerance())
  m <- mnlogt(data.frame(y = d$y, d$x), "y", c("x1", "x2"))
  expect_equal(r$loglik, m$fit[["loglik"]], tolerance = 1e-9)
  expect_equal(r$coef$est, m$coef$est, tolerance = 1e-5)
  # multinom() of nnet, stored in ref/nstlgt.txt by dev/ref/nstlgt.R
  f <- refget("nstlgt")
  expect_equal(sum(d$x), f$inp, tolerance = 1e-12, info = "inputs changed")
  expect_equal(r$loglik, f$ll, tolerance = 1e-6)
})

test_that("nstlgt common lambda, probabilities and refusals", {
  d <- nldat(600)
  r <- nstlgt(d$y, d$x, nest = list(n1 = c("a", "b"), n2 = c("c", "d")),
              common = TRUE)
  expect_identical(r$lambda$nest, "common")
  expect_equal(r$df, 1, tolerance = testthat_tolerance())
  b <- matrix(r$coef$est, 3)
  v <- cbind(0, cbind(1, d$x$x1, d$x$x2) %*% b)
  l <- r$lambda$est
  s1 <- exp(v[1, 1] / l) + exp(v[1, 2] / l)
  s2 <- exp(v[1, 3] / l) + exp(v[1, 4] / l)
  expect_equal(unname(r$prob[1, 2]),
               exp(v[1, 2] / l) * s1^(l - 1) / (s1^l + s2^l),
               tolerance = 1e-12)
  expect_error(nstlgt(d$y, d$x, nest = list(c("a", "b", "c", "d"))),
               "does not identify")
  expect_error(nstlgt(d$y, d$x, nest = list(c("a", "z"))), "`nest` must")
  expect_error(nstlgt(d$y, d$x, nest = list(c("a", "b"), "a")),
               "`nest` must")
  expect_error(nstlgt(c("a", "b", "a"), nest = list("a")), "3 categories")
  expect_error(nstlgt(d$y, nest = list("a"), ref = "q"), "`ref`")
  expect_output(print(r), "nested logit")
})
