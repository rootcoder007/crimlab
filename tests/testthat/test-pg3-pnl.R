# The definitions of the crcar() and gbtrj() help pages.

test_that("crcar() person and period summaries follow their definitions", {
  d <- data.frame(
    id = rep(1:3, each = 6), age = rep(14:19, 3),
    n = c(0, 1, 2, 0, 0, 0,  0, 0, 0, 0, 0, 0,  1, NA, 0, 3, 0, 2)
  )
  r <- crcar(d, id = "id", y = "n", time = "age", k = 2)
  p <- r$per
  expect_equal(p$onset, c(15, NA, 14), tolerance = testthat_tolerance())
  expect_equal(p$lastoff, c(16, NA, 19), tolerance = testthat_tolerance())
  expect_equal(p$gap, c(1, NA, 3), tolerance = testthat_tolerance())
  expect_equal(p$lambda, c(3 / 2, NA, 6 / 3), tolerance = testthat_tolerance())
  expect_identical(p$status, c("desisted", "never", "active"))
  ob <- !is.na(d$n)
  for (a in 14:19) {
    s <- ob & d$age == a
    row <- r$pop[r$pop$time == a, ]
    ev <- vapply(d$id[s], function(i) {
      any(d$n[d$id == i & d$age <= a & ob] > 0)
    }, FUN.VALUE = logical(1))
    expect_equal(row$n, sum(s), tolerance = testthat_tolerance())
    expect_equal(row$cum, mean(ev), tolerance = testthat_tolerance())
    expect_equal(row$rate, sum(d$n[s]) / sum(s),
        tolerance = testthat_tolerance())
  }
})

test_that("gbtrj() posteriors, entropy and bic follow their formulas", {
  set.seed(7)
  age <- 12:20
  d <- do.call(rbind, lapply(1:30, function(i) {
    data.frame(id = i, age = age,
               n = rpois(length(age), if (i <= 20) 0.2 else 3))
  }))
  r <- gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 1)
  tau <- as.matrix(r$post[c("p1", "p2")])
  expect_equal(rowSums(tau), rep(1, 30), tolerance = 1e-12)
  tl <- tau[tau > 0]
  expect_equal(unname(r$stat["entropy"]),
               1 - sum(-tl * log(tl)) / (30 * log(2)), tolerance = 1e-12)
  expect_equal(unname(r$stat["bic"]), unname(-2 * r$stat["loglik"] +
               r$stat["npar"] * log(30)), tolerance = 1e-12)
  g <- r$post$group
  expect_equal(r$groups$avepp,
               vapply(1:2, function(j) mean(tau[g == j, j]), FUN.VALUE = 0),
               tolerance = 1e-12)
  pp <- r$groups$avepp
  sh <- r$groups$share
  # 1 - avepp as the mean posterior of the other group (exact where avepp
  # rounds to 1, as here: 1 - pp would give Inf)
  qq <- vapply(1:2, function(j) mean(tau[g == j, 3 - j]), FUN.VALUE = 0)
  expect_equal(r$groups$occ, (pp / qq) / (sh / (1 - sh)),
               tolerance = 1e-12)
})
