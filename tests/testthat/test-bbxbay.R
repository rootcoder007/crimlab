# bbxbay(): grid posterior of the population rate of a beta-binomial
# examiner model.

bbdata <- function() {
  # three examiners, mated pairs only plus a few non-mated
  ex <- c(rep("a", 10), rep("b", 8), rep("c", 6), "a", "b", "c", "c")
  truth <- c(rep(TRUE, 24), rep(FALSE, 4))
  call <- c(rep("id", 7), rep("inc", 3), rep("id", 2), rep("excl", 6),
            rep("id", 5), "inc", "excl", "excl", "excl", "id")
  list(ex = ex, truth = truth, call = call)
}

# the marginal posterior of mu by quadrature, u = kappa / (1 + kappa)
bbref <- function(y, n) {
  lik <- function(mu, u) {
    k <- u / (1 - u)
    exp(sum(lbeta(y + mu * k, n - y + (1 - mu) * k) - lbeta(mu * k,
                                                          (1 - mu) * k)))
  }
  dm <- function(mu) {
    vapply(mu, function(m) {
      stats::integrate(function(u) vapply(u, function(v) lik(m, v), 0),
                       1e-6, 1 - 1e-9, rel.tol = 1e-8)$value
    }, 0)
  }
  z <- stats::integrate(dm, 1e-7, 1 - 1e-7, rel.tol = 1e-8)$value
  mean <- stats::integrate(function(m) m * dm(m), 1e-7, 1 - 1e-7,
                           rel.tol = 1e-8)$value / z
  med <- stats::uniroot(function(q) {
    stats::integrate(dm, 1e-7, q, rel.tol = 1e-8)$value / z - 0.5
  }, c(0.01, 0.99), tol = 1e-8)$root
  c(mean = mean, med = med)
}

test_that("bbxbay agrees with direct quadrature of the posterior", {
  d <- bbdata()
  r <- bbxbay(d$truth, d$call, d$ex, ngrid = 400)$tab
  expect_equal(r$truth, rep(c("mated", "nonmated"), each = 3),
      tolerance = testthat_tolerance())
  expect_equal(r$call, rep(c("excl", "id", "inc"), 2),
      tolerance = testthat_tolerance())
  m <- r[r$truth == "mated" & r$call == "id", ]
  expect_equal(c(m$x, m$n, m$nexam), c(14, 24, 3),
      tolerance = testthat_tolerance())
  expect_equal(m$raw, 14 / 24, tolerance = testthat_tolerance())
  ref <- bbref(c(7, 2, 5), c(10, 8, 6))
  expect_equal(m$mean, ref[["mean"]], tolerance = 2e-3)
  expect_equal(m$est, ref[["med"]], tolerance = 2e-3)
  expect_true(m$lo < m$est)
  expect_true(m$est < m$hi)
})

test_that("bbxbay is wider than the binomial when examiners differ", {
  ex <- rep(1:10, each = 30)
  x <- rep(c(2, 28), 5)
  call <- unlist(lapply(x, function(k) rep(c("id", "inc"), c(k, 30 - k))))
  truth <- rep(TRUE, 300)
  truth[1] <- FALSE
  r <- bbxbay(truth, call, ex)$tab
  m <- r[r$truth == "mated" & r$call == "id", ]
  cp <- stats::qbeta(c(0.025, 0.975), m$x + 0.5, m$n - m$x + 0.5)
  expect_gt(m$hi - m$lo, 3 * diff(cp))
})

test_that("bbxbay probabilities are in range and order-invariant", {
  d <- bbdata()
  r <- bbxbay(d$truth, d$call, d$ex)$tab
  expect_true(all(r$lo >= 0 & r$hi <= 1 & r$lo <= r$est & r$est <= r$hi))
  o <- rev(seq_along(d$ex))
  r2 <- bbxbay(d$truth[o], d$call[o], d$ex[o])$tab
  expect_equal(r, r2, tolerance = testthat_tolerance())
})

test_that("bbxbay refuses impossible inputs", {
  d <- bbdata()
  expect_error(bbxbay(d$truth, d$call), "examiner")
  expect_error(bbxbay(d$truth, d$call, d$ex, ngrid = 5), "ngrid")
  expect_error(bbxbay(d$truth, d$call, d$ex, level = 1), "level")
  expect_error(bbxbay(rep(TRUE, 28), d$call, d$ex), "non-mated")
})
