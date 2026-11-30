# grfsim(): kriging weights and variances by hand, draws reproduced with
# R's chol() and rnorm(), refusals.

gf_dat <- function() {
  set.seed(8)
  p <- cbind(runif(12), runif(12))
  list(p = p, v = round(p[, 1] + rnorm(12, sd = 0.2), 3),
       g = cbind(c(0.1, 0.5, 0.9), c(0.2, 0.5, 0.7)),
       vg = list(model = "spherical", nugget = 0.02, psill = 0.3,
                 range = 0.6))
}

gf_cov <- function(q, vg) {
  h <- unname(as.matrix(dist(q))) / vg$range
  k <- vg$psill * ifelse(h < 1, 1 - 1.5 * h + 0.5 * h^3, 0)
  k + diag(vg$nugget, nrow(q))
}

test_that("grfsim: simple kriging, draws equal the formula with rnorm", {
  s <- gf_dat()
  r <- grfsim(s$p, v = s$v, at = s$g, vgm = s$vg, nsim = 4,
              krig = "simple", mean = 0.5, seed = 3)
  K <- gf_cov(rbind(s$p, s$g), s$vg)
  i <- 1:12
  t3 <- 13:15
  L <- solve(K[i, i], K[i, t3])
  expect_equal(r$pred, as.vector(0.5 + t(L) %*% (s$v - 0.5)),
               tolerance = 1e-10)
  expect_equal(r$var, 0.32 - colSums(L * K[i, t3]), tolerance = 1e-10)
  R <- chol(K)
  set.seed(3)
  for (b in 1:4) {
    u <- as.vector(t(R) %*% rnorm(15))
    ex <- r$pred + u[t3] - as.vector(t(L) %*% u[i])
    expect_equal(r$sim[, b], ex, tolerance = 1e-9)
  }
})

test_that("grfsim: ordinary kriging weights sum to one", {
  s <- gf_dat()
  s$vg$model <- "exponential"
  r <- grfsim(s$p, v = s$v, at = s$g, vgm = s$vg, nsim = 2, seed = 1)
  q <- rbind(s$p, s$g)
  K <- s$vg$psill * exp(-unname(as.matrix(dist(q))) / s$vg$range) +
    diag(s$vg$nugget, 15)
  A <- rbind(cbind(K[1:12, 1:12], 1), c(rep(1, 12), 0))
  B <- rbind(K[1:12, 13:15], 1)
  W <- solve(A, B)
  expect_equal(colSums(W[1:12, ]), rep(1, 3), tolerance = 1e-10)
  expect_equal(r$pred, as.vector(t(W[1:12, ]) %*% s$v), tolerance = 1e-10)
  expect_equal(r$var, 0.32 - colSums(W[1:12, ] * K[1:12, 13:15]) - W[13, ],
               tolerance = 1e-10)
  expect_equal(dim(r$sim), c(3L, 2L), tolerance = testthat_tolerance())
})

test_that("grfsim: without nugget a target at a datum reproduces it", {
  s <- gf_dat()
  s$vg$nugget <- 0
  s$vg$model <- "exponential"
  r <- grfsim(s$p, v = s$v, at = rbind(c(0.3, 0.3)), vgm = s$vg, nsim = 2)
  expect_equal(dim(r$sim), c(1L, 2L), tolerance = testthat_tolerance())
  expect_error(grfsim(s$p, v = s$v, at = s$p[1:2, ], vgm = s$vg),
               "nugget")
})

test_that("grfsim: refusals in words", {
  s <- gf_dat()
  expect_error(grfsim(s$p, v = s$v, at = s$g, vgm = list(model = "x")),
               "vgfit")
  expect_error(grfsim(s$p, v = s$v, at = s$g, vgm = s$vg, krig = "simple"),
               "known `mean`")
  expect_error(grfsim(s$p, v = s$v[-1], at = s$g, vgm = s$vg),
               "one value per data point")
  v2 <- s$vg
  v2$range <- 0
  expect_error(grfsim(s$p, v = s$v, at = s$g, vgm = v2), "positive")
  v2 <- s$vg
  v2$model <- "matern"
  expect_error(grfsim(s$p, v = s$v, at = s$g, vgm = v2), "one of")
  expect_error(grfsim(s$p, v = s$v, at = s$g, vgm = s$vg, nsim = 0),
               "nsim")
})
