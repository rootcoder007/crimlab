# The appendix 20A algorithm written out in plain R.
wp7iv <- function(ubm, rec, R, it, md, seed) {
  G <- length(ubm$w)
  M <- ncol(ubm$mu)
  st <- lapply(rec, function(x) {
    lp <- vapply(seq_len(G), function(g) {
      log(ubm$w[g]) + rowSums(dnorm(sweep(x, 2, ubm$mu[g, ]), 0,
                                    rep(sqrt(ubm$var[g, ]), each = nrow(x)),
                                    log = TRUE))
    }, FUN.VALUE = numeric(nrow(x)))
    ga <- exp(lp - apply(lp, 1, max))
    ga <- ga / rowSums(ga)
    list(n = colSums(ga), f = lapply(seq_len(G), function(g) {
      colSums(ga[, g] * sweep(x, 2, ubm$mu[g, ]))
    }))
  })
  set.seed(seed)
  tm <- matrix(rnorm(G * M * R), G * M, R)
  blk <- function(g) (g - 1) * M + seq_len(M)
  pst <- function(tm, s) {
    L <- diag(R)
    b <- numeric(R)
    for (g in seq_len(G)) {
      Tg <- tm[blk(g), , drop = FALSE]
      Si <- diag(1 / ubm$var[g, ], M)
      L <- L + s$n[g] * t(Tg) %*% Si %*% Tg
      b <- b + t(Tg) %*% Si %*% s$f[[g]]
    }
    Li <- solve(L)
    list(Li = Li, ph = drop(Li %*% b))
  }
  for (k in seq_len(it)) {
    ps <- lapply(st, pst, tm = tm)
    E <- lapply(ps, function(p) p$Li + tcrossprod(p$ph))
    for (g in seq_len(G)) {
      A <- Reduce(`+`, Map(function(s, e) s$n[g] * e, st, E))
      C <- Reduce(`+`, Map(function(s, p) tcrossprod(s$f[[g]], p$ph), st, ps))
      tm[blk(g), ] <- C %*% solve(A)
    }
    if (md) tm <- tm %*% t(chol(Reduce(`+`, E) / length(E)))
  }
  list(T = tm, iv = t(vapply(st, function(s) pst(tm, s)$ph,
      FUN.VALUE = numeric(ncol(tm)))))
}

test_that("ivtrn follows appendix 20A computed in plain R", {
  set.seed(11)
  rec <- lapply(1:6, function(j) {
    matrix(rnorm(60, rep(c(j %% 3, -j %% 2), each = 30)), 30)
  })
  ubm <- list(w = c(0.4, 0.6), mu = rbind(c(0, 0), c(1.5, -0.5)),
              var = rbind(c(1, 2), c(0.5, 1)))
  for (md in c(TRUE, FALSE)) {
    f <- ivtrn(ubm, rec, r = 2, maxit = 4, md = md, seed = 3)
    g <- wp7iv(ubm, rec, 2, 4, md, 3)
    expect_equal(f$T, g$T, tolerance = 1e-8)
    expect_equal(f$iv, g$iv, tolerance = 1e-8)
  }
  # new recordings are extracted with the trained T: the training ones
  # give back their own i-vectors
  f <- ivtrn(ubm, rec, r = 2, maxit = 4, new = rec[2:3], seed = 3)
  expect_no_error(drw(plot(f)))
  expect_equal(f$new, f$iv[2:3, ], tolerance = 1e-12)
  expect_output(print(f), "6 training recordings, 4 EM iterations")
  # zero iterations extract with the start
  z <- ivtrn(ubm, rec, r = 1, maxit = 0, seed = 3)
  expect_equal(z$T, wp7iv(ubm, rec, 1, 0, TRUE, 3)$T, tolerance = 1e-12)
})

test_that("ivtrn refuses a bad UBM or recordings", {
  rec <- list(matrix(rnorm(20), 10), matrix(rnorm(20), 10))
  ubm <- list(w = 1, mu = matrix(0, 1, 2), var = matrix(1, 1, 2))
  expect_error(ivtrn(list(w = 1), rec), "gmmubm")
  expect_error(ivtrn(ubm, rec[1]), "at least two")
  expect_error(ivtrn(ubm, list(rec[[1]], matrix(1, 3, 3))), "2 columns")
  bad <- ubm
  bad$var[1] <- 0
  expect_error(ivtrn(bad, rec), "positive variances")
})
