# The refusals of the scaling kernels (src/smx.cpp): each bad argument is
# named in the message the user sees.

test_that("smxcmp and smxsim refuse bad dissimilarities, weights and options", {
  D <- as.matrix(dist(1:5))
  w <- matrix(1, 5, 5)
  w[1, 2] <- -1
  d <- D
  d[1, 2] <- 9
  dn <- D
  dn[1, 2] <- dn[2, 1] <- -1
  expect_error(smxcmp(D[1:4, ], nstart = 1), "`D` must be square")
  expect_error(smxcmp(D, w = matrix(1, 3, 3), nstart = 1), "`w` of its size")
  expect_error(smxcmp(D, w = w, nstart = 1), "finite non-negative weights")
  expect_error(smxcmp(d, nstart = 1), "must be symmetric")
  expect_error(smxcmp(dn, nstart = 1), "finite non-negative dissimilarities")
  expect_error(smxcmp(D[1, 1, drop = FALSE], nstart = 1), "two rows at least")
  expect_error(smxcmp(D, nstart = 1:5), "one per method")
  expect_error(smxcmp(D, methods = c("smacof", "smacof"), nstart = 1),
               "distinct names")
  expect_error(smxcmp(D, p = 0.5, nstart = 1), "at least 1")
  expect_error(smxcmp(D, nstart = 1, maxit = 0), "`maxit` must be")
  expect_error(smxsim(n = 5, nstart = 1, smooth = -1), "`smooth` must be")
  expect_error(smxsim(n = 5, p = 3, methods = "tunnel", nstart = 1),
               "1 <= `p` <= 2")
})

test_that("smacf, smunf, udscl, asymds, shpfit and losord refuse bad input", {
  D <- as.matrix(dist(1:5))
  expect_error(smacf(D, w = matrix(1, 3, 3)), "`w` must be a 5 by 5 matrix")
  expect_error(smacf(D, cons = cbind(1:5, 1)), "column 2 is constant")
  expect_error(smunf(matrix(c(1, NA, NA, NA), 2)), "no observed dissimilarity")
  dn <- D
  dn[1, 2] <- -1
  expect_error(smunf(dn), "finite non-negative dissimilarities \\(NA")
  expect_error(smunf(matrix(1, 2, 2), type = "interval"),
               "must not be constant")
  expect_error(udscl(D, w = matrix(0, 5, 5)),
               "positive weight off the diagonal")
  expect_error(udscl(D[1:4, ]), "square matrix with two rows")
  P <- matrix(1:16, 4)
  P[1, 2] <- NA
  expect_error(asymds(P), "NA only on the diagonal")
  expect_error(shpfit(cbind(1:2, 1:2)), "three rows")
  expect_error(losord(matrix(1:4, 2)), "two rows \\(individuals\\)")
})
test_that("the scaling kernels refuse what they cannot fit", {
  X <- cbind(c(0, 1, 3, 4, 6), c(1, 0, 2, 5, 3))
  D5 <- as.matrix(dist(X))
  w <- matrix(1, 5, 5)
  expect_error(
    corran(matrix(1:2, 1)),
    "`tbl` must be a table of two rows and two co", fixed = TRUE
  )
  expect_error(
    corran(cbind(1:3, 0, 2:4)),
    "`tbl` column 2 is all zero: it has no profil", fixed = TRUE
  )
  expect_error(
    corran(outer(1:3, 1:3)),
    "`tbl` has independent rows and columns exact", fixed = TRUE
  )
  expect_error(
    webip(X[1:2, ], D5[1:2, 1:2]),
    "`X` must have three rows (cases) at least.", fixed = TRUE
  )
  expect_error(
    webip(X, -D5),
    "`D` must hold finite non-negative dissimilar", fixed = TRUE
  )
  expect_error(
    webip(X, D5, mass = 1:3),
    "`mass` must be NULL or 5 non-negative number", fixed = TRUE
  )
  expect_error(
    webip(X, D5, mass = c(-1, 1, 1, 1, 1)),
    "`mass` must hold non-negative numbers.", fixed = TRUE
  )
  expect_error(
    webip(X, D5, mass = rep(0, 5)),
    "`mass` must not be all zero.", fixed = TRUE
  )
  expect_error(
    webip(X, D5 * 0),
    "`D` must not be all zero.", fixed = TRUE
  )
  expect_error(
    vecunf(matrix(1:3, 1)),
    "`P` must have two rows (objects) at least.", fixed = TRUE
  )
  expect_error(
    vecunf(matrix(c(1, 2, 3, 2, 4, 6), 3), xs = cbind(1:3, 2 * (1:3))),
    "`xs` must have columns that are not collinea", fixed = TRUE
  )
  expect_error(
    smxtnl(D5[1:4, ], ntun = 1),
    "`D` must be square (at least 2 objects) and", fixed = TRUE
  )
  expect_error(
    smxtnl(D5, w = replace(w, 2, -1), ntun = 1),
    "`w` must hold finite non-negative weights.", fixed = TRUE
  )
  expect_error(
    smxtnl(D5, w = replace(w, 2, 2), ntun = 1),
    "`D` and `w` must be symmetric.", fixed = TRUE
  )
  expect_error(
    srf3d(1:3, 1:3, matrix(1:9, 3), px = 1, py = 1:2),
    "`px` and `py` must have one length.", fixed = TRUE
  )
  expect_error(
    srf3d(1:3, 1:3, matrix(1:9, 3), zlim = c(2, 1)),
    "`zlim` must be two increasing numbers.", fixed = TRUE
  )
  expect_error(
    srf3d(1:3, 1:3, matrix(NA_real_, 3, 3)),
    "`z` must hold a finite value.", fixed = TRUE
  )
  expect_error(
    smxsrf(X, D5[1:4, 1:4]),
    "`X` must have two columns and `D` be its n b", fixed = TRUE
  )
  expect_error(
    smxsrf(X, D5, ngrid = 1000),
    "`eps` must be given and `ngrid` at most 401.", fixed = TRUE
  )
  expect_error(
    smxcrv(n = 1e+06),
    "`n` must be at most 100001.", fixed = TRUE
  )
  expect_error(
    shpsrf(X, rot = diag(3)),
    "`rot` must be 2 by 2, `w` and `x0` two numbe", fixed = TRUE
  )
  expect_error(
    losgeo(X[1, , drop = FALSE], X),
    "`V` and `C` must have two columns, two rows", fixed = TRUE
  )
  expect_error(
    mdsbt(matrix(1:4, 2)),
    "`V` must have two respondents (rows) and thr", fixed = TRUE
  )
  expect_error(
    mdsbt(matrix(c(1:5, Inf), 2)),
    "`V` must hold finite numbers or NA.", fixed = TRUE
  )
  expect_error(
    gproc(list(X, X * NA)),
    "`X` must hold finite numbers with no missing", fixed = TRUE
  )
  expect_error(
    gproc(list(X, matrix(1, 5, 2))),
    "configuration 2 has all its points at one pl", fixed = TRUE
  )
})
