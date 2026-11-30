# Branches of the regression family left by the method tests: mnlogt()'s
# design checks and its guards against a singular information, mxlgt(),
# nstlgt(), mlvlgt() and qntreg() refusals and notes, and mtord().

test_that("mnlogt refuses designs with repeated column names", {
  d <- data.frame(y = c("a", "b", "c", "a", "b", "c"),
                  g = c("u", "v", "u", "v", "u", "v"),
                  gv = c(1, 2, 3, 1, 2, 4))
  expect_error(mnlogt(d, "y", c("g", "gv")), "`x` gives two columns named gv")
  d$l <- I(as.list(1:6))
  expect_error(mnlogt(d, "l", "gv"),
               "column `l` must be a factor, text or numbers")
  d2 <- data.frame(y = c("a", "b", "c", "a", "b", "c", "a", "b"),
                   z = c(1, 3, 2, 5, 4, 6, 8, 7))
  expect_error(suppressWarnings(mnlogt(d2, "y", "z",
                                       at = data.frame(z = NA))),
               "`at` has missing values")
})

test_that("qntreg's .mdlx refuses a frame with repeated names", {
  x <- data.frame(a = 1:6, a = c(2, 1, 4, 3, 6, 5), check.names = FALSE)
  expect_error(qntreg(c(1, 3, 2, 5, 4, 6), x, tau = 0.5, se = "iid"),
               "`x` has two columns named a")
})

test_that("mnlogt's guards: no improving step, singular information", {
  X <- cbind(1, c(-1, 0, 1, 2, -2, 3))
  yc <- c(0, 1, 0, 1, 1, 0)
  w <- rep(1, 6)
  B <- matrix(0, 2, 1)
  ll <- .mnlll(X, B, yc, w)
  g <- as.vector(crossprod(X, w * .mnlres(.mnlp(X, B)$p, yc)))
  # a step against the gradient never raises the log-likelihood
  h <- .mnlhalf(X, B, -1e6 * g, yc, w, ll)
  expect_identical(h$B, B)
  expect_identical(h$ll, ll)
  X2 <- cbind(1, X[, 2], X[, 2])
  k <- .mnlfit(X2, yc, w, 2L, 20L)
  expect_true(k$sing)
  expect_identical(k$iter, 1L)
  v <- .mnlvc(list(X = X2, w = w, yc = yc, g = NULL), k)
  expect_true(all(is.na(v)))
  expect_identical(dim(v), c(3L, 3L))
  expect_warning(m <- .mnlwrn(k, c("a", "b", "c"), 20L, "mnlogt"),
                 "not positive definite at step 1")
  expect_match(m, "a category has too few rows$")
})

test_that("mlvlgt's step and covariance guards", {
  A <- diag(c(1, -1))
  s <- .mlvstp(A, c(1, 1))
  # the diagonal is inflated by 1e-3, 1e-2, ..., 10 times itself: at 10
  # the matrix diag(11, 9) is the first positive definite one
  expect_equal(s, c(1 / 11, 1 / 9))
  v <- .mlvvc(diag(2))
  expect_true(all(is.na(v)))
  expect_identical(dim(v), c(2L, 2L))
})

test_that("mxlgt refuses missing y and a bad maxit, notes no convergence", {
  set.seed(2)
  n <- 120
  x <- data.frame(spd = rnorm(n), dark = rbinom(n, 1, 0.3))
  y <- sample(c("PDO", "inj", "KA"), n, TRUE)
  expect_error(mxlgt(c(NA, y[-1]), x, rand = "spd"),
               "`y` must have no missing values")
  expect_error(mxlgt(character(0), x, rand = "spd"),
               "`y` must have no missing values")
  expect_error(mxlgt(y, x, rand = "spd", maxit = 0.5),
               "`maxit` must be one whole number from 1")
  # one step leaves the information indefinite; ten leave it short of the
  # optimum
  expect_error(mxlgt(y, x, rand = "spd", ndraw = 10, maxit = 1),
               "information matrix is not positive definite at the fit")
  r <- mxlgt(y, x, rand = "spd", ndraw = 10, maxit = 10)
  expect_false(r$conv)
  out <- capture.output(print(r))
  expect_identical(out[length(out)], "note: the optimiser did not converge")
})

test_that("nstlgt checks its arguments and prints its notes", {
  set.seed(2)
  x <- runif(300)
  y <- sample(c("PDO", "C", "B", "AK"), 300, TRUE)
  nst <- list(minor = c("PDO", "C"))
  expect_error(nstlgt(c(NA, y[-1]), x, nest = nst),
               "`y` must have no missing values")
  expect_error(nstlgt(y, x, nest = list()), "`nest` must be a list")
  expect_error(nstlgt(y, x, nest = nst, common = NA),
               "`common` must be TRUE or FALSE")
  expect_error(nstlgt(y, x, nest = nst, maxit = 0),
               "`maxit` must be one whole number from 1")
  r <- nstlgt(y, x, nest = nst, ref = "PDO")
  # ref as a position among the sorted categories AK, B, C, PDO
  r4 <- nstlgt(y, x, nest = nst, ref = 4)
  expect_equal(r4$loglik, r$loglik)
  expect_false(all(r$lambda$rum))
  out <- capture.output(print(r))
  expect_true(any(grepl("^note: lambda above 1 is not consistent", out)))
  expect_error(nstlgt(y, x, nest = nst, ref = "PDO", maxit = 1),
               "information matrix is not positive definite at the fit")
  r1 <- nstlgt(y, x, nest = nst, ref = "PDO", maxit = 2)
  expect_false(r1$conv)
  out1 <- capture.output(print(r1))
  expect_identical(out1[length(out1)], "note: the optimiser did not converge")
})

test_that("qntreg prints iid errors and refuses a degenerate bootstrap", {
  y <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3)
  x <- data.frame(g = rep(0:1, each = 5))
  q <- qntreg(y, x, tau = 0.5, se = "iid")
  out <- capture.output(v <- withVisible(print(q)))
  expect_false(v$visible)
  expect_match(out[1], "for errors of one distribution \\(iid\\)$")
  # two clusters, the covariate their indicator: a sample that draws one
  # cluster twice has no variation in it
  expect_error(qntreg(y, x, tau = 0.5, nboot = 2, clus = rep(1:2, each = 5),
                      seed = 1),
               "fewer than two bootstrap samples have a design of full rank")
})

mtolines <- function() {
  # the trailing "" ends the text with a newline: see the FOUND list
  c(readLines(system.file("extdata", "mtosamp.csv", package = "crimlab")), "")
}

test_that("mtord prints, numbers repeated keys and refuses bad files", {
  m <- mtord(text = mtolines())
  out <- capture.output(v <- withVisible(print(m)))
  expect_false(v$visible)
  expect_match(out, paste0("^mtord: ", nrow(m$tab), " rows \\(",
                           m$nread, " read, ", m$n9999, " of year 9999"))
  expect_error(mtord(file.path(tempdir(), "no-such-file.csv")),
               "`file` must be the path of a file that exists")
  l <- mtolines()
  # the same section twice in a year, with the same station number
  expect_warning(md <- mtord(text = c(l[1:2], l[2], "")),
                 "more than one section")
  expect_identical(md$tab$key, c("90000+0.000/1#1", "90000+0.000/1#2"))
  b <- l[c(1:2, length(l))]
  b[2] <- sub("^90000,", "9x000,", b[2])
  expect_error(mtord(text = b), "column LHRS, data line 1: 9x000 is not")
  n9 <- l[c(1:2, length(l))]
  n9[2] <- sub(",2021,", ",9999,", n9[2])
  m9 <- mtord(text = n9, keep9999 = TRUE)
  expect_identical(m9$gaps, numeric(0))
  expect_identical(m9$n9999, 1L)
})
