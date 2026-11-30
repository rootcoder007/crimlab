# Print, plot and refusal branches of rskval(), prxaud(), the operations
# plots, the mosaic display, mfccx(), nbmix() and plncar().

test_that("rskval prints group differences, the paired test and bands", {
  set.seed(3)
  n <- 300
  g <- sample(c("a", "b"), n, TRUE)
  lp <- rnorm(n, -0.5)
  y <- rbinom(n, 1, stats::plogis(lp))
  p <- stats::plogis(1.4 * lp + 0.2)
  p2 <- stats::plogis(lp + rnorm(n, sd = 0.5))
  r <- rskval(p, y, grp = g, score2 = p2, cuts = c(0.2, 0.5))
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_true("difference of areas between groups:" %in% out)
  expect_true("score against score2, paired:" %in% out)
  expect_true("risk bands:" %in% out)
})

test_that("rskval's helpers: one group, an unpaired comparison", {
  expect_null(.rvdif(data.frame(grp = "all", auc = 0.7)))
  o <- .rvpair(NULL, NULL, NULL, NULL, "all", FALSE)
  expect_identical(o$grp, "all")
  expect_true(all(is.na(o[, -1L])))
})

prx <- function() {
  set.seed(4)
  n <- 120
  a <- rbinom(n, 1, 0.5)
  x <- cbind(prior = rpois(n, 1 + a), age = rnorm(n, 30, 8))
  y <- rbinom(n, 1, stats::plogis(-1 + 0.5 * x[, "prior"]))
  list(x = x, y = y, a = a)
}

test_that("prxaud refuses bad x and y and takes a cut", {
  d <- prx()
  expect_error(prxaud(data.frame(a = letters[1:3]), 1:3, 1:3),
               "`x` must be numbers")
  expect_error(prxaud(matrix("a", 2, 2), 1:2, 1:2), "`x` must be numbers")
  x2 <- d$x
  x2[1, 1] <- Inf
  expect_error(prxaud(x2, d$y, d$a), "`x` must be finite")
  x3 <- d$x
  colnames(x3) <- c("v", "v")
  expect_error(prxaud(x3, d$y, d$a), "distinct names")
  expect_error(prxaud(d$x, cbind(d$y, d$y), d$a), "`y` must be one outcome")
  r <- prxaud(unname(d$x), d$y, d$a, lrn = "logit", cut = 0.4,
              drop = list(1, 2, 1:2))
  expect_s3_class(r, "prxaud")
  expect_error(prxaud(d$x, d$y, d$a, lrn = "logit", drop = list(1.5)))
})

test_that("operations plots: staffing without tv, one group, EB only", {
  s <- erlstf(c(10, 30, 20, 5), mu = 2, tgt = 0.3, by = "pw")
  d <- drw(plot(s))
  expect_equal(d$y, c(s$tab$lam, s$tab$c * s$tab$mu))
  k <- crtrt(c(34, 12, 5, 20), c(24.1, 10.9, 8.5, 21.3),
             grp = c("u", "u", "v", "v"))
  dk <- drw(plot(k))
  expect_setequal(unique(dk$curve$series), c("critical u", "critical v"))
  e <- ebsafe(c(9, 11, 4, 3), c(5, 5, 5.5, 5.5), 0.3)
  de <- drw(plot(e))
  expect_equal(de$y, c(e$tab$eb, e$tab$obs, e$tab$pred))
})

test_that("the mosaic: unnamed tables, a palette, counts refused", {
  tab <- matrix(c(20, 5, 10, 15, 30, 2), 2)
  d <- .pmtile(tab)
  expect_setequal(d$row, c("1", "2"))
  expect_setequal(d$col, c("1", "2", "3"))
  wp <- c("none", "none", "knife", "gun", "none", "knife", "gun", "none",
          "gun", "none")
  fc <- c("hands", "hands", "CEW", "firearm", "CEW", "hands", "firearm",
          "hands", "CEW", "hands")
  r <- ctabx(wp, fc)
  r$tab <- unname(r$tab)
  m <- drw(plot(r, type = "mosaic", pal = "diverging"))
  expect_equal(sum(m$n), 10)
  r$tab[1, 1] <- -1
  expect_error(drw(plot(r, type = "mosaic")), "a mosaic needs counts")
})

test_that("mfccx plots its coefficients", {
  t <- (0:3999) / 8000
  x <- sin(2 * pi * 300 * t) + 0.3 * sin(2 * pi * 1200 * t)
  m <- mfccx(x, 8000, band = c(100, 3800))
  k <- keeps(plot(m))
  expect_false(k$visible)
  expect_identical(k$value, m)
})

test_that("nbmix checks y and maxit, takes exposure, notes no convergence", {
  set.seed(5)
  x <- runif(400)
  g <- runif(400) < 0.4
  y <- rnbinom(400, mu = ifelse(g, exp(3 + x), exp(0.2 + x)), size = 3)
  expect_error(nbmix(c(-1, y[-1]), x), "`y` must be whole numbers from 0")
  expect_error(nbmix(y, x, maxit = 0), "`maxit` must be one whole number")
  r <- nbmix(y, x, nstart = 2)
  r2 <- nbmix(y, x, expo = rep(2, 400), nstart = 2)
  # exposure 2 everywhere moves only the intercepts, by log 2
  expect_equal(r2$loglik, r$loglik, tolerance = 1e-8)
  i <- r$coef$term == "(Intercept)"
  expect_equal(r2$coef$est[i], r$coef$est[i] - log(2), tolerance = 1e-6)
  expect_equal(r2$coef$est[!i], r$coef$est[!i], tolerance = 1e-6)
  expect_error(nbmix(y, x, nstart = 1, maxit = 1),
               "information matrix is not positive definite at the fit")
  r4 <- nbmix(y, x, nstart = 1, maxit = 4)
  expect_false(r4$conv)
  out <- capture.output(print(r4))
  expect_identical(out[length(out)], "note: the optimiser did not converge")
})

test_that("plncar takes a listw, names columns and refuses bad input", {
  g <- expand.grid(r = 1:4, c = 1:4)
  w <- as.matrix(dist(g)) == 1
  set.seed(1)
  x1 <- rnorm(16)
  y <- rpois(16, 10 * exp(0.4 * x1))
  lw <- structure(list(neighbours = lapply(seq_len(16), function(i) {
    which(w[i, ])
  })), class = "listw")
  a <- plncar(y, cbind(x1), w, nsamp = 50, burn = 10)
  b <- plncar(y, cbind(x1), lw, nsamp = 50, burn = 10)
  expect_equal(a$coef, b$coef)
  expect_true("x1" %in% a$coef$term)
  expect_error(plncar(y, matrix("a", 16, 1), w), "`x` must be numeric")
  expect_error(plncar(y, NULL, matrix("a", 16, 16)), "`w` must be a matrix")
})
