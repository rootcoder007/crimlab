# Branches of the plotm.R methods left by test-plotm.R: default labels,
# ratio importances, centred-logit profiles, unnamed columns and the
# unweighted balance histograms; and the rgsl() and rotcov() methods.

test_that("plot.svymx labels the axis Estimate without a statistic", {
  set.seed(1)
  sv <- data.frame(region = rep(c("north", "south"), each = 20),
                   block = rep(1:8, each = 5),
                   victim = stats::rbinom(40, 1, 0.3),
                   w = stats::runif(40, 50, 150))
  s <- svymx(sv$victim, sv$w, sv$region, sv$block, stat = "prop")
  s$stat <- NULL
  d <- drw(plot(s))
  expect_identical(d$hi, s$est$hi)
})

test_that("explanation plots: ratio, clogit and unnamed columns", {
  set.seed(10)
  x <- cbind(a = rnorm(40), b = rnorm(40))
  y <- as.numeric(x[, 1] + rnorm(40) > 0)
  f <- function(m) stats::plogis(m[, "a"])
  im <- xpimp(x, f, y, nrep = 3, ratio = TRUE)
  d <- drw(plot(im))
  expect_true(all(c("label", "est") %in% names(d)))
  expect_setequal(d$label, c("a", "b"))
  pd <- xppdp(x, f, "a", grid = 4, scale = "clogit")
  expect_s3_class(drw(plot(pd)), "data.frame")
  xu <- unname(x)
  fu <- function(m) stats::plogis(m[, 1])
  sh <- drw(plot(xpshap(xu, fu, newx = xu[1:2, ], nsamp = 5)))
  expect_true(all(c("x1", "x2") %in% sh$label))
  ep <- drw(plot(enpath(xu, y, nlam = 5)))
  expect_setequal(unique(ep$path$term), c("x1", "x2"))
})

test_that("smdbal histograms without weights, and the data checks", {
  set.seed(11)
  x <- cbind(a = rnorm(40), b = rnorm(40))
  d <- as.numeric(x[, 1] + rnorm(40) > 0)
  b <- smdbal(x, d)
  h <- drw(plot(b, type = "hist", data = list(x = x, d = d)))
  s <- h[h$var == "a" & h$arm == "control", ]
  expect_equal(sum(s$dens * (s$hi - s$lo)), 1, tolerance = 1e-12)
  expect_error(drw(plot(b, type = "hist", data = list(x = x, d = d + 1))),
               "`data` must hold `x`")
  # columns named by the balance table when the counts agree
  h2 <- drw(plot(b, type = "hist", data = list(x = unname(x), d = d)))
  expect_setequal(unique(h2$var), unique(h$var))
})

test_that("rgsl plots the merge distances and the clusters", {
  b <- matrix(FALSE, 20, 20)
  for (i in seq(3, 11, 4)) for (j in seq(3, 11, 4)) b[i, j] <- TRUE
  b[14:18, 14:18] <- TRUE
  g <- rgsl(b)
  k <- keeps(plot(g))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, g)
})

test_that("rotcov prints cover with and without a need", {
  r <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
              off = c(0, 7, 0, 7))
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_match(out[1], "^rotcov: pattern 11001110011000 over 14 days")
  expect_match(out[2], "^cover by hour of day, min to max:")
  expect_length(out, 2L)
  r2 <- rotcov(runs = c(5, 2), len = 8, start = 8, off = 0:4, size = 2,
               need = 8)
  out2 <- capture.output(print(r2))
  expect_match(out2[3], "^staff-hours a week short:")
})
