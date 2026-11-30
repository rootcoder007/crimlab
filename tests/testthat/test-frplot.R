# plot and print methods of glsmch(), adhpmi(), lrdec() and bnet().

test_that("lrdec plot draws the three expected utility lines", {
  pdf(NULL)
  on.exit(dev.off())
  r <- lrdec(c(10, 1000, 1e5), prior = 0.01, alpha = 0.002, astar = 0.02)
  expect_s3_class(r, "lrdec")
  d <- plot(r)
  e <- d[d$series == "exclusion", ]
  expect_equal(e$y, 1 - 0.02 * e$x, tolerance = 1e-12)
  i <- d[d$series == "inconclusive", ]
  expect_equal(unique(i$y), 0.998)
  expect_equal(d$y[d$series == "identification"], d$x[d$series ==
                                                        "identification"],
    tolerance = testthat_tolerance())
  # printing is that of the plain list
  expect_identical(capture.output(print(r)), capture.output(print(unclass(r))))
})

test_that("bnet plot shows every node state", {
  pdf(NULL)
  on.exit(dev.off())
  st <- c("white", "blue")
  wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2), list(witness = st, cab = st))
  r <- bnet(list(cab = c(white = 0.62, blue = 0.38), witness = wit),
            ev = c(witness = "blue"))
  expect_s3_class(r, "bnet")
  d <- plot(r)
  expect_identical(d$label, c("cab: white", "cab: blue", "witness: white",
                          "witness: blue"))
  expect_equal(d$value[2], 0.38 * 0.7 / (0.38 * 0.7 + 0.62 * 0.2),
               tolerance = 1e-12)
})

test_that("adhpmi plot of degree hours", {
  pdf(NULL)
  on.exit(dev.off())
  r <- adhpmi(rep(16, 240), ldt = 1, req = c(3600, 1800))
  expect_s3_class(r, "adhpmi")
  d <- plot(r)
  expect_equal(d$y, r$adh$adh, tolerance = testthat_tolerance())
  expect_identical(capture.output(print(r)), capture.output(print(unclass(r))))
})

test_that("glsmch plot needs simulated match rates", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1)
  k <- matrix(rnorm(15, 5, 0.1), 5)
  r <- glsmch(k, k[1:3, ] + 0.01)
  expect_output(print(r))
  expect_s3_class(r, "glsmch")
  expect_error(plot(r), "rate")
  s <- glsmch(k, k[1:3, ] + 0.01,
              sim = list(v = diag(0.01, 3), nsim = 200, seed = 2))
  d <- plot(s)
  expect_equal(d$y, s$rate$rate, tolerance = testthat_tolerance())
  expect_true(all(d$lo >= 0 & d$hi <= 1))
})
