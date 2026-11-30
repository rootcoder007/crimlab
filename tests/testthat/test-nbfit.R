# nbfit(): naive Bayes against Bayes' rule written out, and e1071's
# posteriors (stored in ref/nbfit.txt).

set.seed(14)
nx <- data.frame(a = rnorm(60), g = factor(sample(c("u", "v", "w"), 60,
                                                  TRUE)))
ny <- factor(ifelse(nx$a + (nx$g == "u") + rnorm(60, sd = 0.5) > 0.5,
                    "yes", "no"))

test_that("posteriors follow Bayes' rule with independent columns", {
  f <- nbfit(nx, ny, laplace = 1)
  expect_output(print(f))
  i <- 7
  sc <- vapply(levels(ny), function(k) {
    r <- ny == k
    pg <- (sum(nx$g[r] == nx$g[i]) + 1) / (sum(r) + 3)
    log(mean(r)) + dnorm(nx$a[i], mean(nx$a[r]), sd(nx$a[r]), log = TRUE) +
      log(pg)
  }, FUN.VALUE = 0)
  expect_equal(unname(f$post[i, ]), unname(exp(sc) / sum(exp(sc))),
               tolerance = 1e-12)
  expect_equal(unname(f$tab$a[, "sd"]), as.numeric(tapply(nx$a, ny, sd)),
      tolerance = testthat_tolerance())
  expect_equal(predict(f, nx[1:3, ])$post, f$post[1:3, ],
      tolerance = testthat_tolerance())
})

test_that("nbfit agrees with e1071 away from its density floor", {
  # naiveBayes() of e1071, stored in ref/nbfit.txt by dev/ref/nbfit.R
  m <- refget("nbfit")
  expect_equal(sum(nx$a), m$inp, tolerance = 1e-12, info = "inputs changed")
  f <- nbfit(nx, ny)
  expect_equal(unname(f$post), m$post, tolerance = 1e-6)
})

test_that("nbfit refuses impossible input", {
  x <- data.frame(a = c(1, 1, 2, 3), b = c(1, 2, 3, 4))
  expect_error(nbfit(x, factor(c("p", "p", "q", "q"))),
               "column `a` is constant in class p")
  expect_error(nbfit(x, factor(c("p", "q", "q", "q"))), "class p has one row")
  f <- nbfit(nx, ny)
  expect_error(predict(f, data.frame(a = 0, g = factor("z"))),
               "category not seen")
  expect_output(print(f), "Naive Bayes")
})

test_that("the kept model forecasts as the fit, in R, lrprd() and JSON", {
  f <- nbfit(nx, ny, laplace = 1, newx = nx[1:9, ])
  expect_equal(f$ppost, f$post[1:9, ], tolerance = 0)
  g <- lrprd(f, nx[1:9, ])
  expect_identical(g$pred, f$pred)
  h <- lrprd(lrmdl(f), nx[1:9, ])
  expect_identical(h$pred, f$pred)
  expect_equal(h$prob, f$ppost, tolerance = 1e-14)
  expect_equal(unname(f$mdl$ncat), c(0, 3), tolerance = testthat_tolerance())
})
