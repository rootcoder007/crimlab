# cfair(): the map's worked example (X = 1 + 2A + U, f = plogis(-2 + X)),
# path-specific changes on a two-mediator chain computed by hand, a
# function score against coefficients, and the refusals.

cd <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))

test_that("cfair: the worked example", {
  r <- cfair(cd, list(x = "g"), "g", c("(const)" = -2, x = 1),
             link = "logit")
  expect_s3_class(r, "cfair")
  expect_equal(unname(r$coef$x), c(1, 2), tolerance = 1e-12)
  expect_equal(r$cfdata$x, c(2.5, 3, 3.5, 0.5, 1, 1.5), tolerance = 1e-12)
  hand <- plogis(-2 + cd$x) - plogis(-2 + cd$x + 2 * (1 - 2 * cd$g))
  expect_equal(r$rows$diff, hand, tolerance = 1e-12)
  expect_equal(r$rows$diff[1:3], c(-0.440034, -0.462117, -0.440034),
               tolerance = 1e-5)
  expect_equal(r$sum$mean[1], 0, tolerance = 1e-12)
  expect_equal(r$sum$meanabs[1], mean(abs(hand)), tolerance = 1e-12)
  expect_equal(r$sum$maxabs, rep(max(abs(hand)), 3), tolerance = 1e-12)
  expect_identical(r$sum$group, c("all", "0", "1"))
  expect_equal(r$sum$share, c(1, 1, 1), tolerance = testthat_tolerance())
  expect_identical(r$rows$to, as.character(1 - cd$g))
  expect_output(print(r), "cfair: 6 rows, model order x")
  # the same score as a function: same answer
  rf <- cfair(cd, list(x = "g"), "g", function(z) plogis(-2 + z$x))
  expect_equal(rf$rows, r$rows, tolerance = 1e-14)
})

test_that("cfair: path-specific changes on a chain", {
  set.seed(2)
  n <- 60
  g <- rep(c("p", "q"), n / 2)
  u1 <- rnorm(n)
  u2 <- rnorm(n)
  z <- rnorm(n)
  v1 <- 1 + (g == "q") + 0.5 * z + u1
  v2 <- v1 + 2 * (g == "q") + u2
  dd <- data.frame(g, z, v1, v2)
  dag <- list(v1 = c("g", "z"), v2 = c("v1", "g"))
  b1 <- coef(lm(v1 ~ g + z))[2]
  b2 <- coef(lm(v2 ~ v1 + g))
  s <- ifelse(g == "p", 1, -1)
  f <- c(v2 = 1)
  all <- cfair(dd, dag, "g", f)
  expect_equal(all$rows$diff, -s * (b2["gq"] + b2["v1"] * b1),
               tolerance = 1e-10, ignore_attr = TRUE)
  p2 <- cfair(dd, dag, "g", f, paths = "v2")
  expect_equal(p2$rows$diff, -s * b2["gq"], tolerance = 1e-10,
               ignore_attr = TRUE)
  p1 <- cfair(dd, dag, "g", f, paths = "v1")
  expect_equal(p1$rows$diff, rep(0, n), tolerance = testthat_tolerance())
  # a score reading the group directly: only the path a -> f with "g"
  fg <- function(x) x$v2 + 0.7 * (x$g == "q")
  pg <- cfair(dd, dag, "g", fg, paths = "g")
  expect_equal(pg$rows$diff, -s * 0.7, tolerance = 1e-12)
  expect_identical(all$order, c("v1", "v2"))
  ro <- cfair(dd[n:1, ], dag, "g", f)
  expect_equal(ro$rows$diff, rev(all$rows$diff), tolerance = 1e-12)
})

test_that("cfair: three groups, bootstrap, missing values", {
  set.seed(6)
  n <- 90
  g <- factor(sample(c("a", "b", "c"), n, TRUE))
  x <- rnorm(n) + 1.5 * (g == "b") - (g == "c")
  dd <- data.frame(g, x)
  r <- cfair(dd, list(x = "g"), "g", c(x = 2), to = "a")
  b <- coef(lm(x ~ g))
  hand <- 2 * (b["gb"] * (g == "b") + b["gc"] * (g == "c"))
  hand[g == "a"] <- NA
  expect_equal(r$rows$diff, unname(hand), tolerance = 1e-10)
  expect_identical(r$sum$n, c(sum(g != "a"), 0L, sum(g == "b"),
                              sum(g == "c")))
  expect_error(cfair(dd, list(x = "g"), "g", c(x = 2)), "`to` must be given")
  r1 <- cfair(dd, list(x = "g"), "g", c(x = 2), to = "a", nboot = 40,
              seed = 1)
  expect_identical(r1$boot, cfair(dd, list(x = "g"), "g", c(x = 2),
                                  to = "a", nboot = 40, seed = 1)$boot)
  expect_identical(r1$boot$stat, c("mean", "meanabs"))
  dn <- rbind(dd, data.frame(g = "a", x = NA))
  expect_error(cfair(dn, list(x = "g"), "g", c(x = 2), to = "a"), "narm")
  rn <- cfair(dn, list(x = "g"), "g", c(x = 2), to = "a", narm = TRUE)
  expect_equal(rn$rows$diff, r$rows$diff, tolerance = testthat_tolerance())
  expect_identical(rn$ndrop, 1L)
})

test_that("cfair: refusals", {
  expect_error(cfair(cd, list(g = "x", x = "g"), "g", c(x = 1)),
               "must have no parents")
  d3 <- data.frame(g = cd$g, x = cd$x, y = cd$x^2)
  expect_error(cfair(d3, list(x = c("g", "y"), y = "x"), "g", c(x = 1)),
               "cycle")
  expect_error(cfair(cd, list(x = "h"), "g", c(x = 1)), "no column `h`")
  expect_error(cfair(data.frame(g = cd$g, x = cd$g), list(x = "g"), "g",
                     c(x = 1)), "two values or fewer")
  expect_error(cfair(cd, list(x = "g"), "g", c(w = 1)), "no column `w`")
  expect_error(cfair(cd, list(x = "g"), "g", function(z) 1), "one number")
  expect_error(cfair(cd, list(x = "g"), "g", c(x = 1), paths = "q"),
               "neither")
  expect_error(cfair(cd, list(x = "g"), "k", c(x = 1)), "name a column")
})
