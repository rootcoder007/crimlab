# panatt(): the argument checks, factor columns, the class method without
# covariates and periods where everyone or no one responds; rfimp() on
# matrices and factors.

pan <- function(n = 60) {
  set.seed(1)
  p <- data.frame(id = rep(1:n, 3), wave = rep(1:3, each = n),
                  age = rep(round(runif(n, 16, 60)), 3),
                  sex = factor(rep(sample(c("f", "m"), n, TRUE), 3)))
  p$arrest <- rbinom(3 * n, 1, 0.3)
  gone <- rbinom(n, 1, 0.3)
  p$arrest[p$wave == 3 & gone == 1] <- NA
  p
}

test_that("panatt refuses bad trim and rng", {
  p <- pan()
  expect_error(panatt(p, "id", "wave", y = "arrest", trim = c(0.9, 0.1)),
               "`trim` must be two increasing numbers from 0 to 1")
  expect_error(panatt(p, "id", "wave", y = "arrest", rng = c(2, 1)),
               "`rng` must be two increasing numbers$|numbers\\.$")
})

test_that("panatt: everyone responds at wave 2, a factor covariate", {
  p <- pan()
  r <- panatt(p, "id", "wave", x = c("age", "sex"), y = "arrest")
  # wave 2 has no attrition: its response model is the rate, no terms
  c2 <- r$coef[r$coef$time == 2, ]
  expect_true(all(is.na(c2$est)))
  expect_gte(nrow(c2), 1L)
  w2 <- r$w[r$w$time == 2, ]
  expect_identical(w2$p, rep(1, nrow(w2)))
})

test_that("panatt: the class method without covariates", {
  p <- pan()
  r <- panatt(p, "id", "wave", y = "arrest", meth = "class")
  w3 <- r$w[r$w$time == 3, ]
  # one class: the response probability is the wave's response rate
  expect_identical(unique(w3$p), sum(!is.na(p$arrest[p$wave == 3])) / 60)
  out <- capture.output(print(r))
  expect_match(out[1], "persons at baseline, 3 periods \\(class, monotone\\)")
})

test_that("panatt: no one left after a wave with no respondents", {
  p <- pan()
  p$arrest[p$wave == 2] <- NA
  r <- panatt(p, "id", "wave", y = "arrest", meth = "class")
  expect_identical(nrow(r$w[r$w$time == 3, ]), 0L)
})

test_that("rfimp imputes a matrix and a factor column", {
  set.seed(3)
  x <- matrix(rnorm(60), 20, dimnames = list(NULL, c("a", "b", "c")))
  x[2, 1] <- NA
  x[5, 3] <- NA
  y <- x[, 2] + rnorm(20)
  r <- rfimp(x, y, iter = 1, ntree = 20)
  m <- if (is.list(r) && !is.data.frame(r)) r$x else r
  expect_true(is.matrix(m))
  expect_identical(dimnames(m), dimnames(x))
  expect_false(anyNA(m))
  d <- data.frame(a = x[, 2], g = factor(rep(c("u", "v"), 10)))
  d$g[3] <- NA
  r2 <- rfimp(d, y, iter = 1, ntree = 20)
  m2 <- if (is.data.frame(r2)) r2 else r2$x
  expect_true(m2$g[3] %in% c("u", "v"))
  expect_error(rfimp(x[1, , drop = FALSE], y[1]),
               "`x` must be a numeric matrix or a data frame")
})
