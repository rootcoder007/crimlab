# Branches moved into internal helpers when long or complex functions were
# split: each refusal and path below is pinned so the split changes nothing.

test_that("abcbf refusals moved into its helpers", {
  f <- function(n) rnorm(n)
  e <- function(m, ...) expect_error(abcbf(...), m, fixed = TRUE)
  e("abcbf: `dist` must be NULL or a function.", 0, f, f, dist = 1)
  e(paste("abcbf: `sim1(n)` must return n finite summaries, a matrix of n",
          "rows and 1 columns."), 0, f, function(n) matrix(0, n, 2),
    seed = 1)
  e("abcbf: `dist` must return one finite distance, at least 0, per row.",
    0, f, f, dist = function(o, x) rep("a", nrow(x)), seed = 1)
  e("abcbf: `q` must be one number strictly between 0 and 1.", 0, f, f,
    q = 0)
})

test_that("abcbf with a tolerance ignores q", {
  s0 <- function(n) rep(0, n)
  s1 <- function(n) rep(1, n)
  r <- abcbf(0.2, s0, s1, n = 10, tol = 0.5, q = 7, seed = 1)
  expect_identical(r$tol, 0.5)
  expect_identical(r$acc[["h1"]], 0L)
  expect_identical(r$acc[["h0"]], r$n[["h0"]])
  expect_identical(sum(r$n), 10L)
})

test_that("cfair refusals and a character group, moved into helpers", {
  cd <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
  b <- c("(const)" = -2, x = 1)
  e <- function(m, ...) expect_error(cfair(...), m, fixed = TRUE)
  e("cfair: `data` must be a data frame with at least one row.",
    cd[0, ], list(x = "g"), "g", b)
  e("cfair: `dag` must be a named list of parent names.", cd, list("g"),
    "g", b)
  e("cfair: `f` must be a function or named numeric coefficients.", cd,
    list(x = "g"), "g", "x")
  cx <- cd
  cx$x <- as.character(cx$x)
  e("cfair: column `x` must be numeric.", cx, list(x = "g"), "g", b)
  cg <- cd
  cg$g <- as.character(cg$g)
  r <- cfair(cd, list(x = "g"), "g", b, link = "logit")
  s <- cfair(cg, list(x = "g"), "g", b, link = "logit")
  expect_identical(s$rows$diff, r$rows$diff)
  expect_identical(s$cfdata$g, c("1", "1", "1", "0", "0", "0"))
})
