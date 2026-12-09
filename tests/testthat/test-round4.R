# Stress round 4: one test per site fixed, by class (FIX-crimlab-4.md).

r4named <- function(expr, fn) {
  m <- tryCatch({
    utils::capture.output(suppressWarnings(force(expr)))
    "(no error)"
  }, error = conditionMessage)
  expect_true(startsWith(m, paste0(fn, ": ")), info = paste(fn, "|", m))
  m
}

test_that("junk in otherwise valid calls is refused in the function's name", {
  set.seed(1)
  n <- 200
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- (x - 0.5) * d + rnorm(n, sd = 0.2)
  e <- new.env()
  f <- function(v) v
  r4named(polval(y, d, pol = e), "polval")
  r4named(polval(y, d, pol = x > 0.5, pol2 = f), "polval")
  risk <- runif(n)
  rel <- runif(n) < 1 - 0.6 * risk
  yr <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
  r4named(rernkr(e, rel, risk), "rernkr")
  r4named(rernkr(yr, rel, NULL), "rernkr")
  r4named(rernkr(yr, rel, f), "rernkr")
  r4named(rernkr(yr, rel, risk, imp = f), "rernkr")
  r4named(jdgdm(yr, rel, f, risk), "jdgdm")
  st <- as.numeric(seq_len(80) >= 41)
  ys <- 20 + 5 * st + rnorm(80)
  r4named(tfarim(ys, f), "tfarim")
  r4named(tfarim(ys, e), "tfarim")
  r4named(tfarim(ys, st, tf = 1e308), "tfarim")
  r4named(tfarim(ys, st, tf = c(1, 0, 0), order = c(1e308, 0, 0)), "tfarim")
  r4named(tfarim(ys, st, tf = c(1, 0, 0), xnew = f), "tfarim")
  xm <- matrix(rnorm(n * 2), n)
  r4named(cfrst(y, d, xm, fold = rep(1:2, length.out = n), ntree = 1e308,
                m = y, ps = 0.5), "cfrst")
  r4named(blproj(e, y, d, m1 = y, m0 = y, ps = 0.5), "blproj")
  r4named(abcbf(0.8, function(n) e, function(n) rnorm(n), n = 200,
                seed = 1), "abcbf")
})

test_that("an infinite covariate is refused as not finite", {
  set.seed(1234)
  n <- 240
  g <- rep(1:24, 10)
  a <- rnorm(n)
  b <- rnorm(n)
  yh <- 1 + 2 * a - b + rnorm(24)[g] + rnorm(n)
  a[5] <- Inf
  m <- r4named(hlmfit(yh ~ a + b + (1 | g), data.frame(yh, a, b, g)),
               "hlmfit")
  expect_match(m, "finite")
  expect_no_match(m, "combination")
  # the shared rank test of the other model fits (.mdlrk()) says the same
  X <- cbind(1, a, b)
  expect_error(crimlab:::.mdlrk(X, "qntreg"),
               "^qntreg: the columns of the design must be finite")
})

test_that("size arguments past one object's bound are refused in words", {
  I <- .Machine$integer.max
  # each would have been made in R or the binding first (8 to 16 GB)
  r4named(lckbox(n = I), "lckbox")
  y <- c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0)
  r4named(crstn(y, a = 0.2, h = I), "crstn")
  set.seed(1)
  cw <- data.frame(x = cumsum(rnorm(12)), y = cumsum(rnorm(12)))
  r4named(crwalk(x = cw, h = I, nsim = 9, seed = 1), "crwalk")
  r4named(fcroll(rep(1:4, 6) + 0, per = 4, h = I), "fcroll")
  r4named(etsfit(rep(1:4, 6) + 10, h = I), "etsfit")
  # within the bound the calls still run
  expect_s3_class(lckbox(n = 50, seed = 2), "lckbox")
  expect_length(crstn(y, a = 0.2, h = 3)$fc, 3L)
})

test_that("a time limit inside a resample's fit stops the call", {
  set.seed(1)
  d <- data.frame(x = rnorm(60))
  d$y <- rbinom(60, 1, stats::plogis(d$x))
  fit <- function(d) {
    Sys.sleep(0.05)
    stats::glm(y ~ x, stats::binomial, d)
  }
  br <- function(m, d) mean((d$y - stats::predict(m, d, type = "response"))^2)
  r <- tryCatch({
    setTimeLimit(elapsed = 1, transient = TRUE)
    optbs(fit, br, d, nboot = 100, seed = 2)
    "finished"
  }, error = conditionMessage)
  setTimeLimit()
  expect_match(r, "time limit")
  # the handler of the other resampling loops: the limit raised again,
  # any other error still the value of a failed step
  h <- crimlab:::.tlerr(NULL)
  expect_null(h(simpleError("singular fit")))
  expect_error(h(simpleError("reached elapsed time limit")), "time limit")
  expect_identical(crimlab:::.tlerr(identity)(simpleError("x"))$message, "x")
})
