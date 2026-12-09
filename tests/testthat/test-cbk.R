# The draws of the package's C++ core on R's generator (src/svdrw.cpp) and
# the functions that use them or call R functions back (cxsim(), abcbf(),
# optbs()): the references are R's own generators and the R code these
# functions had before the core drew for them.

rdraw <- function(kind, seed, k, a, b = 0) {
  .Call(C_clab_r_rdraw, kind, seed, as.integer(k), a, b)
}

test_that("the core's samplers draw what R draws after set.seed()", {
  for (s in c(1, 99, -7)) {
    set.seed(s)
    expect_identical(rdraw(0, s, 3000, 1, 0.9), as.double(rbinom(3000, 1, 0.9)))
    set.seed(s)
    expect_identical(rdraw(0, s, 3000, 20, 0.3),
                     as.double(rbinom(3000, 20, 0.3)))
    set.seed(s)
    expect_identical(rdraw(1, s, 3000, 2, 0.3),
                     as.double(rnbinom(3000, size = 2, mu = 0.3)))
    set.seed(s)
    expect_identical(rdraw(1, s, 3000, 0.5, 40),
                     as.double(rnbinom(3000, size = 0.5, mu = 40)))
    set.seed(s)
    expect_identical(rdraw(2, s, 3000, 3.5), as.double(rpois(3000, 3.5)))
    set.seed(s)
    expect_identical(rdraw(2, s, 3000, 250), as.double(rpois(3000, 250)))
    set.seed(s)
    # mu + sigma z: where a compiler fuses the product and the sum (arm64)
    # the last bit differs from R's own; the counts above are exact
    expect_equal(rdraw(3, s, 3000, 1, 2), rnorm(3000, 1, 2),
                 tolerance = 4 * .Machine$double.eps)
    set.seed(s)
    p <- c(1, 2, 2, 1, 3, 1)
    expect_identical(rdraw(4, s, 3000, p), as.double(sample(6, 3000, TRUE, p)))
    # Walker's alias method past 200 likely values
    set.seed(s)
    p <- c(rep(1, 150), rep(2, 150), 0.5)
    expect_identical(rdraw(4, s, 3000, p),
                     as.double(sample(301, 3000, TRUE, p)))
  }
  # rnorm() with sd 0 draws nothing
  expect_identical(rdraw(3, 1, 3, 2, 0), c(2, 2, 2))
})

test_that("Bernoulli and weighted draws are exact inversions of one uniform", {
  # P(X = 1) = p exactly: X = 1 when u < p (p > 1/2) or u >= 1 - p
  for (p in c(0.1, 0.5, 0.9)) {
    set.seed(5)
    u <- runif(2000)
    want <- if (p > 0.5) as.double(u < p) else as.double(u >= 1 - p)
    expect_identical(rdraw(0, 5, 2000, 1, p), want)
  }
  # sample(prob = ): the first category of the decreasing order whose
  # cumulative probability reaches u
  pr <- c(0.15, 0.74, 0.11)
  set.seed(8)
  u <- runif(2000)
  o <- order(-pr)
  cp <- cumsum(pr[o] / sum(pr))
  want <- o[vapply(u, function(v) min(which(v <= c(cp[-3], Inf))), 1L)]
  expect_identical(rdraw(4, 8, 2000, pr), as.double(want))
})

test_that("the BTPE binomial has the binomial's moments and probabilities", {
  for (np in list(c(1e4, 0.5), c(5000, 0.02), c(1e6, 0.7))) {
    x <- rdraw(0, 3, 2e5, np[1], np[2])
    m <- np[1] * np[2]
    v <- m * (1 - np[2])
    expect_lt(abs(mean(x) - m), 5 * sqrt(v / 2e5))
    expect_lt(abs(var(x) / v - 1), 5 * sqrt(2 / 2e5))
    expect_true(all(x == round(x) & x >= 0 & x <= np[1]))
  }
  # n = 60, p = 0.5 (n p = 30, BTPE): frequencies against dbinom()
  x <- rdraw(0, 11, 2e5, 60, 0.5)
  k <- 20:40
  obs <- vapply(k, function(j) sum(x == j), 1)
  ex <- 2e5 * dbinom(k, 60, 0.5)
  x2 <- sum((obs - ex)^2 / ex)
  expect_gt(stats::pchisq(x2, length(k) - 1, lower.tail = FALSE), 1e-4)
  # negative binomial: mean mu, variance mu + mu^2 / size
  y <- rdraw(1, 4, 2e5, 2, 3)
  expect_lt(abs(mean(y) - 3), 5 * sqrt(7.5 / 2e5))
  expect_lt(abs(var(y) / 7.5 - 1), 0.05)
})

# the tables of cxsim() as R drew them before the core did
oldraw <- function(n, beta, ncl, sdcl, theta, b0, conf) {
  cl <- sample.int(ncl, n, TRUE)
  u <- stats::rnorm(ncl, 0, sdcl)[cl]
  age <- sample(c("18 to 24", "25 to 49", "50+"), n, TRUE, c(0.15, 0.74, 0.11))
  male <- stats::rbinom(n, 1, 0.9)
  z <- stats::rnorm(n)
  lp <- -2 + 0.3 * (age == "18 to 24") + 0.2 * male + 0.5 * u + conf * z
  cx <- stats::rbinom(n, 1, stats::plogis(lp))
  mu <- exp(b0 + beta * cx + 0.2 * (age == "50+") - 0.1 * male + u + conf * z)
  data.frame(vm = as.double(stats::rnbinom(n, size = theta, mu = mu)),
             cx = as.double(cx), age = age,
             gender = ifelse(male == 1, "Male", "Female"), rc = cl, year = 1)
}

test_that("cxsim() draws the tables R drew, a seed the same draws", {
  ns <- asNamespace("crimlab")
  for (a in list(list(300, log(1.3), 6, 1, 2, -2.5, 0, 1),
                 list(500, -0.4, 10, 0, 0.7, 0, 1.5, 77),
                 list(200, 1, 5, 2.5, 50, 1, -0.5, 2^40))) {
    sd <- a[[8]]
    st <- .ckseed(sd, "seed", "t")
    got <- list()
    for (r in 1:3) {
      d <- do.call(ns$.csdraw, c(list(st), a[1:7]))
      st <- attr(d, "state")
      attr(d, "state") <- NULL
      got[[r]] <- d
    }
    want <- .clseed(.ckseed(sd, "seed", "t"), lapply(1:3, function(r) {
      do.call(oldraw, a[1:7])
    }))
    expect_identical(got, want)
  }
  # and the estimates follow: cxsim() of the old draws
  old <- .clseed(1L, do.call(rbind, lapply(1:2, function(r) {
    ns$.csone(oldraw(300, log(1.3), 6, 1, 2, -2.5, 0))
  })))
  expect_identical(cxsim(reps = 2, n = 300, ncl = 6, seed = 1)$draws, old)
})

test_that("abcbf() draws as the R code it replaces, from the same stream", {
  old <- function(obs, sim0, sim1, n, prior, seed) {
    .clseed(seed, {
      n0 <- stats::rbinom(1L, n, prior[1L])
      d0 <- abs(sim0(n0) - obs)
      d1 <- abs(sim1(n - n0) - obs)
      list(n0 = n0, d0 = d0, d1 = d1)
    })
  }
  s0 <- function(n) rnorm(n, 1)
  s1 <- function(n) rnorm(n, 0)
  r <- abcbf(0.8, s0, s1, n = 5000, q = 0.05, seed = 3)
  o <- old(0.8, s0, s1, 5000, c(0.5, 0.5), 3L)
  t <- unname(sort(c(o$d0, o$d1))[ceiling(0.05 * 5000)])
  expect_identical(unname(r$n), c(o$n0, 5000L - o$n0))
  expect_identical(r$tol, t)
  expect_identical(unname(r$acc), c(sum(o$d0 <= t), sum(o$d1 <= t)))
  # seed = NULL: the session's stream, which then stands where R left it
  set.seed(9)
  a <- abcbf(0.8, s0, s1, n = 500, q = 0.1)
  after <- runif(1)
  set.seed(9)
  n0 <- rbinom(1, 500, 0.5)
  x0 <- rnorm(n0, 1)
  x1 <- rnorm(500 - n0, 0)
  expect_identical(unname(a$n[1]), n0)
  expect_identical(runif(1), after)
  # another kind of generator: the core draws from a seed of the stream
  k <- RNGkind()
  on.exit(RNGkind(k[[1L]], k[[2L]], k[[3L]]), add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(4)
  expect_true(is.finite(abcbf(0.8, s0, s1, n = 200, q = 0.2)$tol))
})

test_that("abcbf(): an error in the user's function is that error", {
  bad <- function(n) stop("the simulator broke")
  rn <- function(n) rnorm(n)
  expect_error(abcbf(0.8, bad, rn, n = 100, seed = 1), "the simulator broke")
  expect_error(abcbf(0.8, rn, rn, n = 100, seed = 1,
                     dist = function(o, x) stop("no distance")), "no distance")
  expect_error(abcbf(c(1, 2), rn, rn, n = 100, seed = 1),
               "must return n finite summaries, a matrix of n rows and 2")
  # the session's stream is restored after an error
  set.seed(2)
  s <- .Random.seed
  try(abcbf(0.8, bad, bad, n = 10, seed = 5), silent = TRUE)
  expect_identical(.Random.seed, s)
})

test_that("optbs() takes the resamples R's code took", {
  set.seed(1)
  d <- data.frame(x = rnorm(40))
  d$y <- d$x + rnorm(40)
  fit <- function(d) stats::lm.fit(cbind(1, d$x), d$y)$coefficients
  mse <- function(m, d) mean((d$y - m[1] - m[2] * d$x)^2)
  r <- optbs(fit, mse, d, nboot = 25, seed = 7)
  # the definition, resamples by sample.int() after set.seed(7)
  o <- .clseed(7L, vapply(1:25, function(b) {
    i <- sample.int(40, 40, replace = TRUE)
    m <- fit(d[i, ])
    mse(m, d[i, ]) - mse(m, d)
  }, 1))
  expect_identical(r$rep[, 1], o)
  expect_equal(r$perf$opt, mean(o), tolerance = 1e-14)
  expect_equal(r$perf$se, sd(o) / 5, tolerance = 1e-14)
  # a fit that draws random numbers interleaves with the resamples
  fr <- function(d) fit(d) + c(stats::runif(1) * 0, 0)
  r2 <- optbs(fr, mse, d, nboot = 5, seed = 7)
  o2 <- .clseed(7L, {
    m0 <- fr(d)
    vapply(1:5, function(b) {
      i <- sample.int(40, 40, replace = TRUE)
      m <- fr(d[i, ])
      mse(m, d[i, ]) - mse(m, d)
    }, 1)
  })
  expect_identical(r2$rep[, 1], o2)
})

test_that("optbs(): a failed resample is dropped; on the data, an error", {
  d <- data.frame(y = 1:20)
  cnt <- new.env()
  cnt$k <- 0
  fit <- function(d) {
    cnt$k <- cnt$k + 1
    if (cnt$k %% 3 == 0) stop("no fit")
    mean(d$y)
  }
  r <- optbs(fit, function(m, d) mean((d$y - m)^2), d, nboot = 12, seed = 1)
  expect_identical(r$nok, 8L)
  expect_identical(sum(is.na(r$rep[, 1])), 4L)
  expect_error(optbs(function(d) stop("bad data"), function(m, d) 1, d,
                     seed = 1), "bad data")
  only <- function(d) if (identical(d$y, 1:20)) 1 else stop("x")
  expect_error(optbs(only,
                     function(m, d) 1, d, nboot = 3, seed = 1),
               "`fit` or `perf` failed in every resample")
  # perf of another length in a resample drops it
  cnt$n <- 0
  pf <- function(m, d) {
    cnt$n <- cnt$n + 1
    if (cnt$n > 1 && cnt$n %% 3 == 0) c(1, 2) else 1
  }
  r <- optbs(function(d) 0, pf, d, nboot = 6, seed = 1)
  expect_lt(r$nok, 6L)
  expect_gt(r$nok, 0L)
})

test_that("abcbf() and optbs() survive a collection at every allocation", {
  skip_on_cran()
  s0 <- function(n) rnorm(n, 1)
  s1 <- function(n) rnorm(n, 0)
  want <- abcbf(0.8, s0, s1, n = 20, q = 0.5, seed = 3)
  gctorture(TRUE)
  got <- abcbf(0.8, s0, s1, n = 20, q = 0.5, seed = 3)
  gctorture(FALSE)
  expect_identical(got, want)
  d <- data.frame(y = c(1, 3, 2, 5, 4, 6), x = 1:6)
  f <- function(d) stats::lm(y ~ x, d)
  p <- function(m, d) mean((d$y - stats::predict(m, d))^2)
  want <- optbs(f, p, d, nboot = 3, seed = 1)
  gctorture(TRUE)
  got <- optbs(f, p, d, nboot = 3, seed = 1)
  gctorture(FALSE)
  expect_identical(got, want)
})

test_that("a condition in an R callback comes back after the kernel", {
  # a restart outside the call cannot be reached from the user's function:
  # R's error naming it comes back instead, and nothing jumps over the core
  rn <- function(n) rnorm(n)
  jmp <- function(n) invokeRestart("out", "jumped")
  for (k in 1:3) {
    expect_error(withRestarts(abcbf(0.8, jmp, rn, n = 100, seed = 1),
                              out = function(v) v), "out")
  }
  d <- data.frame(y = c(1, 3, 2, 5, 4, 6), x = 1:6)
  expect_error(withRestarts(
    optbs(function(d) invokeRestart("out", "jumped"), function(m, d) 1, d,
          nboot = 3, seed = 1),
    out = function(v) v
  ), "out")
  # an error keeps its classes
  cls <- function(n) {
    stop(structure(class = c("simerr", "error", "condition"),
                   list(message = "classed", call = NULL)))
  }
  e <- tryCatch(abcbf(0.8, cls, rn, n = 100, seed = 1), error = function(e) e)
  expect_s3_class(e, "simerr")
  expect_identical(conditionMessage(e), "classed")
  # an interrupt signalled in the user's function is R's interrupt here
  intr <- function(n) {
    signalCondition(structure(class = c("interrupt", "condition"), list()))
    rnorm(n)
  }
  r <- tryCatch(abcbf(0.8, intr, rn, n = 100, seed = 1),
                interrupt = function(e) "interrupted")
  expect_identical(r, "interrupted")
  # and the session goes on: a fit afterwards is the fit before
  s0 <- function(n) rnorm(n, 1)
  expect_identical(abcbf(0.8, s0, rn, n = 50, q = 0.5, seed = 2),
                   abcbf(0.8, s0, rn, n = 50, q = 0.5, seed = 2))
  # under gctorture(): the error, then the same fit
  bad <- function(n) stop("the simulator broke")
  want <- abcbf(0.8, s0, rn, n = 20, q = 0.5, seed = 3)
  gctorture(TRUE)
  e <- tryCatch(abcbf(0.8, bad, rn, n = 20, seed = 1), error = function(e) e)
  got <- abcbf(0.8, s0, rn, n = 20, q = 0.5, seed = 3)
  gctorture(FALSE)
  expect_identical(conditionMessage(e), "the simulator broke")
  expect_identical(got, want)
})

test_that("a callback answer of the wrong type or length is refused", {
  rn <- function(n) rnorm(n)
  expect_error(abcbf(0.8, function(n) list(1), rn, n = 100, seed = 1))
  expect_error(abcbf(0.8, function(n) rnorm(n + 1), rn, n = 100, seed = 1))
})
