# coxphr(), cmprk(), rskval() and dynprb(): hard-coded values computed
# once with survival 3.8.6 (coxph(), cox.zph(), concordance(), basehaz(),
# survfit()), cmprsk 2.2.12 (cuminc()), pROC 1.19.0.1 (roc.test()),
# stats::glm() and lme4 2.0.1 (glmer()); the same packages (and prodlim)
# on larger synthetic data, their values stored in ref/evt.txt by
# dev/ref/evt.R; hand cases; and the refusals.

# ---- coxphr -------------------------------------------------------------

cxt <- c(2, 3, 3, 5, 6, 7, 8, 8, 9, 12)
cxe <- c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1)
cxx <- data.frame(
  x = c(1, 0, 1, 1, 0, 0, 1, 0, 0, 1),
  a = c(30, 25, 41, 22, 35, 50, 28, 33, 45, 38)
)
# Freireich et al. (1963): weeks in remission, 6-MP against placebo
gh <- data.frame(
  t = c(6, 6, 6, 7, 10, 13, 16, 22, 23, 6, 9, 10, 11, 17, 19, 20, 25, 32,
        32, 34, 35, 1, 1, 2, 2, 3, 4, 4, 5, 5, 8, 8, 8, 8, 11, 11, 12, 12,
        15, 17, 22, 23),
  e = c(rep(1, 9), rep(0, 12), rep(1, 21)),
  g = rep(c("drug", "placebo"), c(21, 21)),
  stringsAsFactors = FALSE
)

# ---- cmprk --------------------------------------------------------------

crt <- c(1, 2, 2, 3, 4, 5, 5, 6, 7, 8)
crc <- c("A", "B", "cens", "A", "A", "cens", "B", "A", "cens", "B")
# two groups, two causes, ties
c2t <- c(3, 5, 5, 7, 8, 8, 9, 10, 12, 12, 13, 15, 2, 4, 4, 6, 6, 7, 9, 9,
         11, 14, 14, 16)
c2c <- c(1, 2, 0, 1, 1, 2, 0, 1, 2, 1, 0, 1, 2, 1, 1, 2, 0, 1, 2, 2, 1, 0,
         2, 1)
c2g <- rep(c("a", "b"), each = 12)

# ---- rskval -------------------------------------------------------------

rvs <- c(0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9)
rvy <- c(0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1)
rv2 <- c(0.3, 0.1, 0.2, 0.6, 0.2, 0.5, 0.4, 0.4, 0.9, 0.3, 0.6, 0.7)

test_that("rskval: refusals", {
  errs("rskval", list(
    list("`score` must have at least one value", numeric(), numeric()),
    list("`score` must be finite, with no missing values", c(0.1, NA),
         c(0, 1)),
    list("`y` must be 0 or 1", c(0.1, 0.2), c(0, 2)),
    list("`y` must be 0 or 1", c(0.1, 0.2), c(0, NA)),
    list("`y` must have one value per row, 2", c(0.1, 0.2), c(0, 1, 1)),
    list("`y` must hold both outcomes", c(0.1, 0.2), c(1, 1)),
    list("`w` must be positive", c(0.1, 0.2), c(0, 1), w = c(1, 0)),
    list("`w` must have one value per row, 2", c(0.1, 0.2), c(0, 1),
         w = 1),
    list("`score2` must have one value per row, 2", c(0.1, 0.2), c(0, 1),
         score2 = 0.1),
    list("`grp` must be labels", c(0.1, 0.2), c(0, 1), grp = c("a", NA)),
    list("`bins` must be at least 2", c(0.1, 0.2), c(0, 1), bins = 1),
    list("`bins` must be a whole number", c(0.1, 0.2), c(0, 1),
         bins = 2.5),
    list("`prob` must be TRUE or FALSE", c(0.1, 0.2), c(0, 1), prob = 1),
    list("`level` must be one number strictly between 0 and 1",
         c(0.1, 0.2), c(0, 1), level = 95)
  ))
})

# ---- dynprb -------------------------------------------------------------

# a panel with state dependence g, a covariate related to the person's
# effect (sd sg), and the first outcome drawn with no lag
dpsim <- function(n, nt, g = 0.5, b = -0.4, sg = 0.8, seed = 1) {
  set.seed(seed)
  a <- rnorm(n, 0, sg)
  d <- data.frame(id = rep(seq_len(n), each = nt),
                  wave = rep(seq_len(nt), n))
  d$x <- rnorm(n * nt) + 0.3 * a[d$id]
  e <- rnorm(n * nt)
  d$y <- 0
  for (i in seq_len(nrow(d))) {
    lag <- if (d$wave[i] == 1) 0 else d$y[i - 1]
    d$y[i] <- as.numeric(-0.5 + g * lag + b * d$x[i] + a[d$id[i]] +
                           e[i] > 0)
  }
  d
}
dpd <- dpsim(150, 5, seed = 21)

# ---- coxphr: heavy ties, frequency and sampling weights -----------------

# ---- cmprk: counts and a named censoring level --------------------------

# ---- rskval: a published table of level by outcome, cuts ----------------

# ---- coxphr: absolute risk, a model applied as given, the formulas ------

# the log partial likelihood, score and information of the help page,
# term by term: rows (s, t, e, w) of one stratum, covariates X
cxlit <- function(b, s, t, e, w, X, efron = TRUE) {
  p <- ncol(X)
  r <- exp(drop(X %*% b))
  ll <- 0
  U <- numeric(p)
  I <- matrix(0, p, p)
  H <- NULL
  for (tj in sort(unique(t[e == 1]))) {
    D <- which(t == tj & e == 1)
    R <- which(s < tj & tj <= t)
    dj <- length(D)
    wb <- sum(w[D]) / dj
    ll <- ll + sum(w[D] * (X[D, , drop = FALSE] %*% b))
    U <- U + colSums(w[D] * X[D, , drop = FALSE])
    h <- 0
    for (k in if (efron) 0:(dj - 1) else 0) {
      f <- k / dj
      om <- if (efron) wb else dj * wb
      phi <- sum(w[R] * r[R]) - f * sum(w[D] * r[D])
      m <- (colSums(w[R] * r[R] * X[R, , drop = FALSE]) -
              f * colSums(w[D] * r[D] * X[D, , drop = FALSE])) / phi
      S2 <- crossprod(X[R, , drop = FALSE] * (w[R] * r[R]),
                      X[R, , drop = FALSE]) -
        f * crossprod(X[D, , drop = FALSE] * (w[D] * r[D]),
                      X[D, , drop = FALSE])
      ll <- ll - om * log(phi)
      U <- U - om * m
      I <- I + om * (S2 / phi - tcrossprod(m))
      h <- h + om / phi
    }
    H <- c(H, h)
  }
  list(ll = ll, U = U, I = I, H = cumsum(H))
}

# ---- rskval: bands, intervals at cuts, a time horizon, the formulas -----

# ---- cmprk: the documented formulas, computed from their text -----------

# ---- dynprb: the documented formulas, computed from their text ----------

