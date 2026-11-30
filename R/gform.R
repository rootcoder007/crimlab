# The parametric g-formula (standardisation) and g-estimation of a
# structural nested mean model for a point treatment (Hernan and Robins
# 2020, ch. 13-14). The command line and the other languages compute the
# same in C++ (cli/jw6b.inc), with the same bootstrap draws.

#' Parametric g-formula and g-estimation for a point treatment
#'
#' Estimates the average causal effect of a 0/1 treatment `d` (an arrest,
#' a programme, a hot-spot patrol) on an outcome `y` adjusting for
#' covariates `x`, by two of Robins's g-methods: the parametric g-formula
#' (`"gform"`), which fits a model of the outcome and averages its
#' predictions with everyone treated and with no one treated
#' (standardisation); and g-estimation of a linear structural nested mean
#' model (`"gest"`), which finds the effect that makes the
#' treatment-free outcome unrelated to treatment given `x`, using a model
#' of the treatment. Standard errors by the nonparametric bootstrap from a
#' seed.
#'
#' @section Notation:
#' Units \eqn{i = 1, \dots, n}{i = 1..n}, treatment \eqn{A_i \in \{0,
#' 1\}}{A_i in {0, 1}} (`d`), outcome \eqn{Y_i}, covariates \eqn{L_i} (the
#' rows of `x`, \eqn{p} columns), counterfactual outcomes \eqn{Y^a}{Y^a}.
#' Estimands: \eqn{\mu_a = E[Y^a]}{mu_a = E[Y^a]}, the average causal
#' effect \eqn{\mu_1 - \mu_0}{mu1 - mu0} and, for a 0/1 outcome, the
#' causal risk ratio \eqn{\mu_1 / \mu_0}{mu1 / mu0}.
#'
#' @section Parametric g-formula:
#' The outcome model \eqn{E[Y \mid A, L] = g^{-1}(\beta^\top h(A,
#' L))}{E[Y | A, L] = ginv(b' h(A, L))} with \eqn{h(A, L) = (1, A, L)} and,
#' with `int = TRUE`, the products \eqn{A L_j} as well; \eqn{g} the
#' identity (`fam = "gauss"`, least squares) or the logit (`"binom"`,
#' maximum likelihood). The g-formula for a point treatment (Hernan and
#' Robins 2020, section 13.3, Technical Point 2.3),
#' \deqn{\hat\mu_a = \frac{1}{n} \sum_{i = 1}^{n} g^{-1}(\hat\beta^\top
#'   h(a, L_i)),}{mu_a = (1/n) sum_i ginv(b' h(a, L_i)),}
#' standardises the fitted mean to the distribution of \eqn{L} in the
#' sample. With every product term the model is saturated in \eqn{A}
#' within the covariate patterns of a discrete \eqn{L} and
#' \eqn{\hat\mu_a}{mu_a} is the nonparametric standardised mean.
#'
#' @section G-estimation:
#' The structural nested mean model \eqn{E[Y^a - Y^{a = 0} \mid A = a, L]
#' = a\, \psi^\top q(L)}{E[Y^a - Y^0 | A = a, L] = a psi' q(L)}, \eqn{q(L)
#' = 1} or, with `int = TRUE`, \eqn{q(L) = (1, L)}. With the propensity
#' \eqn{\hat\pi_i = \widehat{P}(A = 1 \mid L_i)}{pi_i = P(A = 1 | L_i)}
#' from the logistic regression of \eqn{A} on \eqn{(1, L)}, the
#' g-estimate solves \eqn{\sum_i (Y_i - A_i \psi^\top q_i)(A_i -
#' \hat\pi_i) q_i = 0}{sum_i (Y_i - A_i psi' q_i)(A_i - pi_i) q_i = 0},
#' in closed form (Technical Point 14.2)
#' \deqn{\hat\psi = \Big(\sum_i A_i (A_i - \hat\pi_i) q_i q_i^\top
#'   \Big)^{-1} \sum_i Y_i (A_i - \hat\pi_i) q_i,}{psi = (sum A (A - pi) q
#'   q')^-1 sum Y (A - pi) q,}
#' and the average effect is \eqn{\frac{1}{n}\sum_i \hat\psi^\top
#' q_i}{(1/n) sum psi' q_i} (section 14.6). The outcome is modelled only
#' through the effect, so `fam` is not used: a 0/1 outcome gives an
#' additive (risk difference) model.
#'
#' @section Fitting, variance and intervals:
#' Least squares by the Cholesky factor of \eqn{H^\top H}{H'H}; logistic
#' regression by Newton-Raphson (iteratively reweighted least squares)
#' from \eqn{\beta = 0}{b = 0}, stopped when the change in deviance is
#' below \eqn{10^{-10} (|D| + 0.1)}{1e-10 (|D| + 0.1)}, at most 50 steps.
#' A Cholesky pivot below \eqn{10^{-10}}{1e-10} times the largest diagonal
#' of the cross-product refuses the data, naming the column that is
#' collinear with those before it; a logistic fit that does not converge or
#' ends with a linear predictor beyond \eqn{\pm 30}{+/- 30} is refused as
#' perfect separation. The standard error is the standard deviation over
#' `reps` bootstrap samples of the units (indices \eqn{\lfloor u n
#' \rfloor + 1}{floor(u n) + 1} from the uniforms of [cunif()], \eqn{n}
#' per sample in order), every model refitted; samples where a fit is
#' refused are left out and counted (`fail`). Intervals are normal:
#' \eqn{\hat\theta \pm z_{1 - \alpha/2}\, \mathrm{se}}{theta +/- z se}. With
#' `reps = 0` no standard error is computed.
#'
#' @section Assumptions:
#' Both methods identify the causal effect under conditional
#' exchangeability (no unmeasured confounding given \eqn{L}), positivity
#' (\eqn{0 < P(A = 1 \mid L) < 1}{0 < P(A = 1 | L) < 1}) and consistency.
#' The g-formula also needs a correct outcome model, g-estimation a
#' correct treatment model and a correct structural model (no effect
#' modification beyond \eqn{q(L)}); when the models are wrong the
#' estimates are biased in different directions, so a large gap between
#' the two is a warning. Time-varying treatments (the general g-formula by
#' Monte Carlo simulation) are not done.
#'
#' Reproduces Hernan and Robins (2020) Table 2.2 and section 2.3: the
#' standardised risks \eqn{\Pr[Y^{a=1} = 1] = \Pr[Y^{a=0} = 1] =
#' 0.5}{Pr[Y(a=1) = 1] = Pr[Y(a=0) = 1] = 0.5} and a null effect, by both
#' methods.
#'
#' Errors: `y` or `d` not numbers of one length, `d` other than 0 and 1 or
#' with one arm empty; `y` other than 0 and 1 for `"binom"`; `x` not a
#' finite numeric matrix with one row per unit; missing values; collinear
#' columns or perfect separation; `reps` not a whole number from 0;
#' `level` not between 0 and 1; `seed` not a whole number from 0 to
#' 2147483647.
#'
#' @param y The outcome: numbers (0 and 1 for `"binom"`).
#' @param d The treatment: 0 and 1 (or `FALSE` and `TRUE`).
#' @param x The covariates: a numeric matrix, data frame or vector, one
#'   row per unit.
#' @param est `"gform"` (the default) or `"gest"`.
#' @param fam The outcome model of `"gform"`: `"gauss"` (linear, the
#'   default) or `"binom"` (logistic).
#' @param int `TRUE` for products of the treatment with every column of
#'   `x` (in the outcome model, or as effect modifiers of `"gest"`).
#' @param reps The bootstrap samples: a whole number from 0.
#' @inheritParams cbatt
#' @return An object of class `gform`, a list: `res`, a data frame (`par`,
#'   `est`, `se`, `lo`, `hi`) with rows `mu1`, `mu0`, `diff` (and `ratio`
#'   for `"binom"`) for `"gform"`, or `psi`, `psi:<column>` (with `int`)
#'   and `ate` for `"gest"`; `coef`, the coefficients of the outcome model
#'   (`"gform"`) or of the treatment model (`"gest"`), named by column;
#'   `fail`, the bootstrap samples refused; `est`, `fam`, `int`, `reps`,
#'   `seed` and `level`.
#' @references
#'   Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*.
#'   Chapman and Hall/CRC, Boca Raton. Chapter 2 (Table 2.2, section 2.3),
#'   chapter 13 (section 13.3) and chapter 14 (sections 14.4-14.6,
#'   Technical Point 14.2).
#'
#'   Robins, J. M. (1986). A new approach to causal inference in mortality
#'   studies with a sustained exposure period: application to control of
#'   the healthy worker survivor effect. *Mathematical Modelling*,
#'   7(9-12), 1393-1512. \doi{10.1016/0270-0255(86)90088-6}
#'
#'   Robins, J. M., Mark, S. D. and Newey, W. K. (1992). Estimating
#'   exposure effects by modelling the expectation of exposure conditional
#'   on confounders. *Biometrics*, 48(2), 479-495. \doi{10.2307/2532304}
#' @seealso [cbatt()] (its `"gcomp"` is `gform(int = TRUE)` with a linear
#'   model, and inverse probability weighting), [aipwx()], [ebal()].
#' @examples
#' # Hernan and Robins Table 2.2: L, A, Y of 20 individuals
#' l <- rep(c(0, 1), c(8, 12))
#' a <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, rep(1, 9))
#' y <- c(0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0)
#' gform(y, a, l, fam = "binom", int = TRUE, reps = 50, seed = 1)$res
#' gform(y, a, l, est = "gest", reps = 50, seed = 1)$res
#' set.seed(2)
#' x <- matrix(rnorm(300), 150)
#' d <- rbinom(150, 1, plogis(x[, 1]))
#' yy <- 1 + 2 * d + x[, 1] + rnorm(150)
#' gform(yy, d, x, reps = 50, seed = 3)$res
#' @export
gform <- function(y, d, x, est = c("gform", "gest"), fam = c("gauss", "binom"),
                  int = FALSE, reps = 199, seed = NULL, level = 0.95) {
  fn <- "gform"
  est <- .ckmarg("est", fn)
  fam <- .ckmarg("fam", fn)
  int <- .ckflag(int, "int", fn)
  reps <- .cknum(reps, "reps", fn, min = 0, whole = TRUE)
  level <- .cknum(level, "level", fn, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(fn, "`level` must be between 0 and 1")
  dat <- .gfdat(y, d, x, fam, est, fn)
  seed <- .xpseed(seed, fn)
  one <- function(k, stp) {
    .gfone(dat$y[k], dat$d[k], dat$x[k, , drop = FALSE], est, fam, int, stp)
  }
  f <- one(seq_along(dat$y), TRUE)
  n <- length(dat$y)
  bt <- NULL
  fail <- 0
  if (reps > 0) {
    u <- cunif(reps * n, seed)
    bt <- matrix(NA_real_, reps, length(f$est))
    for (b in seq_len(reps)) {
      k <- floor(u[(b - 1) * n + seq_len(n)] * n) + 1
      r <- one(k, FALSE)
      if (is.null(r)) fail <- fail + 1 else bt[b, ] <- r$est
    }
  }
  se <- if (is.null(bt) || reps - fail < 2) {
    rep(NA_real_, length(f$est))
  } else {
    apply(bt, 2L, function(v) stats::sd(v, na.rm = TRUE))
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  res <- data.frame(par = names(f$est), est = unname(f$est), se = se,
                    lo = unname(f$est) - z * se, hi = unname(f$est) + z * se,
                    stringsAsFactors = FALSE)
  structure(list(res = res, coef = f$coef, fail = fail, est = est, fam = fam,
                 int = int, reps = reps, seed = seed, level = level),
            class = "gform")
}

#' @export
print.gform <- function(x, ...) {
  cat("gform: ", if (x$est == "gform") {
    paste0("parametric g-formula, ", x$fam, " outcome model")
  } else {
    "g-estimation of a structural nested mean model"
  }, if (x$int) ", with products" else "", "\n", sep = "")
  print(x$res, row.names = FALSE)
  if (x$fail > 0) cat(x$fail, "bootstrap samples refused\n")
  invisible(x)
}

#' the data checked: y, d, x (a matrix with column names)
#' @noRd
.gfdat <- function(y, d, x, fam, est, fn) {
  if (is.logical(d)) d <- as.numeric(d)
  if (!is.numeric(y) || !is.null(dim(y)) || !length(y)) {
    .ckstop(fn, "`y` must be numbers")
  }
  n <- length(y)
  if (!is.numeric(d) || length(d) != n) {
    .ckstop(fn, "`d` must be 0 and 1, one per `y`, %d", n)
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.null(dim(x)) && is.numeric(x)) x <- matrix(x, ncol = 1L)
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != n || !ncol(x)) {
    .ckstop(fn, "`x` must be a numeric matrix with one row per unit, %d", n)
  }
  if (anyNA(y) || anyNA(d) || anyNA(x)) {
    .ckstop(fn, "missing values in `y`, `d` or `x`: drop them first")
  }
  if (!all(is.finite(c(y, x)))) .ckstop(fn, "`y` and `x` must be finite")
  if (!all(d %in% c(0, 1)) || all(d == 0) || all(d == 1)) {
    .ckstop(fn, "`d` must be 0 and 1, with both arms present")
  }
  if (est == "gform" && fam == "binom" && !all(y %in% c(0, 1))) {
    .ckstop(fn, "`y` must be 0 and 1 for `fam = \"binom\"`")
  }
  storage.mode(x) <- "double"
  nm <- colnames(x)
  if (is.null(nm)) nm <- rep("", ncol(x))
  nm[!nzchar(nm)] <- paste0("x", which(!nzchar(nm)))
  colnames(x) <- nm
  list(y = as.numeric(y), d = as.numeric(d), x = x)
}

#' one fit: the estimates and the coefficients; NULL when refused and
#' stp is FALSE
#' @noRd
.gfone <- function(y, d, x, est, fam, int, stp) {
  nm <- colnames(x)
  if (est == "gform") {
    h <- function(a) {
      m <- cbind(1, a, x)
      if (int) m <- cbind(m, a * x)
      colnames(m) <- c("(int)", "d", nm, if (int) paste0("d:", nm))
      m
    }
    m <- h(d)
    b <- if (fam == "gauss") .gfls(m, y, stp) else .gflg(m, y, stp)
    if (is.null(b)) return(NULL)
    lk <- if (fam == "gauss") identity else function(e) 1 / (1 + exp(-e))
    m1 <- mean(lk(c(h(rep(1, length(y))) %*% b)))
    m0 <- mean(lk(c(h(rep(0, length(y))) %*% b)))
    e <- c(mu1 = m1, mu0 = m0, diff = m1 - m0)
    if (fam == "binom") e <- c(e, ratio = m1 / m0)
    return(list(est = e, coef = b))
  }
  m <- cbind(1, x)
  colnames(m) <- c("(int)", nm)
  g <- .gflg(m, d, stp)
  if (is.null(g)) return(NULL)
  p <- 1 / (1 + exp(-c(m %*% g)))
  q <- if (int) m else m[, 1L, drop = FALSE]
  r <- d - p
  a <- crossprod(q * (d * r), q)
  rhs <- crossprod(q, y * r)
  ps <- .gfsol(a, rhs, colnames(q), stp)
  if (is.null(ps)) return(NULL)
  e <- c(ps, mean(c(q %*% ps)))
  names(e) <- c("psi", if (int) paste0("psi:", nm), "ate")
  list(est = e, coef = g)
}

#' the Cholesky factor of a with a refusal naming a collinear column
#' @noRd
.gfchol <- function(a, nm, stp, fn = "gform") {
  k <- nrow(a)
  l <- matrix(0, k, k)
  tol <- 1e-10 * max(abs(diag(a)))
  for (j in seq_len(k)) {
    s <- a[j, j] - sum(l[j, seq_len(j - 1L)]^2)
    if (s <= tol) {
      if (stp) {
        .ckstop(fn, "the column `%s` is collinear with those before it", nm[j])
      }
      return(NULL)
    }
    l[j, j] <- sqrt(s)
    pv <- seq_len(j - 1L)
    for (i in seq_len(k)[-seq_len(j)]) {
      l[i, j] <- (a[i, j] - sum(l[i, pv] * l[j, pv])) / l[j, j]
    }
  }
  l
}

#' solve a b = r by the Cholesky factor
#' @noRd
.gfsol <- function(a, r, nm, stp) {
  l <- .gfchol(a, nm, stp)
  if (is.null(l)) return(NULL)
  z <- forwardsolve(l, r)
  b <- c(backsolve(t(l), z))
  names(b) <- nm
  b
}

#' least squares
#' @noRd
.gfls <- function(m, y, stp) .gfsol(crossprod(m), crossprod(m, y),
                                    colnames(m), stp)

#' logistic regression by Newton-Raphson from 0
#' @noRd
.gflg <- function(m, y, stp) {
  b <- numeric(ncol(m))
  dev <- Inf
  for (it in seq_len(50L)) {
    e <- c(m %*% b)
    p <- 1 / (1 + exp(-e))
    w <- p * (1 - p)
    z <- e + (y - p) / w
    b <- .gfsol(crossprod(m * w, m), crossprod(m, w * z), colnames(m), stp)
    if (is.null(b)) return(NULL)
    e <- c(m %*% b)
    nd <- 2 * sum(ifelse(y == 1, log1p(exp(-e)), log1p(exp(e))))
    if (!is.finite(nd)) break
    if (abs(nd - dev) < 1e-10 * (abs(nd) + 0.1)) {
      if (max(abs(e)) > 30) break
      return(b)
    }
    dev <- nd
  }
  if (stp) {
    .ckstop("gform", paste("the logistic model did not converge: perfect",
                           "separation of the outcome by the columns"))
  }
  NULL
}
