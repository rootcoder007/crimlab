# bartfx(): Bayesian additive regression trees.

#' Bayesian additive regression trees
#'
#' Fits a sum-of-trees model by Bayesian backfitting MCMC (Chipman, George
#' and McCulloch 2010) for a numeric outcome or, through a probit link,
#' two classes (`fam = "multinom"`: two or more classes, through
#' \eqn{K - 1}{K - 1} binary fits), and returns posterior means, standard
#' deviations and
#' intervals of the regression function (or of the probability of the
#' second class) at the rows of `x` and `newx`. Berk (2019, sec. 5.7)
#' finds no advantage of BART over forests for risk forecasts; it is here
#' for comparison.
#'
#' @section Setting, notation, model and prior:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i}, an
#' outcome
#' \eqn{y_i} and a weight \eqn{w_i > 0}. Numeric outcome: \eqn{y_i =
#' f(x_i) + \epsilon_i}{y_i = f(x_i) + e_i}, \eqn{\epsilon_i \sim N(0,
#' \sigma^2 / w_i)}{e_i ~ N(0, sigma^2 / w_i)}; classes: \eqn{P(y_i = 1)
#' = \Phi(f(x_i))}{P(y_i = 1) = Phi(f(x_i))}, through latent \eqn{z_i
#' \sim N(f(x_i), 1 / w_i)}{z_i ~ N(f(x_i), 1 / w_i)} with \eqn{y_i =
#' 1\{z_i > 0\}}{y_i = 1(z_i > 0)} (Albert and Chib 1993). Here
#' \eqn{f(x) = c + \sum_{t=1}^m g(x; T_t, M_t)}{f(x) = c + sum_t g(x; T_t,
#' M_t)}, \eqn{m} = `ntree` trees \eqn{T_t} with leaf values \eqn{M_t}.
#' Numeric outcomes are first mapped to \eqn{[-1/2, 1/2]} by \eqn{y^* =
#' (y - y_{min}) / (y_{max} - y_{min}) - 1/2}{y* = (y - ymin) / (ymax -
#' ymin) - 1/2} and \eqn{c = 0}; for classes \eqn{c = \Phi^{-1}(\bar
#' y)}{c = qnorm(ybar)}, \eqn{\bar y}{ybar} the weighted share of class 1.
#' Prior: a node at depth \eqn{d} splits with probability \eqn{base (1 +
#' d)^{-power}}{base (1 + d)^-power} when some cut is open to it (else
#' none); the column is uniform among those with an open cut and the cut
#' uniform among its open cuts (a cut is open when it lies inside the
#' range the ancestors leave); leaf values \eqn{\mu \sim N(0,
#' \tau^2)}{mu ~ N(0, tau^2)} with \eqn{\tau = 0.5 / (k \sqrt m)}{tau =
#' 0.5 / (k sqrt(m))} (numeric, scaled) or \eqn{3 / (k \sqrt m)}{3 / (k
#' sqrt(m))} (classes); \eqn{\sigma^2 \sim \nu \lambda / \chi^2_\nu}{sigma^2
#' ~ nu lambda / chisq_nu} with \eqn{\lambda}{lambda} such that
#' \eqn{P(\sigma < \hat\sigma) = q}{P(sigma < sigma^) = q},
#' \eqn{\hat\sigma}{sigma^} = `sigest` (default: the standard deviation
#' of \eqn{y}). The cuts of a
#' column are the midpoints of its distinct values when there are at most
#' `numcut` + 1 of them, else `numcut` points evenly spaced over its range;
#' rows with \eqn{x \le}{x <=} cut go left.
#'
#' @section Algorithm:
#' Each iteration visits the trees in turn: with \eqn{r_i} the residual of
#' \eqn{y^*_i}{y*_i} (or \eqn{z_i - c}) on the other trees, a birth
#' (probability 1 for a tree of one leaf, else 1/2, when some leaf can
#' split) or a death at a node whose children are both leaves is proposed
#' and accepted by Metropolis-Hastings with the leaf values integrated
#' out: a leaf with \eqn{W = \sum w_i}{W = sum w_i} and \eqn{S = \sum w_i
#' r_i}{S = sum w_i r_i} contributes
#' \deqn{\frac12 \log \frac{\sigma^2}{\sigma^2 + \tau^2 W} + \frac{\tau^2
#'   S^2}{2 \sigma^2 (\sigma^2 + \tau^2 W)}}{(1/2) log(sigma^2 / (sigma^2 +
#'   tau^2 W)) + tau^2 S^2 / (2 sigma^2 (sigma^2 + tau^2 W))}
#' to the log likelihood (a birth whose child would hold no row is
#' rejected); then every leaf value is drawn from \eqn{N(\frac{S /
#' \sigma^2}{W / \sigma^2 + 1 / \tau^2}, \frac{1}{W / \sigma^2 + 1 /
#' \tau^2})}{N((S / sigma^2) / (W / sigma^2 + 1 / tau^2), 1 / (W / sigma^2
#' + 1 / tau^2))}. Then \eqn{\sigma^2}{sigma^2} is drawn from its inverse
#' gamma full conditional, shape \eqn{(\nu + n) / 2}{(nu + n) / 2}, rate
#' \eqn{(\nu \lambda + \sum w_i (y^*_i - f_i)^2) / 2}{(nu lambda + sum w_i
#' (y*_i - f_i)^2) / 2} (numeric), or the \eqn{z_i} from their truncated
#' normal full conditionals (classes; by rejection, Robert 1995). The
#' first `nskip` iterations are dropped and the next `ndpost` kept; draws
#' come from the package's generator, so the same `seed` gives the same
#' chain everywhere. Work: of order \eqn{n\, m} per iteration times the
#' depth of the trees; memory for the kept draws, `ndpost` by \eqn{n} and
#' by the rows of `newx`.
#'
#' @section Summaries, assumptions and what is not done:
#' `est`, `sd`, `lo` and `hi` are the mean, standard deviation and the
#' equal-tailed quantiles (type 7) at `level` of the kept draws of
#' \eqn{f(x)} (numeric, original scale) or \eqn{\Phi(f(x))}{Phi(f(x))}
#' (classes). They are Monte Carlo estimates of posterior quantities: run
#' longer chains, or several seeds, to judge their error; no convergence
#' diagnostic is computed. The intervals are credible intervals under the
#' prior above; with few trees, or `power` small, the prior matters.
#' Prediction at new rows after the fit: with `keep = TRUE` the data and
#' settings are kept, and `predict()` runs the same chain again (same
#' seed) with the new rows; the chain does not depend on `newx` (cut
#' points come from `x`, and forecasting draws nothing), so the draws at
#' the new rows are exactly those that stored trees would give, at the
#' cost of a second run.
#' Tested: with one tree that cannot split the chain reproduces the exact
#' posterior mean of the conjugate model (numeric and probit); with no
#' information in the data the trees follow the prior. With `moves =
#' "all"` a change proposal draws an internal node uniformly and a new
#' rule from the columns and cuts open to it; a swap exchanges the rules of
#' an internal node and an internal child; each is accepted by
#' Metropolis-Hastings with the integrated likelihood of the leaves and the
#' prior of the rules below the node (a rule out of its range, or an empty
#' leaf, rejects), so the chain keeps the same posterior and mixes better
#' among the split variables. Not done: no stored trees (`predict()`
#' reruns the chain), no variable selection prior, no missing values,
#' numeric columns only.
#' The defaults are those of Chipman et al. (2010) except `sigest`, whose
#' default in 'BART' and 'dbarts' is the residual standard deviation of a
#' linear regression; the results have not been compared with those packages.
#'
#' @param x The predictors: a numeric matrix (or a data frame of numeric
#'   columns), at least two rows, no missing values, for `bartfx()`.
#' @param y The outcome: numbers (`"gaussian"`), two classes
#'   (`"binomial"`: a factor, its second level the class 1; or values,
#'   sorted) or two or more classes (`"multinom"`, levels in the order of
#'   a factor's levels, else sorted).
#' @param keep `TRUE` to keep the data and settings, for `predict()`.
#'   Default `FALSE`.
#' @param moves `"bd"` (birth and death proposals only) or
#'   `"all"`: also change (probability 0.4) and swap (0.1) proposals,
#'   birth or death otherwise (Chipman, George and McCulloch 1998).
#'   Default `"bd"`.
#' @param object A `bartfx` object fitted with `keep = TRUE`.
#' @inheritParams mlpfit
#' @inheritParams ctrhon
#' @param ntree The trees \eqn{m}. Default `200`.
#' @param ndpost,nskip The iterations kept and dropped first.
#'   Defaults `ndpost = 1000`, `nskip = 100`.
#' @param base,power The split probability \eqn{base (1 + d)^{-power}}{base
#'   (1 + d)^-power}: `base` strictly between 0 and 1, `power` at least 0.
#'   Defaults `base = 0.95`, `power = 2`.
#' @param k The prior scale of the leaf values: one positive number.
#'   Default `2`.
#' @param nu,q The prior of \eqn{\sigma^2}{sigma^2}: degrees of freedom and
#'   the quantile at `sigest` (numeric outcome only).
#'   Defaults `nu = 3`, `q = 0.9`.
#' @param sigest \eqn{\hat\sigma}{sigma^}: `NULL` (the default) for the
#'   standard deviation of `y`, or one positive number (numeric outcome
#'   only; ignored for classes).
#' @param numcut The most cut points of a column. Default `100`.
#' @param level The probability of the intervals. Default `0.95`.
#' @param newx `NULL` (the default) for no forecasts, or rows to forecast:
#'   a matrix with the columns of
#'   `x`, for `bartfx()`.
#' @param seed The seed of the chain: one whole number from 0 to
#'   4294967295. Default `1`.
#' @return An object of class `bartfx`, a list: `fit` and (with `newx`)
#'   `pred`, data frames (`est`, `sd`, `lo`, `hi`) for the rows of `x` and
#'   `newx`; `dtr`, `dte`, the kept draws (one row per draw); `sigma`, the
#'   draws of \eqn{\sigma}{sigma} (numeric outcome); `acc`, the share of
#'   accepted proposals; `off`, \eqn{c}; `fam`, `lev`,
#'   `ntree`, `ndpost`, `level`, `moves`; `varcount`, the splits on each
#'   column in each kept draw, and `vip`, the variable inclusion
#'   proportions (each column's share of the splits, averaged over the
#'   draws; Bleich, Kapelner, George and Jensen 2014); with `keep = TRUE`,
#'   `keep`, the data
#'   and settings. With `fam = "multinom"`: `fit`, `pred`, `dtr` and
#'   `dte` are lists by class (of the class probabilities); `prob`, the
#'   posterior mean probabilities of the rows of `x`; `class`, the class
#'   of the largest; `off` and `acc` of the \eqn{K - 1}{K - 1} binary
#'   fits (`acc` their mean); with `keep = TRUE`, `sub`, those fits.
#'   `predict()` returns the summaries (a data frame, or a list by class)
#'   or the draws at `newx`. `print()` returns the object invisibly.
#' @references
#'   Chipman, H. A., George, E. I. and McCulloch, R. E. (1998). Bayesian
#'   CART model search. *Journal of the American Statistical
#'   Association*, 93(443), 935-948. \doi{10.1080/01621459.1998.10473750}
#'
#'   Bleich, J., Kapelner, A., George, E. I. and Jensen, S. T. (2014).
#'   Variable selection for BART: an application to gene regulation. *The
#'   Annals of Applied Statistics*, 8(3), 1750-1781.
#'   \doi{10.1214/14-AOAS755}
#'
#'   Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART:
#'   Bayesian additive regression trees. *The Annals of Applied
#'   Statistics*, 4(1), 266-298. \doi{10.1214/09-AOAS285}
#'
#'   Albert, J. H. and Chib, S. (1993). Bayesian analysis of binary and
#'   polychotomous response data. *Journal of the American Statistical
#'   Association*, 88(422), 669-679. \doi{10.1080/01621459.1993.10476321}
#'
#'   Robert, C. P. (1995). Simulation of truncated normal variables.
#'   *Statistics and Computing*, 5(2), 121-125. \doi{10.1007/BF00143942}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#' @seealso [sgbst()], [rfcls()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(a = runif(200), b = runif(200))
#' y <- 2 * (x[, 1] > 0.5) + rnorm(200, sd = 0.3)
#' f <- bartfx(x, y, ntree = 50, ndpost = 200, nskip = 100,
#'             newx = cbind(a = c(0.2, 0.8), b = 0.5))
#' f
#' f$pred
#' @export
bartfx <- function(x, y, fam = c("gaussian", "binomial", "multinom"),
                   w = NULL, ntree = 200, ndpost = 1000, nskip = 100,
                   base = 0.95, power = 2, k = 2, nu = 3, q = 0.9,
                   sigest = NULL, numcut = 100, level = 0.95, newx = NULL,
                   seed = 1, keep = FALSE, moves = c("bd", "all")) {
  fn <- "bartfx"
  fam <- .ckmarg("fam", fn)
  moves <- .ckmarg("moves", fn)
  keep <- .ckflag(keep, "keep", fn)
  if (fam == "multinom") {
    a <- as.list(environment())
    return(.bartmn(a[setdiff(names(a), c("fn", "fam"))]))
  }
  xi <- .lrnx(x, fn, cat = FALSE)
  x <- xi$x
  w <- .lrnw(w, nrow(x), fn)
  a <- .mlpy(y, fam, nrow(x), fn)
  if (length(unique(a$y[w > 0])) < 2L) .ckstop(fn, "`y` is constant")
  sigest <- if (fam == "binomial") {
    1
  } else if (is.null(sigest)) {
    stats::sd(a$y[w > 0])
  } else {
    .cknum(sigest, "sigest", fn, positive = TRUE)
  }
  ctl <- c(fam == "binomial",
           .cknum(ntree, "ntree", fn, min = 1, whole = TRUE),
           .cknum(ndpost, "ndpost", fn, min = 1, whole = TRUE),
           .cknum(nskip, "nskip", fn, min = 0, whole = TRUE),
           .cknum(numcut, "numcut", fn, min = 1, whole = TRUE))
  par <- .bartpar(base, power, k, nu, q, sigest, moves, fn)
  level <- .cknum(level, "level", fn, min = 0, max = 1)
  seed <- .lrnseed(seed, fn)
  if (!is.null(newx)) newx <- .lrnnew(newx, xi, fn)
  r <- .Call(C_clab_r_bartfx, x, a$y, w, as.integer(ctl), par, seed, newx)
  o <- .bartout(r, fam, newx, level, ctl, a$lev, moves, xi$nm)
  # note: the chain does not depend on newx (its cut points come from x
  # and newx draws nothing), so keeping the data and settings lets
  # predict() run the same chain again with new rows: the draws at newx
  # are those stored trees would give
  if (keep) {
    o$keep <- list(x = x, y = a$y, w = w, ctl = as.integer(ctl), par = par,
                   seed = seed, xi = xi)
  }
  class(o) <- "bartfx"
  o
}

#' @rdname bartfx
#' @export
print.bartfx <- function(x, digits = 4L, ...) {
  cat("Bayesian additive regression trees, ", x$fam, ": ", x$ntree,
      " trees, ", x$ndpost, " draws kept; acceptance ",
      format(x$acc, digits = 3L), "\n", sep = "")
  if (!is.null(x$sigma)) {
    cat("Posterior mean of sigma:", format(mean(x$sigma), digits = digits),
        "\n")
  }
  invisible(x)
}

#' The result of bartfx() from the chain's output r (before keep).
#' @noRd
.bartout <- function(r, fam, newx, level, ctl, lev, moves, nm) {
  tf <- if (fam == "binomial") stats::pnorm else identity
  o <- list(fit = .bartsm(tf(r$ftr), level),
            pred = if (!is.null(newx)) .bartsm(tf(r$fte), level),
            sigma = if (fam == "gaussian") r$sig, dtr = tf(r$ftr),
            dte = if (!is.null(newx)) tf(r$fte),
            acc = r$acc / (ctl[2L] * (ctl[3L] + ctl[4L])), off = r$off,
            fam = fam, lev = lev, ntree = ctl[2L], ndpost = ctl[3L],
            level = level, moves = moves,
            varcount = .bartvc(r$vcnt, nm))
  o$vip <- .bartvp(o$varcount)
  o
}

#' Posterior summaries of draws (one row per draw): mean, sd and the
#' equal-tailed quantiles (type 7) at `level`.
#' @noRd
.bartsm <- function(d, level) {
  a <- (1 - level) / 2
  data.frame(est = colMeans(d), sd = apply(d, 2L, stats::sd),
             lo = apply(d, 2L, stats::quantile, a, names = FALSE),
             hi = apply(d, 2L, stats::quantile, 1 - a, names = FALSE))
}

#' The splits on each column per kept draw (draws by columns).
#' @noRd
.bartvc <- function(v, nm) {
  dimnames(v) <- list(NULL, nm)
  v
}

#' Variable inclusion proportions (Bleich et al. 2014): the mean over the
#' kept draws of each column's share of the splits (0 for a draw of no split).
#' @noRd
.bartvp <- function(vc) {
  s <- rowSums(vc)
  colMeans(vc / ifelse(s > 0, s, 1))
}

#' The prior and move settings of bartfx() for the core: base, power, k,
#' nu, q (base and q strictly between 0 and 1), sigma's estimate, and the
#' change and swap shares of the moves.
#' @noRd
.bartpar <- function(base, power, k, nu, q, sigest, moves, fn) {
  par <- c(.cknum(base, "base", fn, min = 0, max = 1),
           .cknum(power, "power", fn, min = 0),
           .cknum(k, "k", fn, positive = TRUE),
           .cknum(nu, "nu", fn, positive = TRUE),
           .cknum(q, "q", fn, min = 0, max = 1), sigest,
           if (moves == "all") c(0.4, 0.1) else c(0, 0))
  if (par[1L] %in% c(0, 1) || par[5L] %in% c(0, 1)) {
    .ckstop(fn, "`base` and `q` must be strictly between 0 and 1")
  }
  par
}
