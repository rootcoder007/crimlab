#' Matrix completion with a nuclear-norm penalty for panel data
#'
#' Estimates the effect of a treatment on the treated cells of a panel
#' by imputing their untreated outcomes from a low-rank matrix plus unit
#' and time effects fitted to the untreated cells, with the nuclear norm
#' of the low-rank part penalised (the MC-NNM estimator of Athey,
#' Bayati, Doudchenko, Imbens and Khosravi 2021). Any pattern of
#' treatment is allowed (staggered or switching on and off); the penalty
#' is chosen by cross-validation over held-out untreated cells unless given.
#'
#' It gives no standard error or interval (the paper gives none for the
#' effect; a placebo or bootstrap analysis is left to the user), uses no
#' covariates, and does not weight cells. It does not take doubly robust
#' scores: the method works on the outcome matrix, not on rows with a
#' propensity. The fitted cells of treated units after treatment rest on
#' the untreated cells only: the effect is the mean over the treated
#' cells, not a population quantity.
#'
#' @section Setting, notation and estimand:
#' Units \eqn{i = 1, \dots, N}{i = 1..N} (the sorted distinct `unit`)
#' and times \eqn{t = 1, \dots, T}{t = 1..T} (the sorted distinct
#' `time`; text is sorted byte by byte, as in the C locale) form an
#' \eqn{N \times T}{N x T} matrix with outcome
#' \eqn{Y_{it}}{Y_it} and treatment \eqn{W_{it} \in \{0, 1\}}{W_it in {0,
#' 1}}; a cell absent from the data is unobserved. \eqn{\mathcal{O} =
#' \{(i, t): W_{it} = 0\}}{O = {(i, t): W_it = 0}} is the set of
#' untreated cells present and \eqn{\mathcal{M}}{M} that of treated
#' cells. The model of the untreated potential outcomes is
#' \deqn{Y_{it}(0) = L_{it} + \Gamma_i + \Delta_t + \varepsilon_{it},
#'   \quad E[\varepsilon_{it}] = 0,}{Y_it(0) = L_it + G_i + D_t + eps_it,
#'   E[eps_it] = 0,}
#' with \eqn{L} of low rank, and the estimand the average effect on the
#' treated cells \eqn{\tau = |\mathcal{M}|^{-1} \sum_{(i, t) \in
#' \mathcal{M}} \{Y_{it}(1) - Y_{it}(0)\}}{tau = mean over M of (Y_it(1)
#' - Y_it(0))}.
#'
#' @section Estimator:
#' For a penalty \eqn{\lambda > 0}{lambda > 0},
#' \deqn{(\hat L, \hat\Gamma, \hat\Delta) = \arg\min_{L, \Gamma, \Delta}
#'   \frac{1}{|\mathcal{O}|} \sum_{(i, t) \in \mathcal{O}} (Y_{it} -
#'   L_{it} - \Gamma_i - \Delta_t)^2 + \lambda \lVert L \rVert_*,}{(L, G,
#'   D) = argmin (1 / |O|) sum over O of (Y_it - L_it - G_i - D_t)^2 +
#'   lambda ||L||_*,}
#' \eqn{\lVert L \rVert_*}{||L||_*} the sum of the singular values of
#' \eqn{L}; the unit and time effects are not penalised (the paper's
#' estimator without covariates). Then \eqn{\hat Y_{it}(0) = \hat L_{it}
#' + \hat\Gamma_i + \hat\Delta_t}{Y0_it = L_it + G_i + D_t} for every
#' cell, \eqn{\hat\tau_{it} = Y_{it} - \hat Y_{it}(0)}{tau_it = Y_it -
#' Y0_it} for the treated cells, and \eqn{\hat\tau}{tau} their mean. The
#' effects are reported with \eqn{\sum_t \hat\Delta_t = 0}{sum_t D_t =
#' 0}.
#'
#' @section Algorithm:
#' Block coordinate descent from \eqn{L = 0}, \eqn{\Gamma = \Delta = 0}{G
#' = D = 0}. Each iteration (i) updates the effects by one sweep of means
#' over \eqn{\mathcal{O}}{O}, \eqn{\Gamma_i = \mathrm{mean}_{t: (i, t)
#' \in \mathcal{O}} (Y_{it} - L_{it} - \Delta_t)}{G_i = mean over t of
#' (Y_it - L_it - D_t)}, then \eqn{\Delta_t}{D_t} likewise with the new
#' \eqn{\Gamma}{G}; (ii) updates \eqn{L} by one soft-impute step
#' (Mazumder, Hastie and Tibshirani 2010):
#' \deqn{L \leftarrow \mathcal{S}_{\lambda |\mathcal{O}| / 2}\{P_{\mathcal
#'   O}(Y - \Gamma 1^\top - 1 \Delta^\top) + P_{\mathcal{O}}^\perp(L)\},
#'   }{L <- S_{lambda |O| / 2}(P_O(Y - G 1' - 1 D') + P_O^perp(L)),}
#' \eqn{P_{\mathcal{O}}}{P_O} keeping the cells of \eqn{\mathcal{O}}{O}
#' and zeroing the others, and \eqn{\mathcal{S}_s(A) = U \max(\Sigma - s,
#' 0) V^\top}{S_s(A) = U max(Sigma - s, 0) V'} for the singular value
#' decomposition \eqn{A = U \Sigma V^\top}{A = U Sigma V'} (the threshold
#' \eqn{\lambda |\mathcal{O}| / 2}{lambda |O| / 2} because the loss is
#' divided by \eqn{|\mathcal{O}|}{|O|}). Each step does not increase the
#' objective. It stops when the fitted matrix \eqn{F = \hat L + \hat\Gamma
#' 1^\top + 1 \hat\Delta^\top}{F = L + G 1' + 1 D'} changes by less than
#' `tol` relative, \eqn{\lVert F_{new} - F_{old} \rVert_F / \max(1,
#' \lVert F_{new} \rVert_F) <}{||F_new - F_old||_F / max(1, ||F_new||_F)
#' <} `tol`, or after `maxit` iterations (`conv` is then `FALSE`). Each
#' iteration costs one SVD, \eqn{O(N T \min(N, T))}{O(N T min(N, T))}.
#'
#' @section Choice of the penalty:
#' Without `lam`: \eqn{\lambda_{max} = 2 \sigma_1\{P_{\mathcal{O}}(Y -
#' \hat\Gamma^0 1^\top - 1 \hat\Delta^{0\top})\} / |\mathcal{O}|}{lambda_max
#' = 2 sigma_1(P_O(Y - G0 1' - 1 D0')) / |O|}, \eqn{\sigma_1}{sigma_1} the
#' largest
#' singular value and \eqn{\hat\Gamma^0, \hat\Delta^0}{G0, D0} the
#' effects fitted with \eqn{L = 0}, the smallest penalty at which \eqn{L
#' = 0} solves the problem for those effects; the grid is `nlam` values
#' from \eqn{\lambda_{max}}{lambda_max} to \eqn{\lambda_{max}/100}{
#' lambda_max / 100}, equally spaced on the log scale (a smaller penalty
#' is reached by giving `lam`; the iterations slow down as it falls).
#' The cells of \eqn{\mathcal{O}}{O}, taken time by time and unit by
#' unit within a time (sorted), are dealt at
#' random (seed `seed`) into `nfold` folds; for each fold the estimator is
#' fitted on the other cells along the grid (each fit starting from the
#' previous one) and the mean squared error of \eqn{Y_{it} - \hat
#' Y_{it}(0)}{Y_it - Y0_it} on the fold's cells recorded; the penalty with
#' the least root mean of these errors over the folds is refitted on all
#' of \eqn{\mathcal{O}}{O}. A unit or time with no cell left in a fold's
#' training cells takes the mean effect of the others in that fit.
#'
#' @section Assumptions:
#' The imputation is unbiased when the untreated outcomes follow the
#' model and the pattern of treatment is unrelated to \eqn{\varepsilon}{
#' eps} given \eqn{L, \Gamma, \Delta}{L, G, D} (the treatment may depend
#' on the latent factors in \eqn{L}); the paper bounds the error of
#' \eqn{\hat L}{L} when the untreated cells are numerous enough and not
#' too concentrated. With few untreated cells in the rows and columns of
#' the treated cells the imputation extrapolates.
#'
#' @param y The outcome of each row (one row per unit and time), numbers.
#' @inheritParams didfe
#' @inheritParams ctrhon
#' @param time The period of each row: numbers or labels, sorted by
#'   value; each unit at most once per period.
#' @param trt The treatment of each row: 0 or 1 (or `FALSE` or `TRUE`).
#'   Every unit and every period needs an untreated row.
#' @param lam `NULL` (cross-validation) or the penalty \eqn{\lambda}{
#'   lambda}, a positive number.
#' @param nlam The number of penalties tried, at least 2. Default 10.
#' @param nfold The folds of the cross-validation, at least 2. Default 5.
#' @param tol The relative change of the fit that stops the iterations.
#'   Default `1e-6`.
#' @param maxit The most iterations of one fit. Default 5000.
#' @param seed The seed of the folds; R's random state is restored. Default 1.
#' @return An object of class `mcnnm`, a list: `att`, the mean effect on
#'   the treated cells; `eff`, a data frame of the treated cells (`unit`,
#'   `time`, `y`, `y0` the imputed untreated outcome, `eff`); `y0`, the
#'   N x T matrix \eqn{\hat Y(0)}{Y0} (units by times, named); `l`, the
#'   matrix \eqn{\hat L}{L}; `unit` and `time`, the effects
#'   \eqn{\hat\Gamma}{G} and \eqn{\hat\Delta}{D}, named; `lam`; `cv`, a
#'   data frame of `lam` and `rmse` (`NULL` when `lam` was given);
#'   `rank`, the rank of \eqn{\hat L}{L}; `iter` and `conv` of the final
#'   fit; `nobs`, \eqn{|\mathcal{O}|}{|O|}.
#' @references
#'   Athey, S., Bayati, M., Doudchenko, N., Imbens, G. and Khosravi, K.
#'   (2021). Matrix completion methods for causal panel data models.
#'   *Journal of the American Statistical Association*, 116(536),
#'   1716-1730. \doi{10.1080/01621459.2021.1891924}
#'
#'   Mazumder, R., Hastie, T. and Tibshirani, R. (2010). Spectral
#'   regularization algorithms for learning large incomplete matrices.
#'   *Journal of Machine Learning Research*, 11, 2287-2322.
#' @seealso [ifesc()] for interactive fixed effects, [sdidx()],
#'   [synthc()], [didfe()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' nu <- 20
#' nt <- 12
#' l <- tcrossprod(rnorm(nu), rnorm(nt))
#' p <- expand.grid(unit = seq_len(nu), time = seq_len(nt))
#' p$trt <- as.numeric(p$unit <= 4 & p$time > 8)
#' p$y <- l[cbind(p$unit, p$time)] + p$unit / 10 + 2 * p$trt +
#'   rnorm(nrow(p), sd = 0.1)
#' # a given penalty; leave `lam` out to choose it by cross-validation
#' f <- mcnnm(p$y, p$unit, p$time, p$trt, lam = 0.005)
#' f
#' @export
mcnnm <- function(y, unit, time, trt, lam = NULL, nlam = 10, nfold = 5,
                  tol = 1e-6, maxit = 5000, seed = 1) {
  fn <- "mcnnm"
  p <- .pqpan(fn, y, unit, time, trt)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  st0 <- list(l = 0 * p$o, fe = list(u = 0, t = rep(0, ncol(p$y))))
  cv <- NULL
  if (is.null(lam)) {
    nlam <- .cknum(nlam, "nlam", fn, min = 2, whole = TRUE)
    nfold <- .cknum(nfold, "nfold", fn, min = 2, whole = TRUE)
    seed <- .ckseed(seed, "seed", fn)
    if (sum(p$o) < 2 * nfold) {
      .ckstop(fn, "%d untreated cells cannot make %d folds", sum(p$o),
              nfold)
    }
    f0 <- .pqmc1(p$y, p$o, Inf, st0, tol, maxit)
    a <- p$y - f0$fit
    a[!p$o] <- 0
    lmx <- 2 * svd(a, 0, 0)$d[1L] / sum(p$o)
    if (lmx <= 0) .ckstop(fn, "the untreated cells leave nothing to fit")
    lams <- lmx * 10^seq(0, -2, length.out = nlam)
    cv <- .pqmccv(p, lams, nfold, seed, tol, maxit)
    lam <- lams[which.min(cv$rmse)]
  }
  lam <- .cknum(lam, "lam", fn, positive = TRUE)
  f <- .pqmc1(p$y, p$o, lam, st0, tol, maxit)
  if (!f$conv) {
    warning("mcnnm: no convergence within ", maxit, " iterations",
            call. = FALSE)
  }
  dt <- f$fe$t - mean(f$fe$t)
  gu <- f$fe$u + mean(f$fe$t)
  tr <- which(!is.na(p$d) & p$d == 1, arr.ind = TRUE)
  tr <- tr[order(tr[, 1L], tr[, 2L]), , drop = FALSE]
  e <- data.frame(unit = p$uu[tr[, 1L]], time = p$tt[tr[, 2L]],
                  y = p$y[tr], y0 = f$fit[tr])
  e$eff <- e$y - e$y0
  structure(list(att = mean(e$eff), eff = e, y0 = f$fit, l = f$l,
                 unit = stats::setNames(gu, rownames(p$y)),
                 time = stats::setNames(dt, colnames(p$y)), lam = lam,
                 cv = cv, rank = f$rank, iter = f$iter, conv = f$conv,
                 nobs = sum(p$o)), class = "mcnnm")
}

#' @rdname mcnnm
#' @param x A result of `mcnnm()`.
#' @export
print.mcnnm <- function(x, ...) {
  cat("mcnnm: matrix completion, ", nrow(x[["y0"]]), " units, ",
      ncol(x[["y0"]]), " times, ", nrow(x[["eff"]]), " treated cells\n",
      sep = "")
  cat("lambda ", format(x[["lam"]], digits = 4),
      if (!is.null(x[["cv"]])) " (cross-validated)", ", rank of L ",
      x[["rank"]], "\n", "effect on the treated cells: ",
      format(x[["att"]], digits = 4), "\n", sep = "")
  invisible(x)
}

# Soft-thresholding of the singular values of a by s.
.pqsvt <- function(a, s) {
  v <- svd(a)
  d <- pmax(v$d - s, 0)
  k <- d > 0
  list(l = v$u[, k, drop = FALSE] %*% (d[k] * t(v$v[, k, drop = FALSE])),
       rank = sum(k))
}

# Unit and time effects of r over the observed cells o (N x T logical),
# one sweep from the time effects dt; a unit or time with no observed
# cell takes the mean of the others.
.pqfe <- function(r, o, dt) {
  fill <- function(v) {
    v[!is.finite(v)] <- mean(v[is.finite(v)])
    v
  }
  r[!o] <- NA
  gu <- fill(rowMeans(r - rep(dt, each = nrow(r)), na.rm = TRUE))
  dt <- fill(colMeans(r - gu, na.rm = TRUE))
  list(u = gu, t = dt)
}

# The fit of mcnnm() at penalty lam on the observed cells o, from the
# start st (a list of L and the effects): block descent, the effects by
# a sweep of means, L by a soft-impute step.
.pqmc1 <- function(y, o, lam, st, tol, maxit) {
  l <- st$l
  fe <- st$fe
  s <- lam * sum(o) / 2
  fit <- l + outer(rep_len(fe$u, nrow(l)), fe$t, "+")
  it <- 0L
  conv <- FALSE
  while (it < maxit) {
    it <- it + 1L
    fe <- .pqfe(y - l, o, fe$t)
    a <- y - outer(fe$u, fe$t, "+")
    a[!o] <- l[!o]
    sv <- .pqsvt(a, s)
    l <- sv$l
    nf <- l + outer(fe$u, fe$t, "+")
    ch <- sqrt(sum((nf - fit)^2)) / max(1, sqrt(sum(nf^2)))
    fit <- nf
    if (ch < tol) {
      conv <- TRUE
      break
    }
  }
  list(l = l, fe = fe, fit = fit, rank = sv$rank, iter = it, conv = conv)
}

# The panel as an N x T matrix of outcomes and of treatment, with the
# cells present; refusals in the words of mcnnm().
.pqpan <- function(fn, y, unit, time, trt) {
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  n <- length(y)
  if (length(unit) != n || length(time) != n) {
    .ckstop(fn, "`unit` and `time` must have one value per value of `y`")
  }
  if (anyNA(unit) || anyNA(time)) {
    .ckstop(fn, "`unit` and `time` must not be missing")
  }
  if (is.logical(trt)) trt <- trt + 0
  trt <- .pqvec(trt, "trt", fn, n)
  if (!all(trt %in% c(0, 1))) .ckstop(fn, "`trt` must be 0 or 1")
  uu <- sort(unique(unit), method = "radix")
  tt <- sort(unique(time), method = "radix")
  iu <- match(unit, uu)
  it <- match(time, tt)
  if (anyDuplicated(cbind(iu, it))) {
    .ckstop(fn, "unit `%s` appears twice at time `%s`",
            unit[anyDuplicated(cbind(iu, it))],
            time[anyDuplicated(cbind(iu, it))])
  }
  dn <- list(as.character(uu), as.character(tt))
  ym <- matrix(NA_real_, length(uu), length(tt), dimnames = dn)
  dm <- matrix(NA_real_, length(uu), length(tt), dimnames = dn)
  ym[cbind(iu, it)] <- y
  dm[cbind(iu, it)] <- trt
  o <- !is.na(dm) & dm == 0
  if (any(rowSums(o) == 0)) {
    .ckstop(fn, "unit `%s` has no untreated period", dn[[1L]][
      which(rowSums(o) == 0)[1L]])
  }
  if (any(colSums(o) == 0)) {
    .ckstop(fn, "time `%s` has no untreated unit", dn[[2L]][
      which(colSums(o) == 0)[1L]])
  }
  if (!any(dm == 1, na.rm = TRUE)) .ckstop(fn, "no row is treated")
  list(y = ym, d = dm, o = o, uu = uu, tt = tt)
}

# The cross-validated penalty: RMSE on each fold of untreated cells
# along the path lams, warm-started.
.pqmccv <- function(p, lams, nfold, seed, tol, maxit) {
  oc <- which(p$o)
  fo <- .clseed(seed, sample(rep_len(seq_len(nfold), length(oc))))
  mse <- matrix(NA_real_, nfold, length(lams))
  for (k in seq_len(nfold)) {
    ok <- p$o
    ok[oc[fo == k]] <- FALSE
    st <- list(l = 0 * p$o, fe = list(u = 0, t = rep(0, ncol(p$y))))
    for (j in seq_along(lams)) {
      f <- .pqmc1(p$y, ok, lams[j], st, tol, maxit)
      st <- f
      h <- oc[fo == k]
      mse[k, j] <- mean((p$y[h] - f$fit[h])^2)
    }
  }
  data.frame(lam = lams, rmse = sqrt(colMeans(mse)))
}
