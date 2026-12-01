# Risk-assessment family (rsk): the learner comparison protocol (held-out
# test cases, tuning by cross-validation inside the training cases, nested
# cross-validation for honest estimates).

#' Comparison of learners by held-out cases and nested cross-validation
#'
#' The protocol of Zeng, Ustun and Rudin (2017) for comparing classifiers
#' of a 0/1 outcome: a share of the cases is held out as a test set; on
#' the rest, each learner is tuned by K-fold cross-validation for each
#' weight given to the positive class, refitted on all training cases with
#' the chosen value, and judged by its true and false positive rates, AUC,
#' error and size on the training cases, by nested cross-validation and on
#' the test cases. Tuning never sees the cases on which a reported figure
#' is computed.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i}
#' and an outcome \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}}. They are split
#' into test cases \eqn{T} and training cases \eqn{S}. A learner is a pair
#' of functions: `fit(x, y, w, par)` returns a model from cases with case
#' weights \eqn{w} and a tuning value `par`, and `pred(m, newx)` returns
#' probabilities \eqn{\hat p(x)}{p(x)}; optionally `grid`, a list of tuning
#' values, and `size(m)`, the size of a model. The built-in learners have
#' the names [suplrn()] uses: `"glm"` (logistic regression by weighted
#' maximum likelihood, [stats::glm.fit()] with the quasi-binomial family so
#' that weights need not be whole), `"lasso"` ([enpath()] with
#' `fam = "binomial"` and the weights as its `w`, so that the loss of row
#' \eqn{i} is weighted by \eqn{w_i / \sum_k w_k}{w_i / sum_k w_k}, the
#' penalty chosen by its own 5-fold cross-validation at the least weighted
#' deviance, folds dealt round robin in row order) and `"forest"`
#' ([rfor()] on the 0/1 outcome, 500 trees, its bootstrap bags drawn with
#' probabilities \eqn{w_i / \sum_k w_k}{w_i / sum_k w_k}, its predictions
#' clipped to \[0, 1\]). Class weights \eqn{w_i = c} for
#' \eqn{y_i = 1} and 1 for \eqn{y_i = 0} take each value \eqn{c} of `cw`
#' (the \eqn{W^+}{W+} of Zeng, Ustun and Rudin; Berk 2019, sec. 5.3, uses
#' such weights to set the cost ratio).
#'
#' @section Tuning:
#' For training cases \eqn{R} (all of \eqn{S}, or \eqn{S} without an
#' outer fold), the cases of \eqn{R} are dealt round robin in their order
#' into `nfold` inner folds \eqn{R_1, \dots, R_K}{R_1, ..., R_K}; for
#' each grid value \eqn{\gamma}{g},
#' \deqn{\mathrm{cv}(\gamma) = \frac{\sum_k \sum_{i \in R_k} w_i\,
#'   \mathbf{1}\{\mathbf{1}[\hat p_{-k}(x_i; \gamma) > c] \ne y_i\}}
#'   {\sum_{i \in R} w_i},}{cv(g) = sum_k sum_(i in R_k) w_i 1{1[p_-k(x_i;
#'   g) > c] != y_i} / sum_(i in R) w_i,}
#' the weighted error at the cut \eqn{c} (`cut`) of the model fitted
#' without fold \eqn{k}; the value of least \eqn{\mathrm{cv}}{cv} (the
#' first in `grid` on ties) is refitted on all of \eqn{R}. A learner
#' without a grid is fitted once.
#'
#' @section What is reported:
#' For each learner and class weight, three rows: `train`, the refitted
#' model on the cases of \eqn{S} it was fitted to (optimistic); `cv`, the
#' nested cross-validation estimate: the cases of \eqn{S} are split into
#' outer folds (`fold`, or a shuffle of them dealt round robin from
#' `seed`), and the cases of each outer fold are predicted by a model
#' tuned and fitted, as above, on the other outer folds only, the measures
#' being computed on all such held-out predictions pooled; `test`, the
#' refitted model on \eqn{T}. The measures are
#' \deqn{\mathrm{tpr} = \frac{\#\{\hat p > c, y = 1\}}{\#\{y = 1\}}, \quad
#'   \mathrm{fpr} = \frac{\#\{\hat p > c, y = 0\}}{\#\{y = 0\}},}{tpr =
#'   #{p > c, y = 1} / #{y = 1}, fpr = #{p > c, y = 0} / #{y = 0},}
#' the AUC (Mann-Whitney, ties one half), the unweighted error, and `size`
#' of the refitted model. No interval is given; with few test cases the
#' test figures are noisy.
#'
#' @section Assumptions and conventions:
#' The cases are exchangeable; the test split and the folds are random
#' unless given. `seed` sets R's generator for the split and the outer
#' folds and restores it afterwards; the inner folds are deterministic.
#' Every built-in learner takes the class weights; a learner given as a
#' list is handed them as `w` and must use them itself. Missing values
#' are refused.
#' Failures of a learner are not caught. Time: about \eqn{(K + 1)(K
#' |\mathrm{grid}| + 1)}{(K + 1)(K |grid| + 1)} fits per learner and class
#' weight.
#'
#' @section What it does not do:
#' It does not stratify the folds by outcome, repeat the split, test
#' differences between learners, or choose the cut (see [cstcut()] on the
#' cross-validated predictions).
#'
#' @param x The predictors: a numeric matrix or data frame, one row per
#'   case; for `print()`, a result of `lrncmp()`.
#' @inheritParams eqbase
#' @inheritParams cstcut
#' @inheritParams ctrhon
#' @param lrns The learners: built-in names (`"glm"`, `"lasso"`,
#'   `"forest"`), or a named list whose elements are such a name or a list
#'   with functions `fit(x, y, w, par)` and `pred(m, newx)` and optionally
#'   `grid` (a list of tuning values) and `size(m)`
#'   (default `c("glm", "lasso", "forest")`).
#' @param test The test cases: a share of the cases in (0, 1) drawn at
#'   random, or a logical vector, one per case (default `1/3`).
#' @param nfold The number of inner and outer folds: one whole number, at
#'   least 2 (default 5).
#' @param cw The weights of the positive class: positive numbers (default 1).
#' @param fold `NULL` (the default) for a shuffle of the training cases
#'   dealt round robin into `nfold` folds from `seed`, or the outer fold of
#'   each training case (in the order of the training cases): whole numbers
#'   from 1 to the number of folds, each used.
#' @param cut The cut on the probabilities: a number in (0, 1). Default 0.5.
#' @param seed The seed of the split and the outer folds: one whole number
#'   (default 1).
#' @return A list of class `"lrncmp"`:
#'   \item{tab}{A data frame with one row per learner, class weight and set
#'     (`train`, `cv`, `test`): `lrn`, `cw`, `set`, `tpr`, `fpr`, `auc`,
#'     `err`, `size`, `par` (the index in `grid` chosen for the refitted
#'     model).}
#'   \item{test}{The indices of the test cases.}
#'   \item{fold}{The outer fold of each training case.}
#' @references Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable
#'   classification models for recidivism prediction. *Journal of the
#'   Royal Statistical Society, Series A*, 180(3), 689-722.
#'   \doi{10.1111/rssa.12227}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer. \doi{10.1007/978-3-030-02272-3}
#'
#'   Varma, S. and Simon, R. (2006). Bias in error estimation when using
#'   cross-validation for model selection. *BMC Bioinformatics*, 7, 91.
#'   \doi{10.1186/1471-2105-7-91}
#' @seealso [suplrn()], [optbs()], [rskslm()], [cstcut()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(300 * 3), 300)
#' y <- rbinom(300, 1, plogis(-1 + x[, 1]))
#' stump <- list(
#'   fit = function(x, y, w, par) par,
#'   pred = function(m, newx) as.numeric(newx[, 1] > m),
#'   grid = list(-1, 0, 1)
#' )
#' r <- lrncmp(x, y, list(glm = "glm", stump = stump), cw = c(1, 2),
#'             nfold = 3)
#' r$tab
#' @export
lrncmp <- function(x, y, lrns = c("glm", "lasso", "forest"), test = 1 / 3,
                   nfold = 5, cw = 1, fold = NULL, cut = 0.5, seed = 1) {
  fn <- "lrncmp"
  x <- .rkx(x, fn)
  n <- nrow(x)
  y <- .rkbin(y, "y", fn, n, both = TRUE)
  ls <- .rklrns(lrns, fn)
  k <- as.integer(.cknum(nfold, "nfold", fn, min = 2, whole = TRUE))
  cw <- .cknum(cw, "cw", fn, scalar = FALSE, positive = TRUE)
  cut <- .cknum(cut, "cut", fn)
  if (cut <= 0 || cut >= 1) {
    .ckstop(fn, "`cut` must be strictly between 0 and 1")
  }
  sp <- .rksd(seed, fn, .rklsplit(test, fold, n, k, fn))
  tr <- sp$tr
  if (length(unique(y[tr])) < 2L) {
    .ckstop(fn, "the training cases hold one outcome only")
  }
  rows <- list()
  for (nm in names(ls)) {
    for (wv in cw) {
      rows[[length(rows) + 1L]] <- .rklrn1(ls[[nm]], nm, wv, x, y, sp, k,
                                           cut, fn)
    }
  }
  out <- list(tab = do.call(rbind, rows), test = sp$te, fold = sp$fold)
  class(out) <- "lrncmp"
  out
}

#' @rdname lrncmp
#' @export
print.lrncmp <- function(x, digits = 4, ...) {
  cat(sprintf("Learners on %d test cases, tuned inside the training cases\n",
              length(x$test)))
  print(x$tab, digits = digits, row.names = FALSE)
  invisible(x)
}

#' The built-in learners, by the names suplrn() uses: fit(x, y, w, par)
#' and pred(m, newx) giving probabilities, size(m) the number of non-zero
#' coefficients; each fit uses the case weights w.
#' @noRd
.rklrnb <- function(nm) {
  switch(nm,
    glm = list(
      fit = function(x, y, w, par) {
        f <- stats::glm.fit(cbind(1, x), y, weights = w,
                            family = stats::quasibinomial())
        b <- f$coefficients
        b[is.na(b)] <- 0
        b
      },
      pred = function(m, newx) stats::plogis(drop(cbind(1, newx) %*% m)),
      size = function(m) sum(m[-1L] != 0), grid = NULL
    ),
    lasso = list(
      fit = function(x, y, w, par) {
        f <- enpath(x, y, fam = "binomial", alpha = 1,
                    fold = rep_len(seq_len(5L), length(y)), w = w)
        k <- which(f$lambda == f$lmin)[1L]
        c(f$a0[k], f$beta[, k])
      },
      pred = function(m, newx) stats::plogis(drop(cbind(1, newx) %*% m)),
      size = function(m) sum(m[-1L] != 0), grid = NULL
    ),
    forest = list(
      fit = function(x, y, w, par) list(x = x, y = y, w = w),
      pred = function(m, newx) {
        pmin(1, pmax(0, rfor(m$x, m$y, newx = newx, seed = 1, w = m$w)$pred))
      },
      size = function(m) NA_real_, grid = NULL
    ),
    NULL
  )
}

#' The learners as a named list of lists (fit, pred, size, grid).
#' @noRd
.rklrns <- function(lrns, fn) {
  if (is.character(lrns)) {
    lrns <- as.list(lrns)
    names(lrns) <- unlist(lrns)
  }
  if (!is.list(lrns) || !length(lrns) || is.null(names(lrns)) ||
        anyNA(names(lrns)) || !all(nzchar(names(lrns))) ||
        anyDuplicated(names(lrns))) {
    .ckstop(fn, "`lrns` must name learners: built-in names or a named list")
  }
  out <- lapply(names(lrns), function(k) {
    l <- lrns[[k]]
    if (is.character(l)) {
      b <- if (length(l) == 1L) .rklrnb(l)
      if (is.null(b)) {
        .ckstop(fn, "learner %s is not one of \"glm\", \"lasso\", \"forest\"",
                k)
      }
      return(b)
    }
    if (!is.list(l) || !is.function(l$fit) || !is.function(l$pred)) {
      .ckstop(fn, "learner %s must be a list with functions `fit` and `pred`",
              k)
    }
    if (is.null(l$size)) l$size <- function(m) NA_real_
    l
  })
  names(out) <- names(lrns)
  out
}

#' Mean weighted 0-1 error of probabilities p at cut c.
#' @noRd
.rkwerr <- function(p, y, w, c) {
  sum(w * ((p > c) != (y == 1L))) / sum(w)
}

#' Inner cross-validation over the learner's grid on rows (x, y, w):
#' folds dealt round robin in row order; the grid value of least mean
#' weighted error, the first on ties. Returns its index (1 without a grid).
#' @noRd
.rktune <- function(l, x, y, w, nfold, cut) {
  g <- l$grid
  if (length(g) < 2L) {
    return(1L)
  }
  f <- rep_len(seq_len(nfold), length(y))
  e <- vapply(seq_along(g), function(j) {
    p <- numeric(length(y))
    for (k in seq_len(nfold)) {
      i <- f == k
      m <- l$fit(x[!i, , drop = FALSE], y[!i], w[!i], g[[j]])
      p[i] <- l$pred(m, x[i, , drop = FALSE])
    }
    .rkwerr(p, y, w, cut)
  }, 0)
  which.min(e)
}

#' Tune on (x, y, w), refit with the chosen value; returns the model and
#' the index of the value.
#' @noRd
.rktfit <- function(l, x, y, w, nfold, cut) {
  j <- .rktune(l, x, y, w, nfold, cut)
  list(m = l$fit(x, y, w, l$grid[[j]]), j = j)
}

#' tpr, fpr, AUC and unweighted error of probabilities p at cut c.
#' @noRd
.rkmet <- function(p, y, c) {
  f <- p > c
  c(tpr = mean(f[y == 1L]), fpr = mean(f[y == 0L]),
    auc = if (length(unique(y)) == 2L) .rkauc(p, y) else NaN,
    err = mean(f != (y == 1L)))
}

#' The test split and the outer folds of lrncmp().
#' @noRd
.rklsplit <- function(test, fold, n, k, fn) {
  if (is.logical(test)) {
    if (length(test) != n || anyNA(test)) {
      .ckstop(fn, "`test` must be a share or TRUE/FALSE for each case")
    }
    te <- which(test)
  } else {
    s <- .cknum(test, "test", fn)
    if (s <= 0 || s >= 1) {
      .ckstop(fn, "`test` must be a share strictly between 0 and 1")
    }
    te <- sort(sample.int(n, round(s * n)))
  }
  tr <- setdiff(seq_len(n), te)
  if (length(tr) < k || !length(te)) {
    .ckstop(fn, "the split leaves %d training and %d test cases: too few",
            length(tr), length(te))
  }
  if (is.null(fold)) {
    fold <- integer(length(tr))
    fold[sample.int(length(tr))] <- rep_len(seq_len(k), length(tr))
  } else {
    fold <- .rkfold(fold, length(tr), fn)
  }
  list(tr = tr, te = te, fold = fold)
}

#' The three rows of one learner and class weight.
#' @noRd
.rklrn1 <- function(l, nm, c, x, y, sp, k, cut, fn) {
  w <- ifelse(y == 1L, c, 1)
  tr <- sp$tr
  xt <- x[tr, , drop = FALSE]
  f <- .rktfit(l, xt, y[tr], w[tr], k, cut)
  pcv <- numeric(length(tr))
  for (j in seq_len(max(sp$fold))) {
    i <- sp$fold == j
    g <- .rktfit(l, xt[!i, , drop = FALSE], y[tr][!i], w[tr][!i], k, cut)
    pcv[i] <- l$pred(g$m, xt[i, , drop = FALSE])
  }
  m <- rbind(
    train = .rkmet(l$pred(f$m, xt), y[tr], cut),
    cv = .rkmet(pcv, y[tr], cut),
    test = .rkmet(l$pred(f$m, x[sp$te, , drop = FALSE]), y[sp$te], cut)
  )
  data.frame(lrn = nm, cw = c, set = rownames(m), m,
             size = as.numeric(l$size(f$m)), par = f$j,
             stringsAsFactors = FALSE, row.names = NULL)
}
