#' Random forest for regression and probabilities
#'
#' Grows a random forest (Breiman 2001) on `x` and `y` and returns its
#' mean prediction at the rows of `newx` and its out-of-bag prediction at
#' each row of `x`. Each tree is grown on a bag of rows drawn from `x`, as
#' deep as `minnode` allows, choosing at each node the best of `mtry`
#' columns drawn at random by the reduction in the sum of squares; for a
#' 0/1 outcome this is the Gini split, and the forest's mean is a
#' probability, as in a probability forest of 'ranger'.
#'
#' Each column is cut once, at its own order statistics, into at most 256
#' bins: every split between neighbouring values when a column has at
#' most 256 distinct values (as an exact search finds), and splits at 255
#' quantiles otherwise. A node's best split then comes from one pass over
#' its rows, and the forest depends on each column only through the order
#' of its values: a strictly increasing transform of a column changes
#' nothing. The forest is not bit-for-bit that of 'ranger' (it draws its
#' own random numbers and uses quantile bins on columns of many values);
#' tests compare their errors on known functions instead.
#'
#' For forecasts whose errors have unequal costs Berk (2019, sec. 5.5) builds
#' the costs into a classification forest by drawing each tree's sample
#' stratified by class. Here case weights with `repl = TRUE`, larger for the
#' costlier class, shift the class mix of the bags in expectation; or the
#' probabilities are cut: by his eq. 4.3 the class of least expected cost is
#' failure when the probability exceeds \eqn{R_{fp} / (R_{fp} + R_{fn})}{Rfp /
#' (Rfp + Rfn)}, \eqn{R_{fp}}{Rfp} and \eqn{R_{fn}}{Rfn} the costs of a false
#' positive and a false negative.
#'
#' Berk and Hyatt (2015, sec. IV) describe the classification forest used for
#' sentencing forecasts, which classifies by the plurality of the trees' votes
#' and uses each row's out-of-bag trees as test data; `rfor()` averages the
#' trees instead (for a 0/1 outcome, a probability) and returns the out-of-bag
#' average as `oob`.
#'
#' @section Setting, notation and algorithm:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with \eqn{x_i \in
#' \mathbb{R}^p}{x_i in R^p} and \eqn{y_i}; trees \eqn{b = 1, \dots,
#' B}{b = 1, ..., B} (`ntree`), each grown on a bag \eqn{S_b}; \eqn{L_b(x)}
#' the leaf of tree \eqn{b} holding \eqn{x} and \eqn{\bar y_{L}}{ybar_L}
#' its mean (over the honest half when `hon`). The prediction is
#' \deqn{\hat f(x) = \frac{1}{B} \sum_b \bar y_{L_b(x)},}{f(x) = (1 / B)
#' sum_b ybar_(L_b(x)),}
#' and the out-of-bag prediction of row \eqn{i} the same mean over the
#' trees with \eqn{i \notin S_b}{i not in S_b}.
#' A node is split when it holds more than `minnode` rows, at the best of
#' `mtry` columns drawn at random, by the binned search above
#' (one pass per column, \eqn{O(m \cdot 256)}{O(m 256)} per node of
#' \eqn{m} rows); the draws come from the package's generator at
#' `seed`. Nothing is iterated to convergence. The estimand is
#' \eqn{E[y \mid x]}{E[y | x]} (for 0/1 outcomes \eqn{P(y = 1 \mid x)}{P(y
#' = 1 | x)}); no standard error or interval is returned.
#'
#' @section Assumptions:
#' The rows are exchangeable draws from the population the predictions
#' are for; the out-of-bag error estimates the error on new rows only
#' then. The forest is consistent under conditions on the tree growth
#' (subsampling, honesty, regular splits; Wager and Athey 2018) that the
#' defaults do not all meet: read the predictions as a fitted function,
#' not as estimates with known error.
#'
#' @section Case weights:
#' Case weights \eqn{w_i > 0}{w_i > 0} (`w`) enter in one of two ways, so
#' that the forest is grown for the population in which row \eqn{i}
#' counts \eqn{w_i} times, and the weights are never applied twice. With
#' `repl = TRUE` each of the \eqn{m = \mathrm{round}(f n)}{m = round(f n)}
#' draws of a bag (\eqn{f} = `frac`) is row \eqn{i} with probability
#' \eqn{w_i / \sum_k w_k}{w_i / sum_k w_k}, as the `case.weights` of
#' 'ranger', and each draw then counts once in the tree. With
#' `repl = FALSE` the bag is drawn as without weights (all the rows when
#' `frac = 1`), and the rows of a node \eqn{N} carry their weights: its
#' value is \eqn{\bar y_N = \sum_{i \in N} w_i y_i / \sum_{i \in N}
#' w_i}{ybar_N = sum_(i in N) w_i y_i / sum_(i in N) w_i}, and the split
#' of \eqn{N} into \eqn{L} and \eqn{R} maximises
#' \deqn{\frac{(\sum_{i \in L} w_i y_i)^2}{\sum_{i \in L} w_i} +
#' \frac{(\sum_{i \in R} w_i y_i)^2}{\sum_{i \in R} w_i},}{(sum_(i in L)
#' w_i y_i)^2 / sum_(i in L) w_i + (sum_(i in R) w_i y_i)^2 / sum_(i in R)
#' w_i,}
#' which is to minimise the weighted sum of squares \eqn{\sum_{c \in \{L,
#' R\}} \sum_{i \in c} w_i (y_i - \bar y_c)^2}{sum_c sum_(i in c) w_i (y_i
#' - ybar_c)^2}; the honest leaf means are weighted alike. A split must
#' improve on no split by more than a relative 1e-12, and the first such
#' best split in the order of columns tried and of cut points is kept.
#' `minnode` and `imb` count rows, not weights, and the out-of-bag
#' prediction is the unweighted mean over the trees that left the row
#' out. Whole-number weights: with `repl = FALSE`, `frac = 1`,
#' `minnode = 1` and `imb = 0` the trees predict the rows of `x` as the
#' trees grown on the rows written out \eqn{w_i} times (tests); with
#' `repl = TRUE` the bags have the distribution of bags of the same size
#' drawn from those copies, so the two forests agree in distribution, not
#' draw for draw (tests: the mean of a forest of unsplit trees is the
#' weighted mean of `y` within its Monte Carlo error, and forests with
#' splits agree within theirs). Without `w` every row weighs 1 and the
#' forest is the unweighted one, draw for draw. The
#' weights are not a sampling design: no variance is computed from them.
#'
#' @param x The predictors: a numeric matrix with at least two rows, no
#'   missing values.
#' @param y The outcome: one finite number per row of `x`; 0 or 1 for a
#'   probability.
#' @param newx The rows to predict: a numeric matrix with the columns of
#'   `x`. Default `x`.
#' @inheritParams enpath
#' @inheritParams ctrhon
#' @inheritParams rfcls
#' @param mtry The columns tried at each split: `NULL` for `min(ceiling(
#'   sqrt(p) + 20), p)`, `p` the number of columns (the rule of 'grf'), or a
#'   whole number from 1 to the number of columns.
#' @param minnode Nodes of at most this many rows are not split: one whole
#'   number, at least 1. Default 5, the default of 'ranger' for regression
#'   (10 for probabilities).
#' @param frac The size of each bag as a share of the rows of `x`: above 0,
#'   at most 1. Default 1.
#' @param repl `TRUE` (the default) to draw bags with replacement, `FALSE`
#'   without.
#' @param hon `TRUE` for honest trees (Wager and Athey 2018): each bag is
#'   shuffled, its first half places the splits and its second half sets
#'   the leaf means (a leaf without such rows takes the mean of its deepest
#'   ancestor that has some). Needs bags of at least two rows.
#' @param imb Each child of a split must hold at least this share of its
#'   node's rows (and one row): one number from 0 to below 0.5. Default 0
#'   ('grf' uses 0.05).
#' @param seed The seed of the draws: one number, at least 0. The same
#'   seed and data give the same forest. Default 1.
#' @section Kept forest:
#' With `keep = TRUE` the result also holds `mdl`, the trees, so that
#' `predict(f, newx)` forecasts new rows (Berk 2019,
#' ch. 8, forecasts in production) without growing the forest again. A
#' tree's node \eqn{k} with column \eqn{j_k \ge 0}{j_k >= 0} sends a row
#' \eqn{x} to its left child when \eqn{x_{j_k} \le c_k}{x_(j_k) <= c_k},
#' \eqn{c_k} the cut point of the bin the split was found at; a leaf
#' carries its value \eqn{v_k} (with `hon = TRUE`, the estimation mean of
#' its deepest ancestor, itself included, that holds estimation rows). The
#' forecast is
#' \deqn{\hat f(x) = \frac{1}{B} \sum_{b = 1}^{B} v_{\ell_b(x)},}{f(x) =
#' (1 / B) sum_(b = 1..B) v_(l_b(x)),}
#' \eqn{\ell_b(x)}{l_b(x)} the leaf of tree \eqn{b} that \eqn{x} reaches
#' and \eqn{B} = `ntree`; since a row's bin is at most \eqn{b} exactly
#' when the row is at most the \eqn{b}-th cut point, this is `pred` of a
#' fit with the same arguments and that `newx`, to the last bit (tests).
#' A tree has at most \eqn{2m + 1}{2 m + 1} nodes, \eqn{m} the rows of a
#' bag, so the kept forest takes up to `ntree` \eqn{(2m + 1)}{(2 m + 1)}
#' times 28 bytes while it is grown. No out-of-bag quantity is computed
#' for new rows, and the training data are not kept.
#' [rfprd()] forecasts from the kept forest in every language, and
#' [frmdl()] writes it as JSON and reads it back.
#'
#' @param keep `TRUE` to keep the trees in the result (`mdl`, class
#'   `rfor`) for `predict()`.
#' @param ijv `TRUE` to add `var` and `se`, the infinitesimal-jackknife
#'   variance of each prediction at `newx` and its square root (needs `w =
#'   NULL`; see its section).
#' @section Variance of a prediction (ijv = TRUE):
#' The infinitesimal jackknife of Wager, Hastie and Efron (2014), as Berk
#' (2016, ch. 5) presents inference for forests. With \eqn{N_{bi}} the
#' times row \eqn{i} is in the bag of tree \eqn{b} (replayed from the
#' forest's own draws), \eqn{t_b(x)} the tree's prediction and \eqn{B} =
#' `ntree`,
#' \deqn{C_i(x) = \frac{1}{B} \sum_b (N_{bi} - \bar N_i)(t_b(x) - \bar
#'   t(x)).}{C_i(x) = (1/B) sum_b (N_bi - mean_b N_bi)(t_b(x) - mean_b
#'   t_b(x)).}
#' With bags drawn with replacement, `var` is the bias-corrected
#' \eqn{\hat V_{IJ-U} = \sum_i C_i^2 - \frac{n}{B^2} \sum_b (t_b(x) -
#' \bar t(x))^2}{V_IJ-U = sum_i C_i^2 - (n / B^2) sum_b (t_b(x) -
#' tbar(x))^2} (their eq. 7; derived for bags of \eqn{n} rows, `frac =
#' 1`); without replacement (subsamples of \eqn{s} rows) it is
#' \eqn{\frac{n-1}{n} (\frac{n}{n-s})^2 \sum_i C_i^2}{(n-1)/n (n/(n-s))^2
#' sum_i C_i^2} (Wager and Athey 2018, eq. 8). `se` is the square root of
#' `var` cut at 0 (the corrected estimate can be negative when `ntree` is
#' small: Wager, Hastie and Efron advise \eqn{B} of the order of
#' \eqn{n}). It estimates the variance of the forest's prediction over
#' samples, not its bias, so an interval \eqn{\hat f(x) \pm z\, se}{f(x)
#' +/- z se} covers the forest's expectation, not \eqn{E[Y \mid X =
#' x]}{E[Y | X = x]}, unless the trees are honest and the subsamples
#' small (Wager and Athey 2018). Time \eqn{O(n B n_x)}{O(n B nx)}.
#' @param object An `rfor` result fitted with `keep = TRUE`.
#' @section Defaults: The defaults were chosen by test error against the true
#'   function over four data-generating functions (a sparse linear one,
#'   Friedman's, a step-and-curve one and a probability), p = 20 and 200,
#'   ten seeds each (`dev/rftune.R`). Like for like (the same trees, `mtry`,
#'   node size, half-samples without replacement, `imb = 0.05`, honest or
#'   not), `rfor()` and 'grf' have test errors within 1 to 3 per cent of
#'   each other, inside two standard errors in almost every cell. The one
#'   setting that mattered was `mtry`: the rule of 'grf' lowers the error
#'   against the square root of `p` by 30 to 50 per cent on the sparse and
#'   step functions, so it is the default. Bags of all rows drawn with
#'   replacement gave the lowest error with that `mtry` in most cells; honest
#'   trees and half-samples raised the error of the predictions (honesty
#'   serves inference, not prediction), so both are options, off by
#'   default. Nodes of 5 rows are left unsplit, as both packages do.
#' @return A list: `pred`, the predictions at the rows of `newx`, and
#'   `oob`, the out-of-bag prediction at each row of `x` (`NaN` for a row
#'   that every tree's bag holds); with `keep = TRUE` also `mdl`, the
#'   trees (`off`, the first node of each tree and one past the last;
#'   `var`, the column of each node from 0, -1 for a leaf; `cut`; `lft`
#'   and `rgt`, the children from 0; `val`, the leaf values; `p`, the
#'   columns; and first `fmt`, `ver` and `kind`, as [rfprd()] documents
#'   them); kept or not, the class `rfor`. `predict()` returns the forecasts at
#'   the rows of `newx`, one number per row.
#' @references Breiman, L. (2001). Random forests. *Machine Learning*,
#'   45(1), 5-32. \doi{10.1023/A:1010933404324}
#'
#'   Wager, S. and Athey, S. (2018). Estimation and inference of
#'   heterogeneous treatment effects using random forests. *Journal of the
#'   American Statistical Association*, 113(523), 1228-1242.
#'   \doi{10.1080/01621459.2017.1319839}
#'
#'   Wager, S., Hastie, T. and Efron, B. (2014). Confidence intervals for
#'   random forests: the jackknife and the infinitesimal jackknife.
#'   *Journal of Machine Learning Research*, 15, 1625-1651.
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
#'   Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Berk, R. A. and Hyatt, J. M. (2015). Machine learning forecasts of risk to
#'   inform sentencing decisions. *Federal Sentencing Reporter*, 27(4), 222-228.
#'   \doi{10.1525/fsr.2015.27.4.222}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(400 * 4), 400)
#' y <- sin(2 * x[, 1]) + x[, 2] + rnorm(400, sd = 0.3)
#' f <- rfor(x, y, ntree = 100)
#' mean((f$oob - y)^2)
#' # a kept forest forecasts new rows without growing it again
#' k <- rfor(x, y, ntree = 100, keep = TRUE)
#' predict(k, x[1:3, ])
#' @export
rfor <- function(x, y, newx = x, ntree = 500, mtry = NULL, minnode = 5,
                 frac = 1, repl = TRUE, hon = FALSE, imb = 0, seed = 1,
                 w = NULL, keep = FALSE, ijv = FALSE) {
  r <- .Call(C_clab_r_rfor, x, y, newx, ntree, mtry, minnode, frac, repl,
             hon, imb, seed, w, keep)
  if (isTRUE(ijv)) {
    if (!is.null(w)) .ckstop("rfor", "`ijv` needs `w` = NULL")
    v <- .sv("rfijv", list(x = as.matrix(x), y = y, newx = as.matrix(newx),
                           ntree = ntree, mtry = mtry, minnode = minnode,
                           frac = frac, repl = repl, hon = hon, imb = imb,
                           seed = seed))
    r$var <- v$var
    r$se <- v$se
  }
  if (!is.null(r$mdl)) {
    # the model in the order of the portable form (see rfprd())
    r$mdl <- c(.frhead("rfor", r$mdl$p),
               r$mdl[c("off", "var", "cut", "lft", "rgt", "val")])
  }
  # kept or not, as rfcls(): rfprd() and predict() then say the forest was
  # not kept
  class(r) <- "rfor"
  r
}

#' @rdname rfor
#' @export
predict.rfor <- function(object, newx, ...) {
  fn <- "predict.rfor"
  m <- object$mdl
  if (is.null(m)) {
    .ckstop(fn, "the forest was not kept: fit it with `keep = TRUE`")
  }
  newx <- .rfnewx(newx, m$p, fn)
  nn <- length(m$var)
  B <- length(m$off) - 1L
  .Call(C_clab_r_sgbsp, newx, integer(m$p), 0, B, m$off, m$var, m$cut,
        rep(-1L, nn), integer(0), m$lft, m$rgt, m$val) / B
}

#' The rows of predict.rfor(): a numeric matrix of finite numbers with the
#' `p` columns of the forest, as doubles.
#' @keywords internal
#' @noRd
.rfnewx <- function(newx, p, fn) {
  if (!is.matrix(newx) || !is.numeric(newx) || ncol(newx) != p ||
        nrow(newx) < 1L || !all(is.finite(newx))) {
    .ckstop(fn, paste("`newx` must be a numeric matrix of finite numbers",
                      "with the %d columns of `x`"), p)
  }
  storage.mode(newx) <- "double"
  newx
}
