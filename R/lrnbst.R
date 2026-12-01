# sgbst(): stochastic gradient boosting.

#' Stochastic gradient boosting of regression trees
#'
#' Fits an additive model of small regression trees by stochastic
#' gradient boosting (Friedman 2001, 2002) for a numeric outcome, a count
#' or two classes, under one of six losses; with `fold`, chooses the
#' number of trees, the shrinkage and the size of the trees by K-fold
#' cross-validation and refits on all rows, as Kleinberg et al. (2018,
#' sec. III.A) chose them. The result is a stored model: `predict()`
#' forecasts new rows without refitting. Berk (2019, sec. 5.6) describes
#' the method and how case weights carry unequal costs of errors.
#'
#' @section Notation and model:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i}, an
#' outcome
#' \eqn{y_i} and a case weight \eqn{w_i \ge 0}{w_i >= 0} (rows of weight
#' 0 are left out of the fit and still get fitted values). The model is
#' \deqn{F_M(x) = F_0 + \nu \sum_{m=1}^{M} T_m(x),}{F_M(x) = F_0 + nu
#'   sum_(m = 1..M) T_m(x),}
#' \eqn{\nu}{nu} the shrinkage `shr`, \eqn{M} the number of trees `ntree`
#' and \eqn{T_m} a regression tree with at most `nsplit` splits. With the
#' loss \eqn{\ell(y, F)}{l(y, F)} of `fam`, \eqn{F} estimates the
#' minimiser over functions of \eqn{E\{\ell(Y, F(X))\}}{E l(Y, F(X))}:
#' \tabular{lll}{
#'   `fam` \tab \eqn{\ell(y, F)}{l(y, F)} \tab \eqn{F} estimates \cr
#'   `"gaussian"` \tab \eqn{(y - F)^2} \tab \eqn{E(Y \mid x)}{E(Y | x)} \cr
#'   `"binomial"` \tab \eqn{-2\{yF - \log(1 + e^F)\}}{-2 (y F - log(1 +
#'     exp(F)))} \tab \eqn{\mathrm{logit}\, P(Y = 1 \mid x)}{logit P(Y = 1
#'     | x)} \cr
#'   `"poisson"` \tab \eqn{-2(yF - e^F)}{-2 (y F - exp(F))} \tab \eqn{\log
#'     E(Y \mid x)}{log E(Y | x)} \cr
#'   `"laplace"` \tab \eqn{|y - F|} \tab the median of \eqn{Y} given
#'     \eqn{x} \cr
#'   `"quantile"` \tab \eqn{\alpha (y - F)}{alpha (y - F)} if \eqn{y > F}, else
#'     \eqn{(1 - \alpha)(F - y)}{(1 - alpha)(F - y)} \tab the
#'     \eqn{\alpha}{alpha}-quantile of \eqn{Y} given \eqn{x} \cr
#'   `"adaboost"` \tab \eqn{\exp\{-(2y - 1) F\}}{exp(-(2 y - 1) F)} \tab
#'     \eqn{\frac12 \mathrm{logit}\, P(Y = 1 \mid x)}{logit P(Y = 1 | x) /
#'     2}
#' }
#' For `"binomial"` and `"adaboost"` the second class of `y` is
#' \eqn{y = 1}. The forecast (`type = "response"`) is \eqn{F} for
#' `"gaussian"`, `"laplace"` and `"quantile"`, \eqn{1 / (1 + e^{-F})}{1 /
#' (1 + exp(-F))} for `"binomial"`, \eqn{e^F}{exp(F)} for `"poisson"` and
#' \eqn{1 / (1 + e^{-2F})}{1 / (1 + exp(-2 F))} for `"adaboost"`.
#'
#' @section Algorithm:
#' \enumerate{
#' \item \eqn{F_0 = \arg\min_c \sum_i w_i \ell(y_i, c)}{F_0 = argmin_c
#'   sum_i w_i l(y_i, c)}: the weighted mean of \eqn{y} (`"gaussian"`);
#'   \eqn{\log(\sum w_i y_i / \sum w_i (1 - y_i))}{log(sum w_i y_i / sum
#'   w_i (1 - y_i))} (`"binomial"`; half of it for `"adaboost"`);
#'   \eqn{\log(\sum w_i y_i / \sum w_i)}{log(sum w_i y_i / sum w_i)}
#'   (`"poisson"`); the weighted median or \eqn{\alpha}{alpha}-quantile of
#'   \eqn{y} (below).
#' \item For \eqn{m = 1, \dots, M}{m = 1, ..., M}: draw the bag \eqn{S_m},
#' \eqn{\lfloor
#'   bag \cdot N \rfloor}{floor(bag N)} of the \eqn{N} rows of positive
#'   weight without replacement, each set of that size equally likely
#'   (all rows when `bag = 1`); compute the negative gradient
#'   \deqn{r_i = -\frac{\partial \ell(y_i, F)}{\partial F}\Big|_{F =
#'     F_{m-1}(x_i)},}{r_i = -dl(y_i, F)/dF at F = F_(m-1)(x_i),}
#'   taken as \eqn{y_i - F}, \eqn{y_i - 1 / (1 + e^{-F})}{y_i - 1 / (1 +
#'   exp(-F))}, \eqn{y_i - e^F}{y_i - exp(F)}, \eqn{\mathrm{sign}(y_i -
#'   F)}{sign(y_i - F)} (\eqn{-1} at 0), \eqn{\alpha}{alpha} if \eqn{y_i >
#'   F} else \eqn{-(1 - \alpha)}{-(1 - alpha)}, and \eqn{(2y_i - 1)
#'   e^{-(2y_i - 1)F}}{(2 y_i - 1) exp(-(2 y_i - 1) F)} (the first three
#'   up to a constant factor, which changes no split).
#' \item Grow \eqn{T_m} on \eqn{S_m} by weighted least squares of \eqn{r}
#'   best first: starting from the root, the leaf whose best split gives
#'   the largest decrease of \eqn{\sum w_i (r_i - \bar r)^2}{sum w_i (r_i
#'   - rbar)^2},
#'   \deqn{\Delta = \frac{W_L W_R}{W_L + W_R} (\bar r_L - \bar r_R)^2,}{D =
#'     W_L W_R / (W_L + W_R) (rbar_L - rbar_R)^2,}
#'   \eqn{W} the weight and \eqn{\bar r}{rbar} the weighted mean of
#'   \eqn{r} in each child, is split, until the tree has `nsplit` splits
#'   or no leaf can be split. A split must leave at least `minnode` rows
#'   of the bag in each child and have \eqn{\Delta > 10^{-10}}{D > 1e-10}
#'   times the node's sum of squares. Numeric columns are cut at the
#'   midpoints of neighbouring distinct values when a column has at most
#'   256 of them and at 255 of its order statistics otherwise (rows with
#'   \eqn{x \le s}{x <= s} go left); a categorical column is split into
#'   two sets of levels ordered by their mean of \eqn{r}, which finds the
#'   best of all divisions (Fisher 1958). Of equal gains the first leaf,
#'   the first column and the lowest cut are kept.
#' \item Each leaf \eqn{R_{jm}}{R_jm} gets the value \eqn{\gamma_{jm}}{g_jm}
#'   of one Newton step from \eqn{F_{m-1}}{F_(m-1)} over its rows in the
#'   bag: \eqn{\sum w_i r_i / \sum w_i}{sum w_i r_i / sum w_i}
#'   (`"gaussian"`), \eqn{\sum w_i r_i / \sum w_i p_i (1 - p_i)}{sum w_i
#'   r_i / sum w_i p_i (1 - p_i)} (`"binomial"`, \eqn{p_i = 1 / (1 +
#'   e^{-F_{m-1}(x_i)})}{p_i = 1 / (1 + exp(-F_(m-1)(x_i)))}),
#'   \eqn{\sum w_i r_i / \sum w_i e^{-(2y_i - 1)F_{m-1}(x_i)}}{sum w_i r_i /
#'   sum w_i exp(-(2 y_i - 1) F_(m-1)(x_i))} (`"adaboost"`); and the exact
#'   minimiser \eqn{\log(\sum w_i y_i / \sum w_i e^{F_{m-1}(x_i)})}{log(sum
#'   w_i y_i / sum w_i exp(F_(m-1)(x_i)))} (`"poisson"`; \eqn{-19} when
#'   the leaf has no count, and in any case cut back so that
#'   \eqn{F_{m-1}(x_i) + \gamma}{F_(m-1)(x_i) + g} stays within
#'   \eqn{[-19, 19]} at the leaf's rows), the weighted median (`"laplace"`) or
#'   \eqn{\alpha}{alpha}-quantile (`"quantile"`) of \eqn{y_i -
#'   F_{m-1}(x_i)}{y_i - F_(m-1)(x_i)}. A Newton step with a zero
#'   denominator gives 0.
#' \item \eqn{F_m(x) = F_{m-1}(x) + \nu \sum_j \gamma_{jm} 1\{x \in
#'   R_{jm}\}}{F_m(x) = F_(m-1)(x) + nu sum_j g_jm 1(x in R_jm)}.
#' }
#' The weighted \eqn{a}-quantile of values \eqn{v} with weights \eqn{w}
#' is, for `"quantile"`, the least \eqn{v} whose values \eqn{\le v}{<= v}
#' carry more than \eqn{a \sum w}{a sum w}; for `"laplace"` (\eqn{a =
#' 1/2}) the least \eqn{v} whose values carry at least half the weight,
#' averaged with the next value when they carry exactly half (the median
#' of R for equal weights). `dev[m]` is the weighted mean loss
#' \eqn{\sum_i w_i \ell(y_i, F_m(x_i)) / \sum_i w_i}{sum_i w_i l(y_i,
#' F_m(x_i)) / sum_i w_i} over all rows of positive weight, in the bag or
#' not; it falls on the rows used and says nothing of new rows. The work
#' is of order \eqn{M\, p\, N \log N}{M p N log N}; the bags come from the
#' package's own generator, seeded from `seed` and the number of the tree,
#' so the same `seed` gives the same model on every platform. One thread.
#'
#' @section Choice by cross-validation:
#' With `fold`, for every pair of `shr` and `nsplit` given (all pairs), a
#' model of `ntree` trees is grown on the rows outside each fold
#' \eqn{k} (its bags from another stream of the generator) and
#' \deqn{CV(m) = \frac{\sum_k \sum_{i \in k} w_i \ell(y_i,
#'   F_m^{(-k)}(x_i))}{\sum_i w_i}}{CV(m) = sum_k sum_(i in k) w_i l(y_i,
#'   F_m^(-k)(x_i)) / sum_i w_i}
#' is recorded for \eqn{m = 1, \dots, M}{m = 1, ..., M}; `cvtab` gives for each
#' pair the
#' \eqn{m} of least \eqn{CV(m)} (the first on ties) and that value, and
#' the pair and \eqn{m} of least value overall (the first in `cvtab` on
#' ties) are refitted on all rows. The chosen \eqn{CV} is biased down as an
#' estimate of the loss on new rows, since it is the least of many; judge
#' the final model on rows not used here. Folds of whole numbers are dealt
#' from `seed` as in [suplrn()].
#'
#' @section Costs and classes:
#' For two classes the loss counts both errors alike. Unequal costs
#' (Berk 2019, sec. 5.3 and 5.6) enter through `w`: weights \eqn{C_1} for
#' the rows of class 1 and \eqn{C_0} for those of class 0 make a missed
#' 1 \eqn{C_1 / C_0}{C_1 / C_0} times as costly in the fit, and the
#' fitted probabilities are then those of a population with the classes
#' reweighted, not of the data. Read the resulting ratio of false
#' negatives to false positives off a table of `predict(fit, x, "class")`
#' on rows not used for the fit and change the weights until it is the
#' ratio wanted. `type = "class"` forecasts class 1 when \eqn{F > 0}.
#'
#' @section Discrete AdaBoost.M1 (fam = "adam1"):
#' The reweighting algorithm itself (Freund and Schapire 1997; Berk 2016,
#' ch. 6; Hastie, Tibshirani and Friedman 2009, ch. 10), not
#' its exponential-loss gradient form above. With \eqn{K \ge 2}{K >= 2}
#' classes, weights \eqn{v_i = w_i / \sum w}{v_i = w_i / sum w}; for
#' \eqn{m = 1, \dots, M}{m = 1, ..., M} (`ntree`): grow a classification tree
#' \eqn{G_m} on the weights \eqn{v} (weighted Gini, depth at most
#' `nsplit`, at least `minnode` rows in a leaf, the leaf forecasting its
#' class of largest weight), \eqn{err_m = \sum_i v_i I(y_i \ne
#' G_m(x_i))}{err_m = sum_i v_i I(y_i != G_m(x_i))}, \eqn{\alpha_m =
#' \log((1 - err_m)/err_m)}{alpha_m = log((1 - err_m) / err_m)}, then
#' \eqn{v_i \leftarrow v_i e^{\alpha_m I(y_i \ne G_m(x_i))}}{v_i <- v_i
#' exp(alpha_m I(y_i != G_m(x_i)))}, renormalised. The forecast is
#' \eqn{\arg\max_k \sum_m \alpha_m I(G_m(x) = k)}{argmax_k sum_m alpha_m
#' I(G_m(x) = k)} (ties: the first class). Boosting stops early when
#' \eqn{err_m \ge 1/2}{err_m >= 1/2} (that tree is dropped; for
#' \eqn{K > 2} M1 needs each tree better than one half) or
#' \eqn{err_m = 0}{err_m = 0} (that tree is kept with \eqn{err =
#' 10^{-10}}{err = 1e-10}). No shrinkage, bagging, folds or `alpha`;
#' numeric columns only. The result has class `adbm1`: `alpha`, `err`,
#' `votes` (the sum of \eqn{\alpha}{alpha} for each class at each row),
#' `class`, `conf` (on the rows fitted: optimistic), `pred`, `ntree`,
#' `depth`, `lev`, `xi`, `trees`; `predict()` gives the classes or
#' (`type = "votes"`) the votes at `newx`. A test reproduces the
#' algorithm with stumps written independently in R.
#'
#' @section Relation to gbm:
#' `gbm::gbm()` with `distribution` `"gaussian"`, `"bernoulli"`,
#' `"poisson"`, `"laplace"`, `list(name = "quantile", alpha =)` or
#' `"adaboost"`, `interaction.depth = nsplit`, `n.minobsinnode = minnode`,
#' `shrinkage = shr`, `bag.fraction = 1` and the same `weights` gives the
#' same \eqn{F_0}, trees and fitted values to rounding (tested), as long
#' as no two splits tie and each column has at most 256 distinct values;
#' with `bag < 1` the bags differ, since 'gbm' draws them with R's
#' generator. 'gbm' scales the weights to a mean of 1, so for `"laplace"`
#' and `"quantile"` with weights that are not all equal its test for
#' exactly half of the weight is subject to rounding and its medians can
#' differ from those above. For `"poisson"`, 'gbm' 2.3.1 gives a leaf
#' without counts the value \eqn{-1}, not \eqn{-19}, and the fits part
#' from that tree on. The `train.error` of 'gbm' is computed on the
#' bag; `dev` here on all rows.
#'
#' @section What is not done:
#' Missing values are refused (no surrogate or missing-value branch).
#' More than two classes need `fam = "multinom"` (or `"adam1"`). No offset,
#' no monotone constraints, no early stop on rows held out other than
#' through `fold`. The relative influence `infl` (Friedman 2001, sec.
#' 8.1) sums the gains \eqn{\Delta}{D} of the splits on each column, in
#' per cent of their total; it describes this fit, falls on columns with
#' many cut points, and is not a test or a causal effect.
#'
#' @section Assumptions:
#' None for the fit, an algorithm defined for any data. Its forecasts
#' assume new rows drawn like the training rows; the cross-validation
#' error estimates that, with folds assumed independent. The trees'
#' variable importances and partial effects are not causal effects.
#'
#' @param x The predictors, at least two rows, no missing values: a
#'   numeric matrix, or a data frame whose numeric columns are numbers (an
#'   ordered factor counts as the ranks of its levels) and whose factor,
#'   text and logical columns are categories.
#' @param y The outcome, one value per row, no missing values: two
#'   classes for `"binomial"` and `"adaboost"` (a factor, its second level
#'   the class 1; or text, logical or numeric values, the larger sorted
#'   value the class 1); counts for `"poisson"`; numbers otherwise.
#' @param fam The loss: `"binomial"`, `"gaussian"`, `"poisson"`,
#'   `"laplace"`, `"quantile"`, `"adaboost"` or `"multinom"` (\eqn{K \ge
#'   2}{K >= 2} classes: Friedman 2001, algorithm 6; each round grows one
#'   tree per class on \eqn{y_{ik} - p_k(x_i)}{y_ik - p_k(x_i)}, the
#'   softmax \eqn{p_k = e^{F_k} / \sum_l e^{F_l}}{p_k = exp(F_k) / sum_l
#'   exp(F_l)}, each leaf \eqn{\frac{K - 1}{K} \sum w r / \sum w |r| (1 -
#'   |r|)}{(K - 1) / K sum w r / sum w |r| (1 - |r|)} times `shr`, the
#'   start \eqn{F_k = \log \hat\pi_k}{F_k = log pi_k}, the loss
#'   \eqn{-\log p_{y}}{-log p_y}; `fit` and the `"link"` forecasts are then
#'   matrices of the \eqn{F_k}{F_k}, `"response"` of the probabilities,
#'   `"class"` the largest; its kept model holds the \eqn{K}{K} tree
#'   sequences one after another, for [lrprd()]); or `"adam1"`, discrete
#'   AdaBoost.M1 (see its section). Default `"binomial"`.
#' @param alpha For `"quantile"`, the quantile: one number strictly
#'   between 0 and 1. Default `0.5`.
#' @param w Case weights: `NULL` for 1, or one number per row, none
#'   negative, at least two positive.
#' @param ntree The number of trees \eqn{M}, or with `fold` the most: one
#'   whole number, at least 1. Default `100`.
#' @param shr The shrinkage \eqn{\nu}{nu}: one positive number, or with
#'   `fold` several to choose from. Default `0.1`.
#' @param nsplit The splits of each tree (`interaction.depth` of 'gbm';
#'   1 for stumps): one whole number from 1 to 30, or with `fold` several
#'   to choose from. Default `1`.
#' @param bag The share of the rows of positive weight drawn for each
#'   tree: one number in (0, 1]. Default `0.5`.
#' @param minnode The fewest rows of the bag in a child: one whole number,
#'   at least 1. Default `10`.
#' @param fold `NULL` (the default) for no cross-validation: one `shr`
#'   and one `nsplit`, `ntree` trees; one whole number
#'   \eqn{K \ge 2}{K >= 2} to deal the
#'   rows of positive weight into \eqn{K} folds from `seed`; or the fold
#'   of each row (whole numbers from 1).
#' @param newx The rows to forecast in `pred`: `NULL` for the rows of
#'   `x`, or a matrix or data frame with the columns of `x`.
#' @param seed The seed of the bags and folds: one whole number from 0 to
#'   4294967295. Default `1`.
#' @param object An `sgbst` (or `adbm1`) object.
#' @param type For `predict()`: `"response"` (the forecast on the scale of
#'   \eqn{y}), `"link"` (\eqn{F}) or `"class"` (two classes only: a
#'   factor); for an `adbm1` object `"class"` or `"votes"`.
#' @inheritParams mlpfit
#' @param ... For `plot()`, passed to [graphics::matplot()]; otherwise
#'   not used.
#' @return An object of class `sgbst`, a list: `f0`, \eqn{F_0}; `fit`,
#'   \eqn{F_M(x_i)} at the rows of `x`; `pred`, the forecasts
#'   (`"response"`) at `newx`; `dev`, the mean training loss after each
#'   tree; `cvtab`, with `fold` a data frame (`nsplit`, `shr`, `ntree`,
#'   `err`) and `cvpath`, the matrix of \eqn{CV(m)} (one column per
#'   setting), both `NULL` without; `ntree`, `shr`, `nsplit`, as used;
#'   `fam`, `alpha`; `lev`, the two classes (`NULL` otherwise); `infl`,
#'   the relative influence of each column; `xi`, the names and levels of
#'   the columns; `mdl`, the trees in the portable form of [lrprd()]
#'   (which forecasts from it here and outside R). `predict()` returns
#'   the forecasts of
#'   the first `ntree` trees (default: all) at `newx`; `print()` and
#'   `plot()` (the loss against the number of trees) return the object
#'   invisibly.
#' @references
#'   Freund, Y. and Schapire, R. E. (1997). A decision-theoretic
#'   generalization of on-line learning and an application to boosting.
#'   *Journal of Computer and System Sciences*, 55(1), 119-139.
#'   \doi{10.1006/jcss.1997.1504}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 6, pp. 259-289.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Friedman, J. H. (2001). Greedy function approximation: a gradient
#'   boosting machine. *The Annals of Statistics*, 29(5), 1189-1232.
#'   \doi{10.1214/aos/1013203451}
#'
#'   Friedman, J. H. (2002). Stochastic gradient boosting. *Computational
#'   Statistics and Data Analysis*, 38(4), 367-378.
#'   \doi{10.1016/S0167-9473(01)00065-2}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#'
#'   Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal
#'   of the American Statistical Association*, 53(284), 789-798.
#'   \doi{10.1080/01621459.1958.10501479}
#'
#'   Ridgeway, G. (2007). Generalized boosted models: a guide to the gbm
#'   package. Vignette of the R package 'gbm'.
#' @seealso [cartr()] for one tree, [rfcls()] for forests; [xpimp()] and
#'   [xppdp()], which take `function(z) predict(fit, z)` as their
#'   prediction function.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
#' y <- factor(ifelse(runif(400) < plogis(1 - 0.06 * x[, 1] + 0.5 * x[, 2]),
#'                    "fail", "none"), levels = c("none", "fail"))
#' # a missed failure five times as costly as a false alarm
#' w <- ifelse(y == "fail", 5, 1)
#' f <- sgbst(x, y, w = w, ntree = 100, nsplit = 2, fold = 5)
#' f
#' table(y, predict(f, x, "class"))
#' predict(f, cbind(age = c(20, 50), prior = c(4, 0)))
#' @export
sgbst <- function(x, y, fam = c("binomial", "gaussian", "poisson",
                                "laplace", "quantile", "adaboost",
                                "multinom", "adam1"),
                  alpha = 0.5, w = NULL, ntree = 100, shr = 0.1, nsplit = 1,
                  bag = 0.5, minnode = 10, fold = NULL,
                  newx = NULL, seed = 1) {
  fn <- "sgbst"
  fam <- .ckmarg("fam", fn)
  if (fam == "adam1") {
    return(.adbm1(x, y, w, ntree, nsplit, minnode, newx, fn))
  }
  xi <- .lrnx(x, fn)
  x <- xi$x
  n <- nrow(x)
  w <- .lrnw(w, n, fn)
  d <- match(fam, c("gaussian", "binomial", "poisson", "laplace",
                     "quantile", "adaboost", "multinom")) - 1L
  a <- .bstky(y, d, w, fam, fn)
  k <- .bstck(alpha, shr, nsplit, ntree, minnode, bag, w, fn)
  alpha <- k$alpha
  shr <- k$shr
  nsplit <- k$nsplit
  ctl <- k$ctl
  bag <- k$bag
  seed <- .lrnseed(seed, fn)
  newx <- if (is.null(newx)) x else .lrnnew(newx, xi, fn)
  if (is.null(fold) && (length(shr) > 1L || length(nsplit) > 1L)) {
    .ckstop(fn, "several `shr` or `nsplit` need `fold` to choose among them")
  }
  cv <- NULL
  if (!is.null(fold)) {
    fd <- .lrnfold(fold, n, seed, w > 0, fn)
    cv <- .bstcv(x, xi$ncat, d, alpha, a$y, w, ctl, shr, nsplit, bag, seed,
                 fd)
    ctl[1L] <- cv$best$ntree
    shr <- cv$best$shr
    nsplit <- cv$best$nsplit
  }
  ctl[2L] <- nsplit
  r <- .Call(C_clab_r_sgbst, x, xi$ncat, d, alpha, a$y, w, as.integer(ctl),
             shr, bag, seed, NULL, 0L)
  o <- .bstobj(r, n, d, a$lev, cv, ctl[1L], shr, nsplit, fam, alpha, xi)
  o$pred <- .bstprd(o, newx, "response", o$ntree)
  o
}

#' @rdname sgbst
#' @export
predict.sgbst <- function(object, newx, type = c("response", "link", "class"),
                          ntree = NULL, ...) {
  fn <- "predict.sgbst"
  type <- .ckmarg("type", fn)
  newx <- .lrnnew(newx, object$xi, fn)
  ntree <- if (is.null(ntree)) {
    object$ntree
  } else {
    .cknum(ntree, "ntree", fn, min = 0, max = object$ntree, whole = TRUE)
  }
  .bstprd(object, newx, type, ntree)
}

#' @rdname sgbst
#' @export
print.sgbst <- function(x, digits = 4L, ...) {
  cat("Stochastic gradient boosting, ", x$fam,
      if (x$fam == "quantile") paste0(" at ", x$alpha), ": ", x$ntree,
      " trees of ", x$nsplit, " split", if (x$nsplit > 1L) "s",
      ", shrinkage ", format(x$shr), "\n", sep = "")
  cat("Mean training loss:", format(x$dev[x$ntree], digits = digits), "\n")
  if (!is.null(x$cvtab)) {
    cat("Cross-validated loss by setting (least over the trees):\n")
    print(x$cvtab, digits = digits, row.names = FALSE)
  }
  cat("Relative influence (%):\n")
  print(round(sort(x$infl, decreasing = TRUE), 2L))
  invisible(x)
}

#' @rdname sgbst
#' @export
plot.sgbst <- function(x, ...) {
  .pck(x, "sgbst", "dev")
  y <- cbind(x$dev)
  if (!is.null(x$cvpath)) {
    k <- which(x$cvtab$nsplit == x$nsplit & x$cvtab$shr == x$shr)[1L]
    cv <- x$cvpath[, k]
    y <- cbind(c(x$dev, rep(NA, length(cv) - length(x$dev))), cv)
  }
  graphics::matplot(seq_len(nrow(y)), y, type = "l", lty = 1:2, col = 1,
                    xlab = "Trees", ylab = "Mean loss", ...)
  if (!is.null(x$cvpath)) {
    graphics::abline(v = x$ntree, lty = 3)
    graphics::legend("topright", c("training", "cross-validated"),
                     lty = 1:2, bty = "n")
  }
  invisible(x)
}

#' The sgbst object (without pred) from the C fit r of n rows.
#' @noRd
.bstobj <- function(r, n, d, lev, cv, ntree, shr, nsplit, fam, alpha, xi) {
  # the cut point of a leaf or of a split on categories, unused, as 0
  r$mdl$cut[r$mdl$var < 0L | r$mdl$cat >= 0L] <- 0
  if (d == 6L) {
    r$fit <- matrix(r$fit, n, length(lev), dimnames = list(NULL, lev))
  }
  o <- list(f0 = r$f0, fit = r$fit, pred = NULL, dev = r$dev,
            cvtab = cv$tab, cvpath = cv$path, ntree = as.integer(ntree),
            shr = shr, nsplit = as.integer(nsplit), fam = fam,
            alpha = alpha, lev = lev,
            infl = .bstinf(r$infl, xi$nm), xi = xi[-1L],
            mdl = .bstmdl(xi, fam, lev, r, ntree))
  class(o) <- "sgbst"
  o
}

#' The tuning arguments of sgbst(), checked: `alpha`, `shr`, `nsplit`,
#' `bag`, and `ctl` = (ntree, 1, minnode, 10) for the kernel.
#' @keywords internal
#' @noRd
.bstck <- function(alpha, shr, nsplit, ntree, minnode, bag, w, fn) {
  alpha <- .cknum(alpha, "alpha", fn, min = 0, max = 1)
  if (alpha <= 0 || alpha >= 1) {
    .ckstop(fn, "`alpha` must be strictly between 0 and 1")
  }
  shr <- .cknum(shr, "shr", fn, scalar = FALSE, min = 0)
  if (any(shr <= 0)) .ckstop(fn, "`shr` must be positive")
  nsplit <- .cknum(nsplit, "nsplit", fn, scalar = FALSE, min = 1, max = 30,
                   whole = TRUE)
  ctl <- c(.cknum(ntree, "ntree", fn, min = 1, whole = TRUE), 1L,
           .cknum(minnode, "minnode", fn, min = 1, whole = TRUE), 10L)
  bag <- .cknum(bag, "bag", fn, min = 0, max = 1)
  if (bag <= 0 || floor(bag * sum(w > 0)) < 1) {
    .ckstop(fn, "`bag` must leave at least one row in each bag")
  }
  list(alpha = alpha, shr = shr, nsplit = nsplit, ctl = ctl, bag = bag)
}

#' The outcome of sgbst() as numbers: 0/1 for the two classes of
#' "binomial" and "adaboost" (the second class is 1), whole counts for
#' "poisson", numbers otherwise.
#' @noRd
.bstky <- function(y, d, w, fam, fn) {
  n <- length(w)
  if (d == 6L) {
    cl <- .lrncls(y, n, fn)
    if (length(unique(cl$k[w > 0])) < 2L) {
      .ckstop(fn, "two classes of `y` need a row of positive weight")
    }
    return(list(y = as.numeric(cl$k), lev = cl$lev))
  }
  if (d %in% c(1L, 5L)) {
    cl <- .lrncls(y, n, fn)
    if (length(cl$lev) != 2L) {
      .ckstop(fn, "`y` must have two classes for `fam = \"%s\"`",
              if (d == 1L) "binomial" else "adaboost")
    }
    if (length(unique(cl$k[w > 0])) < 2L) {
      .ckstop(fn, "both classes of `y` need a row of positive weight")
    }
    return(list(y = as.numeric(cl$k), lev = cl$lev))
  }
  if (!is.numeric(y) || is.factor(y)) {
    .ckstop(fn, "`y` must be numbers for `fam = \"%s\"`", fam)
  }
  y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
  if (length(y) != n) {
    .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
  }
  if (d == 2L && (any(y < 0) || sum(w * y) <= 0)) {
    .ckstop(fn, "`y` must be counts, none negative and not all 0")
  }
  list(y = y, lev = NULL)
}

#' Cross-validation over the grid shr x nsplit: the path of the mean loss
#' of each setting and the setting and number of trees of least loss (the
#' first on ties, the grid in the order nsplit within shr).
#' @noRd
.bstcv <- function(x, ncat, d, alpha, y, w, ctl, shr, nsplit, bag, seed,
                   fd) {
  g <- expand.grid(nsplit = nsplit, shr = shr)
  path <- vapply(seq_len(nrow(g)), function(k) {
    ctl[2L] <- g$nsplit[k]
    .Call(C_clab_r_sgbst, x, ncat, d, alpha, y, w, as.integer(ctl),
          g$shr[k], bag, seed, fd$fold, fd$nf)$cv
  }, numeric(ctl[1L]))
  path <- matrix(path, ctl[1L])
  m <- apply(path, 2L, which.min)
  tab <- data.frame(nsplit = as.integer(g$nsplit), shr = g$shr,
                    ntree = as.integer(m), err = path[cbind(m, seq_along(m))])
  colnames(path) <- paste0("nsplit=", g$nsplit, ",shr=", g$shr)
  list(tab = tab, path = path, best = tab[which.min(tab$err), ])
}

#' The relative influence of each column: the gains of its splits as a
#' percentage of all gains.
#' @noRd
.bstinf <- function(g, nm) {
  s <- sum(g)
  stats::setNames(if (s > 0) 100 * g / s else g, nm)
}

#' The forecasts of an sgbst object at the coded rows `newx`.
#' @noRd
.bstprd <- function(object, newx, type, ntree) {
  m <- object$mdl
  if (object$fam == "multinom") {
    return(.bstprm(object, newx, type, ntree))
  }
  f <- .Call(C_clab_r_sgbsp, newx, object$xi$ncat, object$f0,
             as.integer(ntree), m$off, m$var, m$cut, m$cat, m$cs, m$lft,
             m$rgt, m$val)
  if (type == "link") {
    return(f)
  }
  if (type == "class") {
    if (is.null(object$lev)) {
      .ckstop("predict.sgbst", "`type = \"class\"` is for two classes")
    }
    return(factor(object$lev[(f > 0) + 1L], levels = object$lev))
  }
  switch(object$fam, binomial = stats::plogis(f), poisson = exp(f),
         adaboost = stats::plogis(2 * f), f)
}

#' .bstprd() for fam = "multinom": the K links from each class's trees
#' (stored class by class), then their softmax or the largest.
#' @noRd
.bstprm <- function(object, newx, type, ntree) {
  m <- object$mdl
  lev <- object$lev
  K <- length(lev)
  nt <- (length(m$off) - 1L) %/% K
  fm <- vapply(seq_len(K), function(k) {
    .Call(C_clab_r_sgbsp, newx, object$xi$ncat, object$f0[k],
          as.integer(ntree), as.integer(m$off[(k - 1L) * nt + seq_len(nt)]),
          m$var, m$cut, m$cat, m$cs, m$lft, m$rgt, m$val)
  }, numeric(nrow(newx)))
  fm <- matrix(fm, nrow(newx), K, dimnames = list(NULL, lev))
  if (type == "link") {
    return(fm)
  }
  if (type == "class") {
    return(factor(lev[max.col(fm, "first")], levels = lev))
  }
  e <- exp(fm - apply(fm, 1L, max))
  e / rowSums(e)
}

#' The kept model of sgbst() ("crimlab model"): the head, the categories
#' of the columns, the family, the classes, f0, the trees.
#' @noRd
.bstmdl <- function(xi, fam, lev, r, ntree) {
  c(.lrhead("sgbst", xi$nm),
    list(ncat = as.integer(xi$ncat), xlev = lapply(xi$lev, as.character),
         fam = fam, lev = if (is.null(lev)) character(0) else lev,
         f0 = r$f0, ntree = as.integer(ntree)), r$mdl)
}
