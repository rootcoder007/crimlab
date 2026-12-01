#' Classification and regression tree
#'
#' Grows a binary tree on the columns of `x` by recursive partitioning
#' (Breiman, Friedman, Olshen and Stone 1984): for classes, splits that
#' most reduce the Gini index or the entropy, with priors and a loss
#' matrix; for a numeric outcome, splits that most reduce the sum of
#' squares. The tree is then pruned by cost-complexity, the penalty chosen
#' by `cp` or, with `fold`, by cross-validation. The result is a stored
#' model: `predict()` forecasts new rows without refitting. Berk (2019,
#' sec. 3.3 to 3.7 and 5.2) uses such trees to introduce the forests of
#' [rfcls()]; one tree alone is easy to read and unstable, so a small
#' change of the data can change its splits.
#'
#' @section Notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i}, a case
#' weight
#' \eqn{w_i \ge 0}{w_i >= 0} (rows of weight 0 are left out) and either a class
#' \eqn{c_i \in \{1, \dots, K\}}{c_i in {1, ..., K}} or a number \eqn{y_i}. A
#' node \eqn{t} is
#' a set of rows; \eqn{N_k(t) = \sum_{i \in t, c_i = k} w_i}{N_k(t) = sum
#' of w_i over rows of t in class k}, \eqn{N_k} is that sum over all rows
#' and \eqn{W = \sum_i w_i}{W = sum_i w_i}. The priors are \eqn{\pi_k}{pi_k}
#' (default \eqn{N_k / W}) and the loss of forecasting class \eqn{j} for a
#' row of class \eqn{k} is \eqn{L(k, j)} (default 1 for \eqn{j \ne k}{j !=
#' k}, 0 for \eqn{j = k}). Every row of class \eqn{k} carries the factor
#' \eqn{f_k = \pi_k W / N_k}{f_k = pi_k W / N_k}, which is 1 under the default
#' priors.
#'
#' The class shares of a node, its risk and its forecast are
#' \deqn{p(k \mid t) = \frac{f_k N_k(t)}{\sum_l f_l N_l(t)}, \qquad
#'   R(t) = \min_j \sum_k L(k, j) f_k N_k(t), \qquad \hat c(t) =
#'   \arg\min_j \sum_k L(k, j) f_k N_k(t)}{p(k | t) = f_k N_k(t) / sum_l
#'   f_l N_l(t), R(t) = min_j sum_k L(k, j) f_k N_k(t), c^(t) = the j
#'   attaining it}
#' (the lowest class on ties); with the defaults \eqn{R(t)} is the weight
#' of the rows of \eqn{t} outside its largest class. For a numeric
#' outcome
#' \deqn{\bar y(t) = \frac{\sum_{i \in t} w_i y_i}{\sum_{i \in t} w_i},
#'   \qquad R(t) = \sum_{i \in t} w_i \{y_i - \bar y(t)\}^2.}{ybar(t) =
#'   sum_t w_i y_i / sum_t w_i, R(t) = sum_t w_i (y_i - ybar(t))^2.}
#'
#' @section Splits:
#' A node is split on one column at the midpoint \eqn{s} of two
#' neighbouring distinct values of that column among its rows; rows with
#' \eqn{x_{ij} \le s}{x_ij <= s} go to the left child \eqn{t_L}, the rest
#' to the right child \eqn{t_R}, and each child must hold at least
#' `minbkt` rows. Splits are judged with altered priors (Breiman et al.
#' 1984, sec. 4.4): with \eqn{L_k = \sum_j L(k, j)}{L_k = sum_j L(k, j)}
#' and \eqn{\tilde\pi_k = \pi_k L_k / \sum_l \pi_l L_l}{pi~_k = pi_k L_k /
#' sum_l pi_l L_l}, a row of class \eqn{k} weighs \eqn{v_i = w_i
#' \tilde\pi_k W / N_k}{v_i = w_i pi~_k W / N_k}, \eqn{V_k(t)} is the sum
#' of \eqn{v_i} over the rows of \eqn{t} in class \eqn{k} and \eqn{V(t) =
#' \sum_k V_k(t)}{V(t) = sum_k V_k(t)}. The impurity of a node is
#' \deqn{I(t) = V(t) - \frac{\sum_k V_k(t)^2}{V(t)} \quad
#'   \text{(Gini)}, \qquad I(t) = -\sum_k V_k(t) \log \frac{V_k(t)}{V(t)}
#'   \quad \text{(entropy)}, \qquad I(t) = R(t) \quad
#'   \text{(numeric)},}{I(t) = V(t) - sum_k V_k(t)^2 / V(t) (Gini), I(t) =
#'   -sum_k V_k(t) log(V_k(t) / V(t)) (entropy), I(t) = R(t) (numeric),}
#' that is, \eqn{V(t)} times the Gini index \eqn{\sum_k q_k (1 -
#' q_k)}{sum_k q_k (1 - q_k)} or the entropy \eqn{-\sum_k q_k \log
#' q_k}{-sum_k q_k log q_k} of the shares \eqn{q_k = V_k(t) / V(t)}. The
#' split chosen has the largest gain
#' \deqn{\Delta = I(t) - I(t_L) - I(t_R),}{D = I(t) - I(t_L) - I(t_R),}
#' reported as `gain`, and must have \eqn{\Delta > 10^{-10} I(t)}{D > 1e-10
#' I(t)}; of splits whose gains differ by less than that, the first
#' column and the lowest cut are kept. With two classes the altered
#' priors carry the loss matrix exactly; with more, only its row sums
#' enter the splits, while the whole matrix enters \eqn{R(t)} and the
#' forecast.
#'
#' A categorical column is split into two sets of its levels. For a
#' numeric outcome the levels held by the node are ordered by their mean
#' \eqn{\bar y}{ybar} and each cut of that order is tried, which finds
#' the best of all divisions (Fisher 1958); for two classes they are
#' ordered by the share \eqn{V_2 / V} and cut likewise, again the best
#' of all divisions (Breiman et al. 1984). For more than two classes
#' every one of the \eqn{2^{m-1} - 1}{2^(m-1) - 1} divisions of the
#' \eqn{m} levels held by the node is tried when \eqn{m \le
#' maxcat}{m <= maxcat}; with more levels a heuristic is used, which can
#' miss the best division: the levels are ordered by the share of each
#' class in turn and every cut of each order is tried. A level the node
#' does not hold when it is split, and a level of `newx` that `x` did not
#' have, goes to the child that received more rows (the left one on ties).
#'
#' A node is left unsplit when it has fewer than `minsplit`
#' rows, lies `maxdepth` splits below the root, has \eqn{R(t) \le
#' cp \cdot R(root)}{R(t) <= cp R(root)}, or has no split as above.
#'
#' @section Pruning:
#' For a penalty \eqn{\alpha \ge 0}{alpha >= 0} the cost-complexity of a
#' tree \eqn{T} is \eqn{R_\alpha(T) = \sum_{t \in leaves(T)} R(t) + \alpha
#' |T|}{R_alpha(T) = sum of R(t) over the leaves of T + alpha |T|},
#' \eqn{|T|} its number of splits. Each split node gets a complexity
#' \eqn{g(t)}, computed from the leaves upwards as 'rpart' does: with
#' \eqn{s_L, s_R} the splits and \eqn{r_L, r_R} the summed leaf risks of
#' its two branches,
#' \deqn{g(t) = \frac{R(t) - r_L - r_R}{s_L + s_R + 1},}{g(t) = (R(t) - r_L
#'   - r_R) / (s_L + s_R + 1),}
#' where a branch whose own complexity is below \eqn{g(t)} counts as a
#' leaf (\eqn{s = 0}, \eqn{r} its node's risk; the branch of lower
#' complexity is tried first and \eqn{g(t)} recomputed). A node of
#' \eqn{g(t) \le \alpha}{g(t) <= alpha}, \eqn{\alpha = cp \cdot
#' R(root)}{alpha = cp R(root)}, becomes a leaf; afterwards no node keeps
#' a complexity above its parent's. The subtree kept at a penalty
#' \eqn{\alpha}{alpha} consists of the nodes all of whose ancestors have
#' \eqn{g > \alpha}{g > alpha}; the subtrees are nested. `cptab` lists
#' them: `cp`, the distinct values \eqn{g / R(root)} in decreasing order
#' and `cp` itself last; `nsplit`, the splits of the subtree kept at that
#' value; `relerr`, its \eqn{\sum R(t) / R(root)}{sum of R(t) / R(root)}.
#' In the weakest-link pruning of Breiman et al. (1984, ch. 3) the
#' threshold of a node is \eqn{\{R(t) - R(T_t)\} / (|leaves(T_t)| -
#' 1)}{(R(t) - R(T_t)) / (leaves of T_t - 1)} over the branch \eqn{T_t}
#' still standing, recomputed after every pruning. The recursion above
#' gives the same value except when a branch holds a sub-branch weaker
#' than its parent and stronger than the node itself: the sub-branch is
#' then left out of \eqn{g(t)}, which comes out lower than the exact
#' threshold. The tests show a tree with the same nested subtrees as exact
#' weakest-link pruning and two of thirteen thresholds lower. This is the
#' table 'rpart' prints, kept so that results can be compared with it.
#'
#' @section Cross-validation:
#' With `fold`, row \eqn{r} of `cptab` is judged at the penalty
#' \eqn{\beta_r = \sqrt{cp_{r-1} cp_r}}{b_r = sqrt(cp_(r-1) cp_r)}
#' (\eqn{\beta_1 = 10\, cp_1}{b_1 = 10 cp_1}), the geometric mean of the
#' range over which its subtree is the best. For each fold a tree is
#' grown on the other rows, of weight \eqn{W_f}, with the factors
#' \eqn{f_k} of the whole sample and every penalty multiplied by \eqn{W_f
#' / W}; each row \eqn{i} of the fold runs down that tree's subtree at
#' \eqn{\beta_r}{b_r} to a forecast and an error \eqn{e_{ir} = f_{c_i}
#' L(c_i, \hat c)}{e_ir = f_(c_i) L(c_i, c^)} or \eqn{(y_i - \bar
#' y)^2}{(y_i - ybar)^2}. Then
#' \deqn{xerr_r = \frac{\sum_i w_i e_{ir}}{R(root)}, \qquad xstd_r =
#'   \frac{1}{R(root)} \sqrt{\sum_i w_i e_{ir}^2 - \frac{(\sum_i w_i
#'   e_{ir})^2}{W}}.}{xerr_r = sum_i w_i e_ir / R(root), xstd_r = sqrt(sum_i
#'   w_i e_ir^2 - (sum_i w_i e_ir)^2 / W) / R(root).}
#' `rule = "min"` keeps the subtree of least `xerr` (the first on ties);
#' `"1se"` keeps the smallest subtree whose `xerr` is within one `xstd` of
#' that minimum (Breiman et al. 1984, sec. 3.4.3). `xerr` estimates the
#' risk on new rows from the same population relative to no split; it is
#' itself noisy (different folds give different choices), and `xstd`
#' treats the rows as independent.
#'
#' @section What is not done:
#' With `sur = 0` (the default) missing values are refused: rows with a
#' missing predictor must be dropped, imputed (see [mipmm()]) or given an
#' indicator column before the call, or `sur` set above 0. No splits on
#' linear combinations
#' of columns, no Poisson or survival trees.
#'
#' @section Relation to rpart:
#' With `maxsurrogate = 0`, `rpart::rpart()` with `method = "class"` (`parms
#' = list(prior, loss, split)`) or `"anova"`, the same `weights`,
#' `minsplit`, `minbucket`, `maxdepth`, `cp` and `xval` equal to the fold of
#' each row gives the same partitions, cut points, `cptable`, `xerror` and
#' `xstd`, with factors too (tested). The differences: here the rows with
#' \eqn{x \le s}{x <= s} always go left, while 'rpart' puts the child of
#' lower mean first, so its node numbers can be mirrored; of splits with
#' equal gain 'rpart' may keep another; with the entropy and weights that
#' are not whole numbers 'rpart' can pass over a split in which a class is
#' used up on one side; and with a loss matrix that is not symmetric the
#' `xerror` of 'rpart' 4.1 differs from the \eqn{L(c_i, \hat c)}{L(c_i, c^)}
#' above (it agrees with the transposed matrix).
#'
#' The work is of order \eqn{p\, n \log n}{p n log n} for each level of the tree
#' and
#' the memory of order \eqn{n p}; with `fold`, once more for each fold.
#'
#' @section Algorithm:
#' Greedy recursive partitioning: at each node every column and every
#' split point between distinct values is tried, the best by the
#' criterion kept, until the stopping rules; then the cost-complexity
#' sequence of subtrees of Breiman et al. (1984) and the subtree of the
#' chosen penalty (with `fold`, the cross-validated one).
#'
#' @section Assumptions:
#' None for the tree as a fitted rule. Its error estimates assume new
#' rows like the training rows; the splits are unstable and are not effects.
#'
#' @param x The predictors, at least two rows, no missing values: a
#'   numeric matrix, or a data frame whose numeric columns are numbers
#'   (an ordered factor counts as the ranks of its levels) and whose
#'   factor, text and logical columns are categories, never read as
#'   numbers. Columns without a name are called `x1`, `x2`, ...
#' @param y The outcome, one value per row of `x`, no missing values: a
#'   factor, text or logical vector for classes (a factor keeps the order
#'   of its levels, other values are sorted), or numbers for a regression tree.
#' @param w Case weights: `NULL` for 1, or one number per row, none
#'   negative. Rows of weight 0 are left out. Weights count in every sum
#'   above; `minsplit` and `minbkt` count rows.
#' @param prior The prior probability of each class, positive and summing
#'   to 1, in the order of the classes or named by them; `NULL` for the
#'   weighted shares of the classes. Classes only.
#' @param loss The loss matrix, `K` by `K`: `loss[k, j]` is the loss of
#'   forecasting class `j` for a row of class `k`, 0 on the diagonal and
#'   positive elsewhere, in the order of the classes or with both
#'   dimnames set to them; `NULL` for 1 off the diagonal. A ratio of
#'   `loss[2, 1]` to `loss[1, 2]` of 5 makes a missed class 2 five times
#'   as costly as a false one (Berk 2019, sec. 5.3). Classes only.
#' @param crit The impurity of the splits for classes: `"gini"` or
#'   `"entropy"`. Default `"gini"`.
#' @param minsplit A node with fewer rows is not split: one whole number,
#'   at least 1. Default `20`.
#' @param minbkt The fewest rows of a child: one whole number, at least 1.
#'   Default `round(minsplit/3)`.
#' @param maxdepth The most splits between the root and a leaf: one whole
#'   number from 0 to 30. Default `30`.
#' @param maxcat With more than two classes, the most levels of a
#'   categorical column for which every division into two sets is tried:
#'   one whole number from 2 to 15. Default `10`.
#' @param cp The complexity below which a split is not kept, as a share of
#'   the risk of the root: one number, at least 0. Default `0.01`.
#' @param fold `NULL` for no cross-validation; one whole number, at least
#'   2, to deal the rows of positive weight into that many folds from
#'   `seed` (as [suplrn()] deals its folds); or the fold of each row,
#'   whole numbers from 1.
#' @param rule With `fold`, the subtree kept: `"min"` or `"1se"`.
#'   Default `"min"`.
#' @param newx The rows to forecast in `pred`: `NULL` for the rows of
#'   `x`, or a numeric matrix with the columns of `x` (a data frame when
#'   some of them are categories).
#' @param seed The seed of the folds: one whole number from 0 to
#'   4294967295. The same seed and data give the same folds on every
#'   platform. Default `1`.
#' @param sur The most surrogate splits kept per split: one whole number
#'   from 0 to 100 (0, the default, for none), or `TRUE` for 5 and `FALSE`
#'   for 0. With `sur > 0`, `x` may have missing values (`NA`), and rows
#'   with a missing `y` are dropped with a message. The split of a node on
#'   a column is then searched on the rows that column observes, and its
#'   decrease of impurity is that of those rows in units of weight, not
#'   scaled by the share of the node they hold (as rpart's code computes
#'   its improvement; Therneau and Atkinson, "An Introduction to Recursive
#'   Partitioning Using the RPART Routines", sec. 5); `minbkt` counts the
#'   rows observed. Each split keeps, among the other columns, the splits
#'   that best mimic it (CART's surrogate splits): a cut of a numeric
#'   column, or the best two-way partition of a categorical column's
#'   levels, each level going to the side to which the split sends most of
#'   its weight. They are computed on the rows observed on both columns,
#'   kept when they agree more than the majority rule on those rows, and
#'   ranked by the agreeing weight over the weight observed on the primary
#'   column. A row missing the chosen column goes down by the first
#'   surrogate whose column it has, else the majority way (rpart's
#'   `usesurrogate = 2`), and counts in the children. `predict()`, `newx`
#'   and [lrprd()] accept rows with missing values by the same rule.
#' @param object A `cartr` object.
#' @param type For `predict()`: `"class"`, the forecast class (a factor;
#'   for a numeric outcome the node mean, whatever `type`); `"prob"`, the
#'   class shares \eqn{p(k \mid t)}{p(k | t)} of the leaf, one column per
#'   class; `"node"`, the number of the leaf.
#' @inheritParams mlpfit
#' @param ... For `plot()`, passed to [graphics::plot()]; otherwise not used.
#' @return An object of class `cartr`, a list: `tree`, a data frame of the
#'   nodes of the subtree kept, in depth-first order (`node`, numbered 1
#'   for the root and `2 m`, `2 m + 1` for the children of node `m`; `var`,
#'   the column split on or `"<leaf>"`; `cut`, the cut point \eqn{s};
#'   `left`, for a categorical split the levels that go left; `n`,
#'   its rows; `wt`, their weight; `risk`, \eqn{R(t)}; `cmpl`, \eqn{g(t) /
#'   R(root)}; `gain`, \eqn{\Delta}{D}; `yval`, the forecast; and for
#'   classes one column of shares \eqn{p(k \mid t)}{p(k | t)} per class);
#'   `cptab`, the table of nested subtrees (`cp`, `nsplit`, `relerr`,
#'   `xerr`, `xstd`; the last two `NA` without `fold`); `cp`, the
#'   complexity of the subtree kept; `pred`, the forecasts at `newx`
#'   (classes: a factor); `type`, `"class"` or `"reg"`; and `mdl`, the
#'   whole tree grown at `cp`, which `predict()` reads, in the portable
#'   form of [lrprd()] (which forecasts from it here and outside R; the
#'   form keeps the `cp` chosen). `predict()` returns
#'   the forecasts at the rows of `newx` from the subtree kept at its `cp`
#'   (default: the one chosen); `print()` and `plot()` show the subtree
#'   kept and return the object invisibly.
#' @references
#'   Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
#'   *Classification and Regression Trees*. Wadsworth, Belmont, CA.
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal
#'   of the American Statistical Association*, 53(284), 789-798.
#'   \doi{10.1080/01621459.1958.10501479}
#'
#'   Therneau, T. M. and Atkinson, E. J. (2023). An introduction to
#'   recursive partitioning using the RPART routines. Vignette of the R
#'   package 'rpart'.
#' @seealso [rfcls()] for forests of such trees and [sgbst()] for boosted
#'   trees; [xpimp()] and [xppdp()], which take `function(z) predict(fit,
#'   z, "prob")[, 2]` as their prediction function.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(age = round(runif(300, 18, 60)), prior = rpois(300, 2))
#' y <- factor(ifelse(runif(300) < plogis(1 - 0.06 * x[, 1] + 0.5 * x[, 2]),
#'                    "fail", "none"))
#' # a missed failure five times as costly as a false alarm
#' L <- matrix(c(0, 1, 5, 0), 2, dimnames = list(levels(y), levels(y)))
#' f <- cartr(x, y, loss = L, fold = 5)
#' f
#' f$cptab
#' table(y, predict(f, x))
#' @export
cartr <- function(x, y, w = NULL, prior = NULL, loss = NULL,
                  crit = c("gini", "entropy"), minsplit = 20,
                  minbkt = round(minsplit / 3), maxdepth = 30, cp = 0.01,
                  maxcat = 10, fold = NULL, rule = c("min", "1se"),
                  newx = NULL, seed = 1, sur = 0) {
  fn <- "cartr"
  sur <- .cartsur(sur, fn)
  xi <- .lrnx(x, fn, na = sur > 0)
  x <- xi$x
  v <- .cartna(x, y, w, fold, sur)
  x <- v$x
  fold <- v$fold
  a <- .cartck(x, v$y, v$w, prior, loss, fn)
  crit <- .ckmarg("crit", fn)
  rule <- .ckmarg("rule", fn)
  ctl <- c(.cknum(minsplit, "minsplit", fn, min = 1, whole = TRUE),
           .cknum(minbkt, "minbkt", fn, min = 1, whole = TRUE),
           .cknum(maxdepth, "maxdepth", fn, min = 0, max = 30, whole = TRUE),
           .cknum(maxcat, "maxcat", fn, min = 2, max = 15, whole = TRUE),
           sur)
  cp <- .cknum(cp, "cp", fn, min = 0)
  seed <- .lrnseed(seed, fn)
  newx <- if (is.null(newx)) x else .lrnnew(newx, xi, fn, na = sur > 0)
  ok <- a$w > 0
  fd <- list(fold = NULL, nf = 0L)
  if (!is.null(fold)) fd <- .lrnfold(fold, nrow(x), seed, ok, fn)
  r <- .Call(C_clab_r_cartr, x[ok, , drop = FALSE], xi$ncat, a$reg, a$y[ok],
             length(a$lev), a$w[ok], a$prior, a$loss,
             match(crit, c("gini", "entropy")) - 1L, as.integer(ctl), cp,
             fd$fold[ok], fd$nf)
  .cartobj(r, a, xi[-1L], rule, newx)
}

#' @rdname cartr
#' @export
predict.cartr <- function(object, newx, type = c("class", "prob", "node"),
                          cp = NULL, ...) {
  fn <- "predict.cartr"
  type <- .ckmarg("type", fn)
  newx <- .lrnnew(newx, .lrxi(object$mdl), fn,
                  na = !is.null(object$mdl$soff))
  cp <- if (is.null(cp)) object$cp else .cknum(cp, "cp", fn, min = 0)
  .cartprd(object, newx, type, cp)
}

#' @rdname cartr
#' @export
print.cartr <- function(x, digits = 4L, ...) {
  d <- x$tree
  reg <- x$type == "reg"
  cat(if (reg) "Regression" else "Classification", "tree:",
      sum(d$var == "<leaf>"), "leaves, cp", format(x$cp, digits = digits),
      "\n")
  cat("node) split, n, risk, forecast", if (!reg) "(class shares)", "\n")
  s <- .cartsub(x$mdl, x$cp)
  k <- which(s$keep)
  dep <- floor(log2(d$node))
  lab <- rep("root", nrow(d))
  pk <- match(s$par[k], k)
  for (i in seq_along(k)[-1L]) {
    p <- pk[i]
    lf <- d$node[i] %% 2 == 0
    lab[i] <- if (is.na(d$left[p])) {
      paste(d$var[p], if (lf) "<=" else ">", format(d$cut[p], digits = digits))
    } else {
      paste0(d$var[p], if (lf) " in {" else " not in {", d$left[p], "}")
    }
  }
  for (i in seq_along(k)) {
    sh <- ""
    if (!reg) {
      sh <- paste0(" (", paste(format(unlist(d[i, x$mdl$lev]), digits = 3L),
                               collapse = " "), ")")
    }
    cat(strrep("  ", dep[i]), format(d$node[i]), ") ", lab[i], ", ",
        d$n[i], ", ", format(d$risk[i], digits = digits), ", ",
        format(d$yval[i], digits = digits), sh,
        if (d$var[i] == "<leaf>") " *", "\n", sep = "")
  }
  invisible(x)
}

#' @rdname cartr
#' @export
plot.cartr <- function(x, digits = 3L, ...) {
  .pck(x, "cartr", c("tree", "mdl", "cp"))
  d <- x$tree
  s <- .cartsub(x$mdl, x$cp)
  k <- which(s$keep)
  pk <- match(s$par[k], k)
  lf <- d$var == "<leaf>"
  n <- nrow(d)
  # leaves evenly spaced in their order; a split above the middle of its
  # children; height by depth
  xs <- numeric(n)
  xs[lf] <- seq_len(sum(lf))
  for (i in rev(seq_len(n))) {
    if (!lf[i]) xs[i] <- mean(xs[which(pk == i)])
  }
  ys <- -floor(log2(d$node))
  op <- graphics::par(mar = c(1, 1, 2, 1), xpd = NA)
  on.exit(graphics::par(op), add = TRUE)
  plot(xs, ys, type = "n", axes = FALSE, xlab = "", ylab = "",
       xlim = c(0.5, sum(lf) + 0.5), ylim = c(min(ys) - 0.5, 0.3), ...)
  for (i in seq_len(n)[-1L]) {
    graphics::segments(xs[pk[i]], ys[pk[i]], xs[i], ys[pk[i]])
    graphics::segments(xs[i], ys[pk[i]], xs[i], ys[i])
  }
  # a tree of one leaf (no split improved the criterion) has no split to
  # label: text() refuses zero labels
  if (all(lf)) {
    graphics::text(xs, ys, "root (no split)", pos = 3, cex = 0.8)
  } else {
    graphics::text(xs[!lf], ys[!lf], pos = 3, cex = 0.8,
                   ifelse(is.na(d$left[!lf]),
                          paste(d$var[!lf], "<=",
                                format(d$cut[!lf], digits = digits)),
                          paste0(d$var[!lf], " in {", d$left[!lf], "}")))
  }
  graphics::text(xs[lf], ys[lf], pos = 1, cex = 0.8,
                 paste0(format(d$yval[lf], digits = digits), "\nn=",
                        d$n[lf]))
  invisible(x)
}

#' sur of cartr(): TRUE for 5 and FALSE for 0, else a whole number to 100.
#' @noRd
.cartsur <- function(sur, fn) {
  if (is.logical(sur) && length(sur) == 1L && !is.na(sur)) {
    sur <- if (sur) 5 else 0
  }
  .cknum(sur, "sur", fn, min = 0, max = 100, whole = TRUE)
}

#' With surrogates, the rows with a missing response dropped (CART,
#' rpart's na.rpart) from x, y and, where they have a value per row, w and fold.
#' @noRd
.cartna <- function(x, y, w, fold, sur) {
  if (sur > 0 && length(y) == nrow(x) && anyNA(y)) {
    k <- !is.na(y)
    message(sprintf("cartr: %d row(s) with a missing `y` dropped", sum(!k)))
    x <- x[k, , drop = FALSE]
    y <- y[k]
    if (length(w) == length(k)) w <- w[k]
    if (length(fold) == length(k)) fold <- fold[k]
  }
  list(x = x, y = y, w = w, fold = fold)
}

#' The outcome, weights, priors and losses of cartr(), checked.
#' @noRd
.cartck <- function(x, y, w, prior, loss, fn) {
  n <- nrow(x)
  w <- .lrnw(w, n, fn)
  reg <- is.numeric(y) && !is.factor(y)
  if (reg) {
    y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
    if (length(y) != n) {
      .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
    }
    if (length(unique(y[w > 0])) < 2L) .ckstop(fn, "`y` is constant")
    if (!is.null(prior) || !is.null(loss)) {
      .ckstop(fn, "`prior` and `loss` are for classes, not for a numeric `y`")
    }
    return(list(reg = TRUE, y = y, w = w, lev = character(0), prior = NULL,
                loss = NULL))
  }
  cl <- .lrncls(y, n, fn)
  K <- length(cl$lev)
  if (length(unique(cl$k[w > 0])) < K) {
    .ckstop(fn, "every class of `y` needs a row of positive weight")
  }
  if (is.null(prior)) {
    prior <- as.numeric(rowsum(w, cl$k)) / sum(w)
  } else {
    prior <- .lrnbylev(prior, cl$lev, "prior", fn)
    if (any(prior <= 0) || abs(sum(prior) - 1) > 1e-8) {
      .ckstop(fn, "`prior` must be positive and sum to 1")
    }
  }
  if (is.null(loss)) {
    loss <- 1 - diag(K)
  } else {
    loss <- .cartloss(loss, cl$lev, fn)
  }
  list(reg = FALSE, y = cl$k, w = w, lev = cl$lev, prior = prior,
       loss = loss)
}

#' One number per class, in the order of the classes (by name when named).
#' @noRd
.lrnbylev <- function(v, lev, what, fn) {
  nm <- names(v)
  v <- as.numeric(.cknum(v, what, fn, scalar = FALSE))
  if (length(v) != length(lev)) {
    .ckstop(fn, "`%s` must have one value per class of `y`, %d", what,
            length(lev))
  }
  if (!is.null(nm)) {
    if (!setequal(nm, lev)) {
      .ckstop(fn, "the names of `%s` must be the classes of `y`: %s", what,
              toString(lev))
    }
    v <- v[match(lev, nm)]
  }
  v
}

#' A loss matrix: K x K, true class in rows, 0 on the diagonal, positive
#' elsewhere; reordered by its dimnames when it has them.
#' @noRd
.cartloss <- function(loss, lev, fn) {
  K <- length(lev)
  if (!is.matrix(loss) || !is.numeric(loss) || any(dim(loss) != K) ||
        !all(is.finite(loss))) {
    .ckstop(fn, "`loss` must be a %d x %d matrix of finite numbers", K, K)
  }
  rn <- rownames(loss)
  if (!is.null(rn)) {
    if (!setequal(rn, lev) || !identical(rn, colnames(loss))) {
      .ckstop(fn, paste("the row and column names of `loss` must both be",
                        "the classes of `y`: %s"), toString(lev))
    }
    loss <- loss[match(lev, rn), match(lev, rn), drop = FALSE]
  }
  if (any(diag(loss) != 0) || any(loss[row(loss) != col(loss)] <= 0)) {
    .ckstop(fn, "`loss` must be 0 on its diagonal and positive elsewhere")
  }
  matrix(as.numeric(loss), K, K)
}

#' The nodes of the tree `m` kept at complexity `cp`: `keep`, the nodes
#' reached, and `leaf`, which of all nodes end the subtree.
#' @noRd
.cartsub <- function(m, cp) {
  nn <- length(m$var)
  par <- integer(nn)
  i <- which(m$var >= 0L)
  par[i + 1L] <- i
  par[m$rgt[i] + 1L] <- i
  keep <- rep(TRUE, nn)
  for (k in seq_len(nn)[-1L]) {
    keep[k] <- keep[par[k]] && m$cmpl[par[k]] > cp
  }
  list(keep = keep, leaf = m$var < 0L | m$cmpl <= cp, par = par)
}

#' The cartr object from the kernel's result.
#' @noRd
.cartobj <- function(r, a, xi, rule, newx) {
  # the portable form of lrprd() (indices from 0, as the kernel keeps
  # them; 0 for the gain of a leaf and the cut point of a leaf or of a
  # split on categories); cp is set below, once chosen
  sp <- r$var > 0L
  m <- c(.lrhead("cartr", xi$nm),
         list(ncat = as.integer(xi$ncat),
              xlev = lapply(xi$lev, as.character),
              lev = if (a$reg) character(0) else a$lev, cp = 0,
              id = r$id, var = r$var - 1L,
              cut = ifelse(sp & r$cat == 0L, r$cut, 0),
              cat = r$cat - 1L, cs = r$cs, rgt = r$rgt - 1L,
              cmpl = r$cmpl, yval = r$yval, n = r$n, wt = r$wt,
              risk = r$risk, gain = ifelse(sp, r$gain, 0)))
  if (!is.null(r$soff)) {
    f <- c("soff", "svar", "scut", "sdir", "sagr", "maj", "scat", "scs")
    m[f] <- r[f]
  }
  if (!a$reg) {
    pr <- sweep(r$cnt, 2L, a$prior / r$cnt[1L, ], `*`)
    m$prob <- pr / rowSums(pr)
    dimnames(m$prob) <- list(NULL, a$lev)
  }
  cv <- length(r$xerr) > 0L
  tab <- data.frame(cp = r$cp, nsplit = r$nsplit, relerr = r$rel,
                    xerr = if (cv) r$xerr else NA_real_,
                    xstd = if (cv) r$xstd else NA_real_)
  sel <- nrow(tab)
  if (cv) {
    sel <- which.min(tab$xerr)
    if (rule == "1se") {
      sel <- which(tab$xerr <= tab$xerr[sel] + tab$xstd[sel])[1L]
    }
  }
  m$cp <- tab$cp[sel]
  o <- list(tree = NULL, cptab = tab, cp = tab$cp[sel], pred = NULL,
            type = if (a$reg) "reg" else "class", mdl = m)
  class(o) <- "cartr"
  o$tree <- .carttab(m, o$cp)
  o$pred <- .cartprd(o, newx, "class", o$cp)
  o
}

#' The table of the nodes kept at complexity `cp`.
#' @noRd
.carttab <- function(m, cp) {
  s <- .cartsub(m, cp)
  k <- which(s$keep)
  lf <- s$leaf[k]
  d <- data.frame(node = m$id[k],
                  var = ifelse(lf, "<leaf>", m$nm[pmax(m$var[k], 0L) + 1L]),
                  cut = ifelse(lf | m$cat[k] >= 0L, NA_real_, m$cut[k]),
                  left = ifelse(lf, NA_character_, .lrnleft(m, k)),
                  n = m$n[k],
                  wt = m$wt[k], risk = m$risk[k],
                  cmpl = ifelse(lf, NA_real_, m$cmpl[k]),
                  gain = ifelse(lf, NA_real_, m$gain[k]),
                  stringsAsFactors = FALSE)
  if (length(m$lev)) {
    d$yval <- m$lev[m$yval[k] + 1L]
    d <- cbind(d, m$prob[k, , drop = FALSE])
  } else {
    d$yval <- m$yval[k]
  }
  rownames(d) <- NULL
  d
}

#' The levels each node of `k` sends left (NA for a numeric split or a
#' leaf), from the blocks of flags of a tree model.
#' @noRd
.lrnleft <- function(m, k) {
  vapply(k, function(i) {
    if (m$var[i] < 0L || m$cat[i] < 0L) {
      return(NA_character_)
    }
    lv <- m$xlev[[m$var[i] + 1L]]
    paste(lv[m$cs[m$cat[i] + 1L + seq_along(lv)] == 1L], collapse = ",")
  }, "")
}

#' The forecasts of a cartr object at the coded rows `newx`.
#' @noRd
.cartprd <- function(object, newx, type, cp) {
  m <- object$mdl
  at <- if (is.null(m$soff)) {
    .Call(C_clab_r_cartp, newx, m$ncat, m$var + 1L, m$cut, m$cat + 1L,
          m$cs, m$rgt + 1L, m$cmpl, cp)
  } else {
    .Call(C_clab_r_cartps, newx, m$ncat, m$var + 1L, m$cut, m$cat + 1L,
          m$cs, m$rgt + 1L, m$cmpl, cp,
          list(as.integer(m$soff), as.integer(m$svar), as.double(m$scut),
               as.integer(m$sdir), as.integer(m$maj), as.integer(m$scat),
               as.integer(m$scs)))
  }
  if (type == "node") {
    return(m$id[at])
  }
  if (!length(m$lev)) {
    return(m$yval[at])
  }
  if (type == "prob") {
    return(m$prob[at, , drop = FALSE])
  }
  factor(m$lev[m$yval[at] + 1L], levels = m$lev)
}
