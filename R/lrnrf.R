#' Classification forest with bags stratified by class
#'
#' Grows a random forest of classification trees (Breiman 2001) for an
#' outcome of two or more classes and returns, for each training row, the
#' votes of the trees that did not use it (its out-of-bag votes), the
#' class forecast from them, the vote margin and the confusion table of
#' those forecasts; on request the importance of each column for each
#' class and the forest itself, from which `predict()` forecasts new rows
#' without refitting. The rows of each tree can be drawn from each class
#' separately (`nbag`), which is how Berk (2019, sec. 5.5 and 7.1) builds
#' the relative costs of false negatives and false positives into the
#' forest.
#'
#' @section Notation and algorithm:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i} and a
#' class
#' \eqn{c_i \in \{1, \dots, K\}}{c_i in {1, ..., K}}; \eqn{n_k} rows are of
#' class \eqn{k}. For
#' each tree \eqn{b = 1, \dots, B}{b = 1, ..., B} (`ntree`):
#' \enumerate{
#' \item A bag is drawn. With `nbag = NULL`, \eqn{n} rows from all rows
#'   (the bootstrap sample of Breiman 2001). With `nbag`, \eqn{m_k} rows
#'   from the rows of class \eqn{k}, for each class. Draws are with
#'   replacement, each row of its stratum equally likely or, with `w`,
#'   with chance \eqn{w_i / \sum w}{w_i / sum w} over the stratum; or
#'   without replacement (`repl = FALSE`; with `w` by the keys
#'   \eqn{\log(u_i) / w_i}{log(u_i) / w_i}, \eqn{u_i} uniform, the largest
#'   keys drawn: Efraimidis and Spirakis 2006).
#' \item A tree is grown on the bag, a row drawn \eqn{r} times counting
#'   \eqn{r} times. A node \eqn{t} with class counts \eqn{N_k(t)}, \eqn{N(t)
#'   = \sum_k N_k(t)}{N(t) = sum_k N_k(t)}, is a leaf when \eqn{N(t) \le
#'   minnode}{N(t) <= minnode} or all its rows are of one class. Otherwise
#'   `mtry` columns are drawn without replacement and the node is split
#'   on the column and cut that give the largest decrease of the Gini
#'   mass
#' \deqn{\begin{aligned} \Delta &= I(t) - I(t_L) - I(t_R), \\ I(t) &= N(t) -
#'   \frac{\sum_k N_k(t)^2}{N(t)} = N(t) \sum_k q_k (1 - q_k), \\ q_k &=
#'   \frac{N_k(t)}{N(t)}, \end{aligned}}{D = I(t) - I(t_L) - I(t_R), I(t) = N(t)
#'     - sum_k N_k(t)^2 / N(t) = N(t) sum_k q_k (1 - q_k), q_k = N_k(t) /
#'     N(t),}
#'   over the cuts between neighbouring values of a numeric column held
#'   by the node (rows with \eqn{x \le s}{x <= s} go left) and the
#'   divisions of the levels of a categorical column into two sets, as in
#'   [cartr()]. A node none of whose drawn columns has a split with
#'   \eqn{\Delta > 10^{-10} I(t)}{D > 1e-10 I(t)} is a leaf. Trees are not
#'   pruned.
#' \item A leaf votes for its largest class \eqn{\arg\max_k
#'   N_k(t)}{argmax_k N_k(t)} (the lowest class on ties).
#' }
#' A numeric column with more than 256 distinct values is cut at 255 of
#' its order statistics only, as in [rfor()]; with at most 256 every
#' cut is tried, and a forest of one tree on all rows without
#' replacement and `mtry` equal to the number of columns is the unpruned
#' tree of [cartr()] (tested).
#'
#' @section Votes, margins and the confusion table:
#' Let \eqn{O_i} be the trees whose bag does not hold row \eqn{i} (`noob`
#' is their number) and \eqn{T_b(x)} the class tree \eqn{b} votes for at
#' \eqn{x}. The out-of-bag vote share, the forecast and the margin
#' (Breiman 2001) of row \eqn{i} are
#' \deqn{\begin{aligned} v_{ik} &= \frac{\#\{b \in O_i : T_b(x_i) = k\}}{\#
#'   O_i}, \\ \hat c_i &= \arg\max_k v_{ik}, \\ m_i &= v_{i c_i} - \max_{k \ne
#'   c_i} v_{ik} \end{aligned}}{v_ik = #(b in O_i : T_b(x_i) = k) / #O_i, c^_i =
#'   argmax_k v_ik, m_i = v_(i, c_i) - max_(k != c_i) v_ik}
#' (the lowest class on ties; `NA` for a row in every bag). A row is
#' forecast correctly exactly when \eqn{m_i > 0} or it ties in favour of
#' its class; with two classes \eqn{m_i = 2 v_{i c_i} - 1}{m_i = 2 v_(i,
#' c_i) - 1}. For a new row the shares are taken over all \eqn{B} trees.
#' `conf` crosses the true class (rows) with \eqn{\hat c_i}{c^_i}
#' (columns), \eqn{n_{kj}}{n_kj} rows of class \eqn{k} forecast as
#' \eqn{j}; `err` gives for each class the classification error
#' \eqn{1 - n_{kk} / \sum_j n_{kj}}{1 - n_kk / sum_j n_kj} (`cerr`, read
#' along a row: how often a true \eqn{k} is missed) and the forecasting
#' error \eqn{1 - n_{kk} / \sum_j n_{jk}}{1 - n_kk / sum_j n_jk} (`ferr`,
#' read down a column: how often a forecast of \eqn{k} is wrong), as Berk
#' (2019, sec. 5.4) reads the table. Because no tree votes on a row it
#' was grown on, the table estimates the errors on new rows from the same
#' population; it carries no interval (see [fair()] for intervals on a
#' two-class table).
#'
#' A vote share is not a probability of the class (Berk 2019, sec. 5.5):
#' it measures how far the trees agree, and with stratified bags it is
#' shifted by design. Use the shares and the margins as a measure of the
#' reliability of a forecast (the histogram `plot()` draws), not as risk.
#'
#' @section Costs through the bags:
#' In a bag with \eqn{m_k} rows of class \eqn{k} the classes have the
#' shares \eqn{m_k / \sum_l m_l}{m_k / sum_l m_l} in place of \eqn{n_k /
#' n}. Growing trees under a prior \eqn{\pi'}{pi'} with equal costs is, for
#' two classes, growing them under the prior \eqn{\pi}{pi} with costs
#' \eqn{C_k} of missing class \eqn{k} such that \eqn{C_1 \pi_1 : C_2
#' \pi_2 = \pi'_1 : \pi'_2}{C_1 pi_1 : C_2 pi_2 = pi'_1 : pi'_2} (Breiman
#' et al. 1984, sec. 4.4), so the bags imply the relative cost
#' \deqn{\frac{C_1}{C_2} = \frac{m_1 / n_1}{m_2 / n_2}.}{C_1 / C_2 = (m_1 /
#'   n_1) / (m_2 / n_2).}
#' This is a starting value only. What the forest delivers is read from
#' `conf`: the ratio of false negatives to false positives there should
#' be near the ratio of their costs agreed for the decision, and `nbag`
#' is changed until it is (Berk 2019, sec. 7.1). Raising the share of a
#' class in the bags lowers its classification error and raises that of
#' the others (tested).
#'
#' @section Importance:
#' With `imp`, for tree \eqn{b} let \eqn{A_{bk}}{A_bk} be the rows of
#' class \eqn{k} out of its bag, \eqn{r_{bk}}{r_bk} the number of them
#' the tree votes right and \eqn{r_{bk}^{(j)}}{r_bk(j)} that number after
#' the values of column \eqn{j} are shuffled among all the rows out of
#' the bag. The importance of column \eqn{j} for class \eqn{k} is the mean
#' fall in the share voted right,
#' \deqn{imp_{jk} = \frac{1}{B} \sum_{b=1}^{B} \frac{r_{bk} -
#'   r_{bk}^{(j)}}{\# A_{bk}},}{imp_jk = (1 / B) sum_b (r_bk - r_bk(j)) /
#'   #A_bk,}
#' a tree with no such row adding 0; column `all` is the same over the
#' rows of all classes. These are differences of proportions, not
#' divided by their standard deviation over trees (Berk 2019, sec. 5.5.2,
#' argues for this form; it is `importance(scale = FALSE)` of
#' 'randomForest'). A column no tree splits on has importance exactly 0.
#' The measure says how much the forecasts of this forest lean on a
#' column given the others; correlated columns share their importance,
#' and it is not a causal effect.
#'
#' @section Proximities and Gini importance:
#' With \eqn{\ell_b(i)}{l_b(i)} the leaf of tree \eqn{b} that row \eqn{i}
#' of `x` reaches and \eqn{c_{bi}}{c_bi} the times row \eqn{i} is in tree
#' \eqn{b}'s bag, the proximity of rows \eqn{i \ne j}{i != j} is
#' \deqn{P_{ij} = \frac{\sum_b 1\{c_{bi} = c_{bj} = 0\}\, 1\{\ell_b(i) =
#' \ell_b(j)\}}{\sum_b 1\{c_{bi} = c_{bj} = 0\}}}{P_ij = sum_b 1(c_bi =
#' c_bj = 0) 1(l_b(i) = l_b(j)) / sum_b 1(c_bi = c_bj = 0)}
#' over the trees that left both rows out of their bag (Breiman 2001;
#' Berk 2016, ch. 5; `randomForest`'s `oob.prox`), 0 for a pair never
#' out together, and \eqn{P_{ii} = 1}{P_ii = 1}. Gini importance: for a
#' split node \eqn{t} with children \eqn{t_L, t_R}{tL, tR}, \eqn{W_t} the
#' number of bag draws that reach it (each row counted \eqn{c_{bi}}{c_bi}
#' times, as the tree was grown on them) and \eqn{G_t = 1 - \sum_c
#' p_{tc}^2}{G_t = 1 - sum_c p_tc^2} the Gini index of their class shares,
#' \deqn{I_j = \frac{1}{B\,W} \sum_b \sum_{t \text{ splits on } j}
#' (W_t G_t - W_{t_L} G_{t_L} - W_{t_R} G_{t_R})}{I_j = (1 / (B W)) sum_b
#' sum_(t splits on j) (W_t G_t - W_tL G_tL - W_tR G_tR)}
#' with \eqn{W} the draws of the first tree's bag. The bag counts are
#' returned as `inb` (rows by trees). `randomForest`'s `MeanDecreaseGini`
#' is not scaled by \eqn{W}; the ranking of columns is usually the same. Gini
#' importance favours columns with
#' many distinct values (Strobl et al. 2007); the permutation importance
#' (`imp = TRUE`) does not. Proximities take \eqn{O(n^2 B)}{O(n^2 B)}
#' time and \eqn{n^2} numbers of memory.
#'
#' @section What is not done:
#' Missing values are refused (see [rfimp()]). No regression forest (see
#' [rfor()]), no class weights inside the Gini
#' index: costs enter through `nbag`, or through `w`. The result depends
#' on the order of the rows (the draws go by position) unless every row
#' is in every bag. One thread; the work is of order `ntree` times
#' `mtry` times \eqn{m \log m}{m log m} for bags of \eqn{m} rows grown to
#' purity, and a kept forest holds about two nodes per distinct bagged
#' row and tree.
#'
#' @section Assumptions:
#' None for the forest as an algorithm. The out-of-bag error estimates
#' the error on new rows drawn like the training rows; stratified bags
#' change the implied costs and hence the forecasts, by design.
#'
#' @param x The predictors, at least two rows, no missing values: a
#'   numeric matrix, or a data frame whose numeric columns are numbers
#'   (an ordered factor counts as the ranks of its levels) and whose
#'   factor, text and logical columns are categories.
#' @param y The class of each row, no missing values: a factor (its
#'   levels in their order), or text, logical or numeric values (sorted).
#' @param w `NULL` for equal chances, or one number per row, none
#'   negative: the chance of a row to be drawn into a bag, relative to
#'   the other rows of its stratum. A row of weight 0 is never in a bag,
#'   so every tree votes on it.
#' @param nbag `NULL` for bags of as many rows as `x` has (of positive
#'   weight), drawn from all rows; or the rows to draw from each class,
#'   whole numbers in the order of the classes or named by them.
#' @param repl `TRUE` to draw with replacement, `FALSE` without (a
#'   stratum then needs as many rows as are drawn from it). Default `TRUE`.
#' @param ntree The number of trees: one whole number, at least 1.
#'   Default `500`.
#' @param mtry The columns tried at each split: `NULL` for the whole part
#'   of \eqn{\sqrt{p}}{sqrt(p)}, \eqn{p} the number of columns, or one
#'   whole number from 1 to \eqn{p}.
#' @param minnode A node with at most this many bagged rows is not split:
#'   one whole number, at least 1. Default `1`.
#' @param maxcat With more than two classes, the most levels of a
#'   categorical column for which every division into two sets is tried
#'   (see [cartr()]): one whole number from 2 to 15. Default `10`.
#' @param imp `TRUE` to compute the importance of each column. Default
#'   `FALSE`.
#' @param keep `TRUE` to keep the forest in the result, for `predict()`.
#'   Default `FALSE`.
#' @param prox `TRUE` for the proximities of the rows of `x`. Default
#'   `FALSE`.
#' @param gini `TRUE` for the Gini importance of each column. Default
#'   `FALSE`.
#' @param newx `NULL` (the default) for no forecasts, or rows to forecast
#'   now: a numeric matrix with the
#'   columns of `x` (a data frame when some are categories).
#' @param seed The seed of the draws: one whole number from 0 to
#'   4294967295. The same seed and data give the same forest on every
#'   platform. Default `1`.
#' @param object An `rfcls` object.
#' @param type For `predict()`: `"class"`, the class of most votes (a
#'   factor); `"vote"`, the vote shares, one column per class;
#'   `"clogit"`, the centred logits \eqn{\log v_k - K^{-1} \sum_l \log
#'   v_l}{log v_k - mean_l log v_l} of the shares (a share of 0 counts as
#'   the machine epsilon), the scale of the partial response plots of
#'   Berk (2019, sec. 5.5.3).
#' @inheritParams mlpfit
#' @param ... For `plot()`, passed to [graphics::hist()]; otherwise not
#'   used.
#' @return An object of class `rfcls`, a list: `vote`, the out-of-bag
#'   vote shares (one row per row of `x`, one column per class); `class`,
#'   the out-of-bag forecasts (a factor); `margin`, the margins; `noob`,
#'   the number of trees that left each row out; `conf`, the confusion
#'   table of `class` (true class in rows); `err`, a data frame (`class`,
#'   `cerr`, `ferr`); `imp`, with `imp = TRUE` a matrix of importances
#'   (one row per column of `x`, one column per class and `all`); `pred`
#'   and `pvote`, with `newx` its forecasts (a factor) and vote shares;
#'   `lev`, the classes; `nbag`, `ntree`, `mtry` as used; `xi`, the names
#'   and levels of the columns; and `mdl`, with `keep = TRUE` the forest
#'   in the portable form of [rfprd()] (which also forecasts from it
#'   outside R; [frmdl()] writes it as JSON); with `prox = TRUE`,
#'   `prox`, the \eqn{n \times n}{n x n} proximities; with `gini = TRUE`,
#'   `gini`, the Gini importance of each column (named); with either,
#'   `inb`, the bag counts (rows by trees).
#'   `predict()` returns the forecasts of a kept forest at `newx`;
#'   `print()` shows the out-of-bag table and `plot()` the histogram of
#'   the margins, both returning the object invisibly.
#' @references
#'   Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
#'   \doi{10.1023/A:1010933404324}
#'
#'   Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
#'   *Classification and Regression Trees*. Wadsworth, Belmont, CA.
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Strobl, C., Boulesteix, A.-L., Zeileis, A. and Hothorn, T. (2007).
#'   Bias in random forest variable importance measures: illustrations,
#'   sources and a solution. *BMC Bioinformatics*, 8, 25.
#'   \doi{10.1186/1471-2105-8-25}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Efraimidis, P. S. and Spirakis, P. G. (2006). Weighted random
#'   sampling with a reservoir. *Information Processing Letters*, 97(5),
#'   181-185. \doi{10.1016/j.ipl.2005.11.003}
#' @seealso [cartr()] for one tree, [rfor()] for regression and
#'   probability forests, [sgbst()] for boosted trees; [xpimp()],
#'   [xppdp()], [xpale()] and [xpshap()], which take `function(z)
#'   predict(fit, z, "vote")[, 2]` as their prediction function.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
#' y <- factor(ifelse(runif(400) < plogis(-0.06 * x[, 1] + 0.5 * x[, 2]),
#'                    "fail", "none"))
#' table(y)
#' # more failures in each bag: fewer missed failures, more false alarms
#' f <- rfcls(x, y, nbag = c(fail = 80, none = 60), ntree = 100, imp = TRUE,
#'            keep = TRUE)
#' f
#' f$imp
#' predict(f, cbind(age = c(20, 50), prior = c(4, 0)), "vote")
#' @export
rfcls <- function(x, y, w = NULL, nbag = NULL, repl = TRUE, ntree = 500,
                  mtry = NULL, minnode = 1, maxcat = 10, imp = FALSE,
                  keep = FALSE, newx = NULL, seed = 1, prox = FALSE,
                  gini = FALSE) {
  fn <- "rfcls"
  xi <- .lrnx(x, fn)
  x <- xi$x
  n <- nrow(x)
  p <- ncol(x)
  cl <- .lrncls(y, n, fn)
  K <- length(cl$lev)
  if (!is.null(w)) w <- .lrnw(w, n, fn)
  repl <- .ckflag(repl, "repl", fn)
  nb <- .rfbag(nbag, cl, w, repl, fn)
  if (is.null(mtry)) mtry <- max(floor(sqrt(p)), 1)
  ctl <- c(repl, .cknum(ntree, "ntree", fn, min = 1, whole = TRUE),
           .cknum(mtry, "mtry", fn, min = 1, max = p, whole = TRUE),
           .cknum(minnode, "minnode", fn, min = 1, whole = TRUE),
           .cknum(maxcat, "maxcat", fn, min = 2, max = 15, whole = TRUE),
           .ckflag(imp, "imp", fn), .ckflag(keep, "keep", fn))
  # proximities and Gini importance are computed from the forest's trees
  px <- c(.ckflag(prox, "prox", fn), .ckflag(gini, "gini", fn))
  if (any(px)) ctl[7L] <- 1L
  seed <- .lrnseed(seed, fn)
  if (!is.null(newx)) newx <- .lrnnew(newx, xi, fn)
  r <- .Call(C_clab_r_rfcls, x, xi$ncat, cl$k, K, w, !is.null(nbag),
             as.integer(nb), as.integer(ctl), seed, newx)
  o <- .rfobj(r, cl, xi[-1L], nb, ctl, newx)
  if (any(px)) {
    # the bags: Gini importance over each tree's bag rows (as many times
    # as drawn), proximities over the trees that left both rows out
    o$inb <- matrix(r$inb, n)
    wk <- .rfwalk(o$mdl, x, xi$ncat, cl$k, o$inb, K)
    if (px[1L]) o$prox <- .rfprx(wk$node, o$inb)
    if (px[2L]) o$gini <- stats::setNames(.rfgini(o$mdl, wk$cnt, p), xi$nm)
    if (!keep) o$mdl <- NULL
  }
  o
}

#' @rdname rfcls
#' @export
predict.rfcls <- function(object, newx, type = c("class", "vote", "clogit"),
                          ...) {
  fn <- "predict.rfcls"
  type <- .ckmarg("type", fn)
  m <- object$mdl
  if (is.null(m)) {
    .ckstop(fn, "the forest was not kept: fit it with `keep = TRUE`")
  }
  newx <- .lrnnew(newx, object$xi, fn)
  v <- .Call(C_clab_r_rfclp, newx, object$xi$ncat, length(object$lev), m$off,
             m$var, m$cut, m$cat, m$cs, m$rgt, m$lc)
  dimnames(v) <- list(NULL, object$lev)
  if (type == "vote") {
    return(v)
  }
  if (type == "class") {
    return(.rfmax(v, object$lev))
  }
  l <- log(pmax(v, .Machine$double.eps))
  l - rowMeans(l)
}

#' @rdname rfcls
#' @export
print.rfcls <- function(x, digits = 3L, ...) {
  ok <- !is.na(x$class)
  cat("Classification forest: ", x$ntree, " trees, ", x$mtry,
      " columns tried at a split; bags of ", toString(x$nbag),
      " rows", if (length(x$nbag) > 1L) " by class", "\n", sep = "")
  cat("Out of bag (", sum(ok), " of ", length(ok), " rows): error ",
      format(1 - sum(diag(x$conf)) / sum(x$conf), digits = digits), "\n",
      sep = "")
  print(x$conf)
  print(x$err, digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname rfcls
#' @export
plot.rfcls <- function(x, ...) {
  .pck(x, "rfcls", "margin")
  graphics::hist(x$margin, xlim = c(-1, 1), xlab = "Margin",
                 main = "Out-of-bag vote margins", ...)
  graphics::abline(v = 0, lty = 2)
  invisible(x)
}

#' The bag sizes of rfcls(): one per class (by name when named), or the
#' number of rows for NULL (one bag from all rows).
#' @noRd
.rfbag <- function(nbag, cl, w, repl, fn) {
  ok <- if (is.null(w)) rep(TRUE, length(cl$k)) else w > 0
  if (is.null(nbag)) {
    return(sum(ok))
  }
  nb <- .lrnbylev(nbag, cl$lev, "nbag", fn)
  if (any(nb < 0) || any(nb != round(nb)) || sum(nb) < 1) {
    .ckstop(fn, "`nbag` must be whole numbers, none negative, not all 0")
  }
  nk <- tabulate(cl$k[ok] + 1L, length(cl$lev))
  bad <- which(nb > 0 & (nk == 0 | (!repl & nb > nk)))[1L]
  if (!is.na(bad)) {
    .ckstop(fn, paste("`nbag` asks for %d rows of class %s, which has %d",
                      "of positive weight%s"), nb[bad], cl$lev[bad],
            nk[bad], if (nk[bad] > 0) " (draws without replacement)" else "")
  }
  nb
}

#' The kept forest of rfcls() in the portable form of rfprd(): the columns
#' and classes with the trees (NULL when not kept).
#' @noRd
.rfmdl <- function(m, xi, lev) {
  if (is.null(m)) {
    return(NULL)
  }
  c(.frhead("rfcls", length(xi$nm)),
    list(lev = lev, nm = xi$nm, ncat = as.integer(xi$ncat),
         xlev = lapply(xi$lev, as.character)),
    m[c("off", "var", "cut", "cat", "cs", "rgt", "lc")])
}

#' The rfcls object from the kernel's result.
#' @noRd
.rfobj <- function(r, cl, xi, nb, ctl, newx) {
  lev <- cl$lev
  K <- length(lev)
  n <- length(cl$k)
  dimnames(r$vote) <- list(NULL, lev)
  cls <- .rfmax(r$vote, lev)
  act <- factor(lev[cl$k + 1L], levels = lev)
  conf <- table(actual = act, forecast = cls)
  o <- list(vote = r$vote, class = cls,
            margin = .rfmrg(r$vote, cl$k + 1L), noob = r$noob,
            conf = conf,
            err = data.frame(class = lev,
                             cerr = 1 - diag(conf) / rowSums(conf),
                             ferr = 1 - diag(conf) / colSums(conf),
                             stringsAsFactors = FALSE),
            imp = NULL, pred = NULL, pvote = NULL, lev = lev, nbag = nb,
            ntree = ctl[2L], mtry = ctl[3L], xi = xi,
            mdl = .rfmdl(r$mdl, xi, lev))
  rownames(o$err) <- NULL
  if (!is.null(r$imp)) {
    o$imp <- r$imp
    dimnames(o$imp) <- list(xi$nm, c(lev, "all"))
  }
  if (!is.null(newx)) {
    o$pvote <- r$pvote
    dimnames(o$pvote) <- list(NULL, lev)
    o$pred <- .rfmax(o$pvote, lev)
  }
  class(o) <- "rfcls"
  o
}

#' The margin of each row of the vote shares `v`, `k` its true class (a
#' column of `v`): the share of the true class less the largest other.
#' @noRd
.rfmrg <- function(v, k) {
  .nan(.Call(C_clab_r_svk, "rfvk", list(v = v, k = as.double(k)))[["mg"]])
}

#' The class of most votes in each row (the first on ties; NA for a row
#' without votes).
#' @noRd
.rfmax <- function(v, lev) {
  k <- .Call(C_clab_r_svk, "rfvk", list(v = v, k = numeric(0)))[["cls"]]
  factor(lev[k], levels = lev)
}
