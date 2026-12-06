#' Policy tree
#'
#' Finds the shallow decision tree (depth 1 or 2) that assigns each row
#' one of two or more actions so as to maximise the sum of the doubly
#' robust (AIPW) scores of the assigned actions (Athey and Wager 2021;
#' Zhou, Athey and Wager 2023), by exhaustive search over the splits, as
#' 'policytree' does. Costs are subtracted from the scores first.
#'
#' The value reported is that of the tree on the rows it was found on
#' and is optimistic: learn on one part of the data and evaluate
#' [predict()] of the other part with [polval()]. The function does not
#' fit the nuisances, grows no tree deeper than 2, and does not prune by
#' cross-validation.
#'
#' @section Setting, notation and objective:
#' Row \eqn{i = 1, \dots, n}{i = 1..n} has covariates \eqn{X_i \in
#' R^p}{X_i in R^p} and scores \eqn{\Gamma_{ia}}{G_ia}, \eqn{a = 1,
#' \dots, A}{a = 1..A}, whose expectation given \eqn{X_i} is the mean
#' potential outcome \eqn{E[Y_i(a) \mid X_i]}{E[Y_i(a) | X_i]} (for two
#' actions the AIPW scores \eqn{\Gamma_{i0}, \Gamma_{i1}}{G_i0, G_i1} of
#' [polval()], action 1 untreated and action 2 treated; valid under
#' SUTVA, unconfoundedness and overlap with cross-fitted nuisances).
#' With costs \eqn{c_{ia}}{c_ia} and \eqn{\Pi_L}{P_L} the trees of depth
#' at most \eqn{L} whose nodes split on one covariate, \eqn{x_j \le
#' c}{x_j <= c} to the left, and whose leaves each name one action,
#' \deqn{\hat\pi = \operatorname{arg\,max}_{\pi \in \Pi_L} \sum_{i = 1}^n
#'   \{\Gamma_{i \pi(X_i)} - c_{i \pi(X_i)}\}.}{pihat = argmax over pi in
#'   P_L of sum_i (G_i,pi(X_i) - c_i,pi(X_i)).}
#' The population counterpart is the policy of the class with the
#' largest value \eqn{V(\pi)}{V(pi)} of [polval()]; the regret of
#' \eqn{\hat\pi}{pihat} against it falls at the rate
#' \eqn{n^{-1/2}}{1/sqrt(n)} (Athey and Wager 2021; Zhou et al. 2023).
#'
#' @section Algorithm:
#' Each covariate is cut between neighbouring distinct values; a
#' covariate with more than `bins` distinct values is cut at `bins`
#' quantiles (type 1, so every cut is a data value) and the tree is then
#' the best over those cuts only (`exact` is `FALSE`). A leaf takes the
#' action of largest score sum (the first of equals). Depth 1: for each
#' covariate, the score sums by bin and their running sums give the
#' value of every cut, \eqn{\max_a \sum_{x_{ij} \le c} \Gamma_{ia} +
#' \max_a \sum_{x_{ij} > c} \Gamma_{ia}}{max_a sum(G_ia: x_ij <= c) +
#' max_a sum(G_ia: x_ij > c)}, in \eqn{O(n + A B)} with \eqn{B} bins.
#' Depth 2: for each pair of covariates \eqn{(j, h)} the \eqn{B \times
#' B}{B x B} table of score sums by bin of both gives, by running sums
#' over the bins of \eqn{j}, the best split on \eqn{h} of each side of
#' every cut of \eqn{j}; the root cut maximises the sum of its two
#' sides' best values, each side being a leaf when no split of it does
#' better. Cost \eqn{O(p^2 (n + A B^2))}; the search is exhaustive and
#' the optimum global over the cuts considered. A split is made only
#' where it strictly improves the sum; among equal splits the first
#' covariate and smallest cut win; a split whose two leaves take the
#' same action is removed. Each leaf holds at least `minnode` rows.
#'
#' @section Assumptions:
#' The tree maximises the scores it is given; it estimates the best
#' policy of the class only when the scores are unbiased for \eqn{E[Y_i(a)
#' \mid X_i]}{E[Y_i(a) | X_i]}, which for the AIPW scores assumes SUTVA,
#' unconfoundedness given \eqn{X_i}, overlap (\eqn{\hat e}{e_hat} away from 0
#' and 1) and cross-fitted nuisances (Athey and Wager 2021). No standard
#' error is attached to `value`; it is an in-sample, optimistic value.
#'
#' @section Edge cases:
#' Missing values are refused. A constant covariate offers no split.
#' With no improving split the tree is one leaf: the best single
#' action. The tree does not depend on the order of the rows, and
#' depends on each covariate only through the order of its values (the
#' reported cuts are data values).
#'
#' @param x The covariates: a numeric matrix or a data frame of numeric
#'   columns, one row per observation. For `print()`, a result of
#'   `poltr()`.
#' @inheritParams blproj
#' @inheritParams polval
#' @inheritParams ctrhon
#' @param score `NULL`, or the matrix of doubly robust scores, one row
#'   per observation and one column per action (untreated then treated
#'   for two), or the result of [dmlx()] with `arm = TRUE` (its `score`).
#' @param depth The depth of the tree: 1 or 2 (the default).
#' @param minnode The fewest rows in a leaf: a whole number, at least 1.
#'   Default 1.
#' @param bins The most cut points tried per covariate: a whole number,
#'   at least 2; `Inf` for every distinct value. Default 256.
#' @return An object of class `poltr`, a list: `tree`, a data frame with
#'   a row per node, the root first: `node`, `var` and `col` (the
#'   covariate split on and its column; `NA` for a leaf), `cut` (rows
#'   with a value at most `cut` go to `left`, the others to `right`),
#'   `left`, `right` (node numbers), `action` (leaves: the action, from
#'   1), `n` (rows) and `total` (the score sum of the node under the
#'   tree below it); `pred`, the action of each row; `total`, the score
#'   sum of the tree; `value`, `total` over the rows; `base`, the score
#'   sum of the best single action; `depth`; `exact`, `FALSE` when some
#'   covariate was cut at quantiles; `names`, the covariates; `mdl`, the
#'   tree in the portable form of [lrprd()] (which forecasts from it here
#'   and outside R).
#' @references
#'   Athey, S. and Wager, S. (2021). Policy learning with observational
#'   data. *Econometrica*, 89(1), 133-161. \doi{10.3982/ECTA15732}
#'
#'   Zhou, Z., Athey, S. and Wager, S. (2023). Offline multi-action
#'   policy learning: generalization and optimization. *Operations
#'   Research*, 71(1), 148-183. \doi{10.1287/opre.2022.2271}
#' @seealso [polval()] to evaluate the policy on held-out rows,
#'   [cstcrv()] for budgets, [ctrhon()] for a tree of effects.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' n <- 300
#' x <- matrix(runif(n * 3), n, dimnames = list(NULL, c("a", "b", "c")))
#' d <- rbinom(n, 1, 0.5)
#' y <- (x[, 2] - 0.5) * d + rnorm(n, sd = 0.1)
#' tr <- seq_len(n) <= 200
#' f <- poltr(x[tr, ], y[tr], d[tr], m1 = 0, m0 = 0, ps = 0.5, depth = 1)
#' f
#' polval(y[!tr], d[!tr], pol = predict(f, x[!tr, ]) == 2)
#' @export
poltr <- function(x, y = NULL, d = NULL, m1 = NULL, m0 = NULL, ps = NULL,
                  score = NULL, cost = 0, depth = 2, minnode = 1,
                  bins = 256) {
  fn <- "poltr"
  depth <- .cknum(depth, "depth", fn, min = 1, max = 2, whole = TRUE)
  mn <- .cknum(minnode, "minnode", fn, min = 1, whole = TRUE)
  if (!identical(bins, Inf)) {
    bins <- .cknum(bins, "bins", fn, min = 2, whole = TRUE)
  }
  g <- .pqsc(fn, y, d, m1, m0, ps, score)
  n <- nrow(g)
  x <- .pqx(fn, x, n)
  g <- g - .pqcs(fn, cost, n, ncol(g))
  r <- .Call(C_clab_r_svk, "pqfit",
             list(g = g, x = x, bins = as.double(bins), depth = depth,
                  mn = mn))
  tr <- r$tree
  tree <- data.frame(node = tr$node, var = colnames(x)[tr$col],
                     col = tr$col, cut = tr$cut, left = tr$left,
                     right = tr$right, action = tr$action, n = tr$n,
                     total = tr$total, stringsAsFactors = FALSE)
  out <- list(tree = tree, pred = NULL, total = r$total,
              value = r$total / n, base = r$base,
              depth = as.integer(depth), exact = r$exact,
              names = colnames(x))
  out$mdl <- .lrpqm("poltr", out$tree, colnames(x),
                    ifelse(is.na(out$tree$col), out$tree$action, 0L))
  class(out) <- "poltr"
  out$pred <- stats::predict(out, x)
  out
}

#' @rdname poltr
#' @param object A result of `poltr()`; for `predict()`, `newx` is
#'   then the covariates of the rows to assign.
#' @param newx The rows to assign an action: a matrix or data frame with
#'   the columns of the `x` of the fit, in its order.
#' @return `predict()` returns the action of each row of `newx`.
#' @export
predict.poltr <- function(object, newx, ...) {
  fn <- "poltr"
  x <- .pqx(fn, newx, NA, "newx")
  if (ncol(x) != length(object[["names"]])) {
    .ckstop(fn, "`newx` must have the %d columns of the fit",
            length(object[["names"]]))
  }
  t <- object[["tree"]]
  .Call(C_clab_r_svk, "pqpred",
        list(x = x, col = t$col, cut = t$cut, left = t$left,
             right = t$right, action = t$action))
}

#' @rdname poltr
#' @export
print.poltr <- function(x, ...) {
  t <- x[["tree"]]
  cat("poltr: policy tree of depth ", x[["depth"]], ", ", t$n[1L],
      " rows; value ", format(x[["value"]], digits = 4),
      if (!x[["exact"]]) " (cuts at quantiles)", "\n", sep = "")
  show <- function(id, ind) {
    if (is.na(t$col[id])) {
      cat(ind, "action ", t$action[id], " (", t$n[id], " rows)\n",
          sep = "")
    } else {
      cat(ind, t$var[id], " <= ", format(t$cut[id]), "\n", sep = "")
      show(t$left[id], paste0(ind, "  "))
      cat(ind, t$var[id], " > ", format(t$cut[id]), "\n", sep = "")
      show(t$right[id], paste0(ind, "  "))
    }
  }
  show(1L, "")
  invisible(x)
}
