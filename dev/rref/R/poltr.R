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
  bn <- .pqbin(x, bins)
  t <- .pqgrow(g, bn, seq_len(n), as.integer(depth), mn)
  out <- list(tree = .pqflat(t, colnames(x)), pred = NULL, total = t$v,
              value = t$v / n, base = max(colSums(g)),
              depth = as.integer(depth),
              exact = all(vapply(bn, function(z) z$exact, NA)),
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
  nd <- rep(1L, nrow(x))
  repeat {
    sp <- !is.na(t$col[nd])
    if (!any(sp)) break
    i <- which(sp)
    lf <- x[cbind(i, t$col[nd[i]])] <= t$cut[nd[i]]
    nd[i] <- ifelse(lf, t$left[nd[i]], t$right[nd[i]])
  }
  t$action[nd]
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

# Each column of x as bins: every distinct value when there are at most
# `bins`, else cuts at quantiles that are data values. `cut` is the
# largest value of each bin.
.pqbin <- function(x, bins) {
  lapply(seq_len(ncol(x)), function(j) {
    u <- sort(unique(x[, j]))
    ex <- length(u) <= bins
    if (!ex) {
      u <- unique(stats::quantile(x[, j], seq_len(bins) / bins, type = 1L,
                                  names = FALSE))
    }
    list(b = findInterval(x[, j], u, left.open = TRUE) + 1L, cut = u,
         exact = ex)
  })
}

# Row-wise running sums of a matrix.
.pqrcs <- function(m) {
  for (k in seq_len(ncol(m))[-1L]) m[, k] <- m[, k - 1L] + m[, k]
  m
}

# The best split of each of K sets of rows on one column: tb a list (one
# per action) of K x B matrices of score sums by bin, cn the K x B
# counts. Returns the value (-Inf where no split leaves `mn` rows on
# both sides) and the bin of the cut.
.pqspl <- function(tb, cn, mn) {
  nb <- ncol(cn)
  cc <- .pqrcs(cn)
  l <- r <- matrix(-Inf, nrow(cn), nb)
  for (m in tb) {
    ca <- .pqrcs(m)
    l <- pmax(l, ca)
    r <- pmax(r, ca[, nb] - ca)
  }
  v <- l + r
  v[cc < mn | cc[, nb] - cc < mn | col(v) == nb] <- -Inf
  k <- max.col(v, ties.method = "first")
  list(v = v[cbind(seq_len(nrow(v)), k)], k = k)
}

# The K x B tables of score sums of one action and of counts, K the
# bins of column j (rows) and B those of column h.
.pqtab <- function(bj, bh, nj, nh, g) {
  key <- bj + nj * (bh - 1L)
  s <- rowsum(g, key)
  id <- as.integer(rownames(s))
  tb <- lapply(seq_len(ncol(g)), function(a) {
    m <- matrix(0, nj, nh)
    m[id] <- s[, a]
    m
  })
  list(tb = tb, cn = matrix(tabulate(key, nj * nh), nj, nh))
}

# The best tree of depth `dep` (1 or 2) on rows `i`: a nested list.
.pqgrow <- function(g, bn, i, dep, mn) {
  tot <- colSums(g[i, , drop = FALSE])
  best <- list(v = max(tot), leaf = TRUE, a = which.max(tot),
               n = length(i))
  if (dep < 1L || length(i) < 2L * mn) return(best)
  p <- length(bn)
  nb <- vapply(bn, function(z) length(z$cut), 0L)
  gi <- g[i, , drop = FALSE]
  top <- list(v = -Inf)
  for (j in seq_len(p)) {
    bj <- bn[[j]]$b[i]
    if (dep == 1L) {
      t1 <- .pqtab(rep(1L, length(i)), bj, 1L, nb[j], gi)
      s <- .pqspl(t1$tb, t1$cn, mn)
      if (s$v > top$v) top <- list(v = s$v, j = j, k = s$k)
      next
    }
    if (nb[j] < 2L) next
    # depth 2: every cut of column j, each side split once on any column
    kk <- seq_len(nb[j] - 1L)
    lo <- .pqside(FALSE, bj, bn, i, gi, nb, j, kk, mn)
    hi <- .pqside(TRUE, bj, bn, i, gi, nb, j, kk, mn)
    v <- pmax(lo$v, lo$leaf) + pmax(hi$v, hi$leaf)
    v[lo$n < mn | hi$n < mn] <- -Inf
    k <- which.max(v)
    if (v[k] > top$v) top <- list(v = v[k], j = j, k = k)
  }
  if (!is.finite(top$v) || top$v <= best$v) return(best)
  lf <- bn[[top$j]]$b[i] <= top$k
  a <- .pqgrow(g, bn, i[lf], dep - 1L, mn)
  b <- .pqgrow(g, bn, i[!lf], dep - 1L, mn)
  if (a$leaf && b$leaf && a$a == b$a) return(best)
  list(v = a$v + b$v, leaf = FALSE, j = top$j, k = top$k,
       cut = bn[[top$j]]$cut[top$k], n = length(i), lo = a, hi = b)
}

#' One side of each cut `kk` of column `j` in .pqgrow() (below the cut, or
#' above it when `up`): its rows `n`, its best leaf value `leaf` and its
#' best value `v` after one more split on any column.
#' @keywords internal
#' @noRd
.pqside <- function(up, bj, bn, i, gi, nb, j, kk, mn) {
  bs <- list(v = rep(-Inf, length(kk)))
  for (h in seq_along(bn)) {
    t2 <- .pqtab(bj, bn[[h]]$b[i], nb[j], nb[h], gi)
    cm <- function(m) {
      a <- apply(m, 2L, cumsum)
      if (up) a <- rep(a[nb[j], ], each = nb[j]) - a
      a[kk, , drop = FALSE]
    }
    cn <- cm(t2$cn)
    tb <- lapply(t2$tb, cm)
    if (h == 1L) {
      bs$n <- rowSums(cn)
      bs$leaf <- do.call(pmax, lapply(tb, rowSums))
    }
    s <- .pqspl(tb, cn, mn)
    w <- s$v > bs$v
    bs$v[w] <- s$v[w]
  }
  bs
}

# The nested tree as a table of nodes, children after their parent.
.pqflat <- function(t, nm) {
  e <- new.env()
  e$rows <- list()
  add <- function(nd) {
    id <- length(e$rows) + 1L
    e$rows[[id]] <- list(
      node = id, var = if (nd$leaf) NA_character_ else nm[nd$j],
      col = if (nd$leaf) NA_integer_ else nd$j,
      cut = if (nd$leaf) NA_real_ else nd$cut, left = NA_integer_,
      right = NA_integer_, action = if (nd$leaf) nd$a else NA_integer_,
      n = nd$n, total = nd$v)
    if (!nd$leaf) {
      e$rows[[id]]$left <- add(nd$lo)
      e$rows[[id]]$right <- add(nd$hi)
    }
    id
  }
  add(t)
  do.call(rbind, lapply(e$rows, as.data.frame, stringsAsFactors = FALSE))
}
