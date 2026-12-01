#' Honest causal tree
#'
#' Grows a regression tree of the doubly robust effect scores
#' \eqn{\Gamma_i}{G_i} on covariates with the honest criterion of Athey
#' and Imbens (2016) on one part of the rows (the training rows), and
#' estimates the average effect in each leaf, with a standard error and
#' interval, from the other part (the estimation rows) only. No row both
#' places a split and estimates a leaf's effect, so the leaf estimates
#' and their intervals are valid conditional on the tree.
#'
#' The scores come from the nuisances (`m1`, `m0`, `ps`), cross-fitted
#' elsewhere (the `pred` of [dmlx()] or [cfrst()]), or are given. In a
#' trial with known probability \eqn{p} of treatment, `m1 = 0`, `m0 = 0`,
#' `ps = p` gives the transformed outcome \eqn{Y_i (D_i - p) / \{p (1 -
#' p)\}}{Y_i (D_i - p) / (p (1 - p))} of Athey and Imbens (2016, sect.
#' 3.4). The tree is not pruned by cross-validation as in Athey and
#' Imbens (2016): only `depth`, `minnode` and the variance term of the
#' criterion limit it, and on data without heterogeneity the greedy
#' search still splits (the largest of many cut gains exceeds the
#' variance charge); the honest estimates stay valid, the leaves then
#' showing similar effects. The splits are greedy, one at a time; it is
#' one tree, so its splits are unstable across samples ([cfrst()]
#' averages many). It does not use the
#' within-leaf treated and control variances of the "CT" criterion of
#' 'causalTree': the criterion is that of an honest regression tree on
#' the scores.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1..n} carry covariates \eqn{X_i \in
#' \mathbb{R}^p}{X_i in R^p} and an effect score \eqn{\Gamma_i =
#' \Gamma_{i1} - \Gamma_{i0}}{G_i = G_i1 - G_i0} with \eqn{E[\Gamma_i
#' \mid X_i] = \tau(X_i)}{E[G_i | X_i] = tau(X_i)}, the conditional
#' average treatment effect, when the nuisances are right (the scores of
#' [polval()]: unconfoundedness and overlap). A tree \eqn{\Pi}{Pi} is a
#' partition of the covariate space into leaves \eqn{\ell}{l}; its
#' estimand in leaf \eqn{\ell}{l} is \eqn{\tau_\ell = E[\Gamma_i \mid X_i
#' \in \ell]}{tau_l = E[G_i | X_i in l]}, the average effect there. The
#' rows are split into training rows \eqn{S^{tr}}{S_tr}
#' (\eqn{N^{tr}}{N_tr} of them; `split`, or a random share `frac`) and
#' estimation rows \eqn{S^{est}}{S_est} (\eqn{N^{est}}{N_est}).
#'
#' @section Criterion and algorithm:
#' For a partition \eqn{\Pi}{Pi} with, over the training rows of leaf
#' \eqn{\ell}{l}, \eqn{n_\ell}{n_l} rows, mean \eqn{\bar\Gamma_\ell}{
#' Gbar_l} and variance \eqn{S^2_\ell}{S2_l} (divisor \eqn{n_\ell -
#' 1}{n_l - 1}), the honest criterion of Athey and Imbens (2016) is
#' \deqn{Q(\Pi) = -\widehat{\mathrm{EMSE}}(\Pi) = \frac{1}{N^{tr}}
#'   \sum_\ell n_\ell \bar\Gamma_\ell^2 - \left(\frac{1}{N^{tr}} +
#'   \frac{1}{N^{est}}\right) \sum_\ell S^2_\ell,}{Q(Pi) = -EMSE(Pi) =
#'   sum_l n_l Gbar_l^2 / N_tr - (1 / N_tr + 1 / N_est) sum_l S2_l,}
#' an estimate, unbiased up to a term that does not depend on
#' \eqn{\Pi}{Pi}, of minus the expected squared
#' error of the honest leaf means as estimates of \eqn{\tau(X_i)}{
#' tau(X_i)}: the first term rewards leaves whose means differ, the
#' second charges the variance of estimating each leaf on the estimation
#' rows. Starting from one leaf, each leaf at depth below `depth` is
#' split at the cut \eqn{x_{\cdot j} \le c}{x_j <= c} (\eqn{c} a value of
#' column \eqn{j} among the leaf's training rows, below its largest)
#' that most increases \eqn{Q}, among cuts leaving at least `minnode`
#' training rows on each side; it is split only when the increase is
#' positive. Ties go to the first column and the smallest cut. The
#' estimation rows play no part. The cost is \eqn{O(p\, n \log n)}{O(p n
#' log n)} per level.
#'
#' @section Estimates, variance and intervals:
#' In leaf \eqn{\ell}{l} with \eqn{m_\ell}{m_l} estimation rows,
#' \deqn{\hat\tau_\ell = \frac{1}{m_\ell} \sum_{i \in S^{est}, X_i \in
#'   \ell} \Gamma_i, \quad \widehat{se}_\ell = \frac{s_\ell}{
#'   \sqrt{m_\ell}},}{tau_l = mean of G_i over the estimation rows in l,
#'   se_l = s_l / sqrt(m_l),}
#' \eqn{s_\ell}{s_l} their standard deviation (divisor \eqn{m_\ell -
#' 1}{m_l - 1}), and the interval \eqn{\hat\tau_\ell \pm z_{1 - (1 -
#' level)/2} \widehat{se}_\ell}{tau_l +- qnorm(1 - (1 - level) / 2)
#' se_l}. Conditional on the training rows the tree is fixed, so with
#' independent rows the estimate is unbiased for the leaf mean of the
#' scores and the interval is asymptotically valid; the scores'
#' nuisances are treated as known (cross-fitted, they add a term of
#' smaller order). A leaf with no estimation row has `NA`, with one an
#' `NA` standard error. The intervals are not adjusted for the number of leaves.
#'
#' @section Assumptions:
#' The scores have conditional mean \eqn{\tau(X_i)}{tau(X_i)}
#' (unconfoundedness, overlap, nuisances fitted without the rows'
#' outcomes), the rows are independent, and the split between training
#' and estimation rows is random. The leaf estimands are defined by the
#' fitted tree: they are averages over leaves chosen by the data, not
#' effects of the covariates that define them.
#'
#' @param x The covariates: a numeric matrix or data frame of numeric
#'   columns, one row per observation. For `print()`, a result of
#'   `ctrhon()`.
#' @param y The outcome; not needed with `score`.
#' @param d The treatment, 0 or 1; not needed with `score`.
#' @param m1 `NULL` (only with `score`), or the predicted outcome of
#'   each row if treated.
#' @param m0 `NULL` (only with `score`), or the predicted outcome of each
#'   row if untreated.
#' @param ps `NULL` (only with `score`), or the probability of treatment
#'   of each row (one number for a trial), above 0 and below 1.
#' @param score `NULL` (scores from `y`, `d`, `m1`, `m0` and `ps`), or
#'   the doubly robust scores: an n x 2 matrix
#'   (untreated, treated), a vector of effect scores, or the result of
#'   [dmlx()] with `arm = TRUE` (its `score`).
#' @param split `NULL` (a random share `frac`), or `TRUE` for each
#'   training row and `FALSE` for each estimation row.
#' @param frac Without `split`, the share of rows drawn at random for
#'   training, above 0 and below 1. Default `0.5`.
#' @param depth The largest depth, a whole number from 0 (one leaf).
#'   Default `3`.
#' @param minnode The fewest training rows of a leaf, at least 2.
#'   Default `10`.
#' @param seed The seed of the draw of the training rows; R's random
#'   state is restored afterwards. Default `1`.
#' @inheritParams qntreg
#' @return An object of class `ctrhon`, a list: `tree`, a data frame of
#'   nodes (children after their parent) with `node`, `var`, `col`,
#'   `cut` (a row goes `left` when its value is at most `cut`), `left`,
#'   `right`, `n` (training rows), `gain` (the increase of \eqn{Q} by
#'   the split), `nest` (estimation rows), and for leaves `est`, `se`,
#'   `lo`, `hi`; `tau`, the estimate of each row's leaf; `leaf`, the
#'   leaf of each row; `split`, the training rows; `crit`, \eqn{Q} of
#'   the tree; `names`; `level`; `mdl`, the tree in the portable form of
#'   [lrprd()] (which forecasts from it here and outside R).
#'   `predict()` gives the estimated effect
#'   of the leaf of each row of `newx`.
#' @references
#'   Athey, S. and Imbens, G. (2016). Recursive partitioning for
#'   heterogeneous causal effects. *Proceedings of the National Academy of
#'   Sciences*, 113(27), 7353-7360. \doi{10.1073/pnas.1510489113}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [cfrst()] for a forest, [poltr()] for a tree of actions,
#'   [cateq()] for effects by ranked prediction, [dmlx()] for nuisances.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 2000
#' x <- matrix(runif(n * 3), n)
#' d <- rbinom(n, 1, 0.5)
#' y <- x[, 1] + d * (x[, 2] > 0.5) + rnorm(n, sd = 0.5)
#' f <- ctrhon(x, y, d, m1 = 0, m0 = 0, ps = 0.5, depth = 2,
#'             minnode = 50)
#' f
#' @export
ctrhon <- function(x, y = NULL, d = NULL, m1 = NULL, m0 = NULL, ps = NULL,
                   score = NULL, split = NULL, frac = 0.5, depth = 3,
                   minnode = 10, seed = 1, level = 0.95) {
  fn <- "ctrhon"
  lv <- .pqlv(level, fn)
  depth <- .cknum(depth, "depth", fn, min = 0, whole = TRUE)
  mn <- .cknum(minnode, "minnode", fn, min = 2, whole = TRUE)
  g <- .pqdf(fn, y, d, m1, m0, ps, score)
  n <- length(g)
  x <- .pqx(fn, x, n)
  tr <- .pqhtr(fn, split, frac, seed, n)
  nt <- sum(tr)
  ne <- n - nt
  if (nt < 2L * mn || ne < 1L) {
    .ckstop(fn, "%d training and %d estimation rows: at least %d %s",
            nt, ne, 2L * mn, "training rows and one estimation row needed")
  }
  t <- .pqhgrow(g, x, which(tr), depth, mn, 1 / nt + 1 / ne, nt)
  lf <- .pqhleaf(t, x)
  t$var <- colnames(x)[t$col]
  t <- t[c("node", "var", "col", "cut", "left", "right", "n", "gain")]
  le <- factor(lf[!tr], seq_len(nrow(t)))
  ge <- g[!tr]
  t$nest <- tabulate(le, nrow(t))
  est <- as.vector(tapply(ge, le, mean))
  se <- sqrt(as.vector(tapply(ge, le, stats::var)) / t$nest)
  ci <- .pqci(t$node, est, se, lv)
  isl <- is.na(t$col)
  t[c("est", "se", "lo", "hi")] <- NA_real_
  t[isl, c("est", "se", "lo", "hi")] <- ci[isl, c("est", "se", "lo", "hi")]
  gt <- g[tr]
  lt <- lf[tr]
  mt <- tapply(gt, lt, mean)
  vt <- tapply(gt, lt, stats::var)
  crit <- sum(table(lt) * mt^2) / nt - (1 / nt + 1 / ne) * sum(vt)
  structure(list(tree = t, tau = t$est[lf], leaf = lf, split = tr,
                 crit = crit, names = colnames(x), level = lv,
                 mdl = .lrpqm("ctrhon", t, colnames(x),
                              ifelse(isl, t$est, 0))),
            class = "ctrhon")
}

#' @rdname ctrhon
#' @param object A result of `ctrhon()`.
#' @param newx A matrix or data frame with the columns of the fit.
#' @param ... Not used here.
#' @export
predict.ctrhon <- function(object, newx, ...) {
  x <- .pqx("ctrhon", newx, NA, "newx")
  if (ncol(x) != length(object[["names"]])) {
    .ckstop("ctrhon", "`newx` must have the %d columns of the fit",
            length(object[["names"]]))
  }
  t <- object[["tree"]]
  t$est[.pqhleaf(t, x)]
}

#' @rdname ctrhon
#' @export
print.ctrhon <- function(x, ...) {
  t <- x[["tree"]]
  cat("ctrhon: honest causal tree, ", sum(x[["split"]]), " training and ",
      sum(!x[["split"]]), " estimation rows, ", sum(is.na(t$col)),
      " leaves\n", sep = "")
  show <- function(id, ind) {
    if (is.na(t$col[id])) {
      cat(ind, "effect ", format(t$est[id], digits = 4), " (se ",
          format(t$se[id], digits = 3), ", ", t$nest[id],
          " estimation rows)\n", sep = "")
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

# The best split of the training rows i of a node by the honest
# criterion: g the effect scores, x the covariates, mn the least rows of
# a child, cc the variance weight 1 / N_tr + 1 / N_est, nt N_tr. Returns
# the gain over the node as a leaf (-Inf when no cut is admissible), the
# column and the cut.
.pqhsp <- function(g, x, i, mn, cc, nt) {
  gi <- g[i] - mean(g[i])
  n <- length(i)
  sp <- sum(gi^2) / (n - 1)
  par <- sum(gi)^2 / n / nt - cc * sp
  best <- list(v = -Inf, j = NA_integer_, cut = NA_real_)
  if (n < 2L * mn) return(best)
  k <- seq_len(n - 1L)
  for (j in seq_len(ncol(x))) {
    o <- order(x[i, j])
    xs <- x[i[o], j]
    gs <- gi[o]
    s1 <- cumsum(gs)[k]
    s2 <- cumsum(gs^2)[k]
    t1 <- sum(gs) - s1
    t2 <- sum(gs^2) - s2
    nr <- n - k
    ok <- k >= mn & nr >= mn & xs[k] < xs[k + 1L]
    if (!any(ok)) next
    v <- (s1^2 / k + t1^2 / nr) / nt -
      cc * ((s2 - s1^2 / k) / (k - 1) + (t2 - t1^2 / nr) / (nr - 1))
    v[!ok] <- -Inf
    b <- which.max(v)
    if (v[b] - par > best$v) {
      best <- list(v = v[b] - par, j = j, cut = xs[b])
    }
  }
  best
}

# The tree as a data frame of nodes, children after their parent, grown
# on the training rows i to depth dep.
.pqhgrow <- function(g, x, i, dep, mn, cc, nt) {
  e <- new.env()
  e$t <- list()
  add <- function(i, dep) {
    id <- length(e$t) + 1L
    s <- if (dep > 0L) .pqhsp(g, x, i, mn, cc, nt) else list(v = -Inf)
    e$t[[id]] <- list(node = id, col = NA_integer_, cut = NA_real_,
                      left = NA_integer_, right = NA_integer_,
                      n = length(i), gain = NA_real_)
    if (s$v > 0) {
      lf <- x[i, s$j] <= s$cut
      e$t[[id]][c("col", "cut", "gain")] <- list(s$j, s$cut, s$v)
      e$t[[id]]$left <- add(i[lf], dep - 1L)
      e$t[[id]]$right <- add(i[!lf], dep - 1L)
    }
    id
  }
  add(i, dep)
  do.call(rbind, lapply(e$t, as.data.frame))
}

# The node each row of x reaches in the tree t.
.pqhleaf <- function(t, x) {
  nd <- rep(1L, nrow(x))
  repeat {
    sp <- !is.na(t$col[nd])
    if (!any(sp)) break
    i <- which(sp)
    lf <- x[cbind(i, t$col[nd[i]])] <= t$cut[nd[i]]
    nd[i] <- ifelse(lf, t$left[nd[i]], t$right[nd[i]])
  }
  nd
}

# The training rows: a logical vector given, or a random share frac.
.pqhtr <- function(fn, split, frac, seed, n) {
  if (!is.null(split)) {
    if (!is.logical(split) || length(split) != n || anyNA(split)) {
      .ckstop(fn, "`split` must be TRUE or FALSE for each of the %d rows",
              n)
    }
    return(split)
  }
  frac <- .cknum(frac, "frac", fn, positive = TRUE)
  if (frac >= 1) .ckstop(fn, "`frac` must be above 0 and below 1")
  seed <- .ckseed(seed, "seed", fn)
  k <- round(frac * n)
  .clseed(seed, seq_len(n) %in% sample.int(n, k))
}
