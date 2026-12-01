#' Causal forest with cross-fitted effects
#'
#' Estimates the conditional average treatment effect \eqn{\tau(x)}{
#' tau(x)} of a 0/1 treatment at every row, out of fold, with a variance
#' for each, by an honest causal forest grown on residualised outcomes
#' and treatments (the R-learner forest of generalized random forests,
#' Athey, Tibshirani and Wager 2019); or, given a matrix of doubly robust
#' scores, by an honest regression forest of the effect scores (the
#' doubly robust learner, Kennedy 2023). Every row's effect comes from
#' forests grown without the rows of its fold, so it can rank rows for
#' [cateq()], [ratetc()], [cstcrv()] and [catcal()]. Also returns the
#' average effect from AIPW scores, the scores and a variable importance.
#'
#' It is a compact implementation of the method, not a port of 'grf':
#' the effects agree with `grf::causal_forest()` in distribution, not
#' digit for digit (cut points at no more than 256 quantiles per column,
#' its own random numbers, no local linear correction, no tuning, no
#' clusters or sample weights, and an empty honest leaf is replaced by its
#' deepest ancestor holding estimation rows). It does not choose a policy
#' ([poltr()] does) and does not test calibration ([catcal()] does).
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1..n} are independent draws of
#' \eqn{(X_i, D_i, Y_i)}, \eqn{X_i \in \mathbb{R}^p}{X_i in R^p}, \eqn{D_i
#' \in \{0, 1\}}{D_i in {0, 1}}, \eqn{Y_i = Y_i(D_i)} (SUTVA). The
#' estimand is \deqn{\tau(x) = E[Y_i(1) - Y_i(0) \mid X_i = x].}{tau(x) =
#' E[Y_i(1) - Y_i(0) | X_i = x].} With \eqn{m(x) = E[Y_i \mid X_i = x]}{
#' m(x) = E[Y_i | X_i = x]} and \eqn{e(x) = P(D_i = 1 \mid X_i = x)}{e(x)
#' = P(D_i = 1 | X_i = x)}, unconfoundedness gives Robinson's form
#' \eqn{Y_i - m(X_i) = \tau(X_i)\{D_i - e(X_i)\} + \varepsilon_i}{Y_i -
#' m(X_i) = tau(X_i) (D_i - e(X_i)) + eps_i}, \eqn{E[\varepsilon_i \mid
#' X_i, D_i] = 0}{E[eps_i | X_i, D_i] = 0}.
#'
#' @section Cross-fitting and nuisances:
#' The rows are split by `fold` into \eqn{K \ge 2}{K >= 2} folds. For
#' fold \eqn{k} every forest is grown on the rows outside fold \eqn{k}
#' (the training rows \eqn{T_k}) and predicts at the rows of fold
#' \eqn{k}; the effect of row \eqn{i} therefore depends on no outcome of
#' its own fold. Unless `m` and `ps` are given, \eqn{\hat m}{m} and
#' \eqn{\hat e}{e} are random forests ([rfor()], `ntree` trees, `mtry`
#' columns, seed `seed + k`) of \eqn{Y} and of \eqn{D} on \eqn{X} over
#' \eqn{T_k}: out-of-bag predictions at the training rows, ordinary
#' predictions at fold \eqn{k}; \eqn{\hat e}{e} is clipped to \eqn{[t, 1
#' - t]}{[t, 1 - t]} with \eqn{t} = `trim`. Given `m` and `ps`, they are
#' used as they are at every row. The residuals are \eqn{\tilde Y_i = Y_i
#' - \hat m(X_i)}{Yt_i = Y_i - m(X_i)} and \eqn{\tilde D_i = D_i - \hat
#' e(X_i)}{Dt_i = D_i - e(X_i)}.
#'
#' @section Trees:
#' Each forest has \eqn{B} trees (`ntree`, rounded up to an even number)
#' in \eqn{B/2} little bags. A little bag is a draw without replacement
#' of \eqn{\lfloor N/2 \rfloor}{floor(N / 2)} of the \eqn{N} training
#' rows; each of its two trees takes \eqn{s = \max(2, \min(\lfloor N/2
#' \rfloor, \lfloor f N \rfloor))}{s = max(2, min(floor(N / 2), floor(f
#' N)))} of its rows (\eqn{f} = `frac`). With `hon = TRUE` the first
#' \eqn{\lceil s/2 \rceil}{ceiling(s / 2)} of them place the splits and
#' only the other \eqn{\lfloor s/2 \rfloor}{floor(s / 2)} (the estimation
#' rows) enter the leaves: no row both chooses a split and estimates an
#' effect in the same tree. With `hon = FALSE` all \eqn{s} rows do both.
#' Candidate cuts of a column are its distinct values among the
#' \eqn{N} rows, or, when there are more than 256, its type-1 sample
#' quantiles at \eqn{b/256}, \eqn{b = 1, \dots, 256}{b = 1..256}; a row
#' goes left when \eqn{x_{ij} \le c}{x_ij <= c}. At a node \eqn{P} with
#' \eqn{n_P} splitting rows, means \eqn{\bar D_P, \bar Y_P}{Dbar_P,
#' Ybar_P} of the residuals and \eqn{\hat\beta_P = \sum_P (\tilde D_i -
#' \bar D_P)(\tilde Y_i - \bar Y_P) / \sum_P (\tilde D_i - \bar
#' D_P)^2}{beta_P = sum_P (Dt_i - Dbar_P)(Yt_i - Ybar_P) / sum_P (Dt_i -
#' Dbar_P)^2}, the pseudo-outcomes are
#' \deqn{\rho_i = (\tilde D_i - \bar D_P)\{\tilde Y_i - \bar Y_P -
#'   (\tilde D_i - \bar D_P)\hat\beta_P\}}{rho_i = (Dt_i - Dbar_P) (Yt_i -
#'   Ybar_P - (Dt_i - Dbar_P) beta_P)}
#' (the influence of row \eqn{i} on \eqn{\hat\beta_P}{beta_P} up to a
#' factor common to the node), and among `mtry` columns drawn at random
#' the cut maximising
#' \deqn{\Delta(L, R) = \frac{(\sum_{i \in L} \rho_i)^2}{n_L} +
#'   \frac{(\sum_{i \in R} \rho_i)^2}{n_R}}{Delta(L, R) = (sum_L rho_i)^2
#'   / n_L + (sum_R rho_i)^2 / n_R}
#' is taken (the gradient criterion of Athey, Tibshirani and Wager 2019,
#' sect. 2.3), subject to each child holding at least \eqn{\lceil a\,
#' n_P \rceil}{ceiling(a n_P)} rows (\eqn{a} = `imb`, at least 1), at
#' least `minnode` rows, and at least `minnode` rows with \eqn{\tilde D_i
#' > \bar D_P}{Dt_i > Dbar_P} and `minnode` with \eqn{\tilde D_i \le \bar
#' D_P}{Dt_i <= Dbar_P}. A node with fewer than `2 * minnode` splitting
#' rows, no variation in \eqn{\tilde D}{Dt}, or no admissible cut with
#' \eqn{\Delta > 0}{Delta > 0} is a leaf. With a score matrix the forest
#' is grown on \eqn{\Gamma_i = \Gamma_{i1} - \Gamma_{i0}}{G_i = G_i1 -
#' G_i0} alone: \eqn{\rho_i = \Gamma_i - \bar\Gamma_P}{rho_i = G_i -
#' Gbar_P}, and only the counts constrain a cut.
#'
#' @section Estimate:
#' Let \eqn{L_b(x)} be the leaf of tree \eqn{b} that \eqn{x} falls in (or
#' its deepest ancestor holding estimation rows, when it holds none) and
#' \eqn{\bar u_b(x)}{ubar_b(x)} the mean over its estimation rows of
#' \eqn{u \in \{\tilde D, \tilde Y, \tilde D^2, \tilde D \tilde Y\}}{u in
#' (Dt, Yt, Dt^2, Dt Yt)}; with \eqn{\bar u(x) = B^{-1} \sum_b \bar
#' u_b(x)}{ubar(x) = mean_b ubar_b(x)} (the forest weights \eqn{\alpha_i(x)
#' = B^{-1} \sum_b 1\{i \in L_b(x)\} / |L_b(x)|}{alpha_i(x) = mean_b 1(i
#' in L_b(x)) / |L_b(x)|}),
#' \deqn{\hat\tau(x) = \frac{\overline{\tilde D \tilde Y}(x) - \bar{\tilde
#'   D}(x)\, \bar{\tilde Y}(x)}{\overline{\tilde D^2}(x) - \bar{\tilde
#'   D}(x)^2} = \frac{\sum_i \alpha_i(x) (\tilde D_i - \bar D_\alpha)
#'   (\tilde Y_i - \bar Y_\alpha)}{\sum_i \alpha_i(x) (\tilde D_i - \bar
#'   D_\alpha)^2},}{tau(x) = (mean(Dt Yt) - mean(Dt) mean(Yt)) /
#'   (mean(Dt^2) - mean(Dt)^2) = sum_i alpha_i(x) (Dt_i - Dbar_a) (Yt_i -
#'   Ybar_a) / sum_i alpha_i(x) (Dt_i - Dbar_a)^2,}
#' `NA` when the denominator is below \eqn{10^{-12}}{1e-12}. With scores,
#' \eqn{\hat\tau(x) = \sum_i \alpha_i(x) \Gamma_i}{tau(x) = sum_i
#' alpha_i(x) G_i}. A row of fold \eqn{k} takes its effect from the
#' forest of fold \eqn{k}; a row of `newx` takes the mean of the effects
#' and of the variances of the \eqn{K} fold forests.
#'
#' @section Variance and interval:
#' The bootstrap of little bags (Athey, Tibshirani and Wager 2019, sect.
#' 4; Sexton and Laake 2009). For tree \eqn{b} let \eqn{\psi_b = \{\bar
#' r_b - \bar{\tilde D}(x)\, \bar q_b\} / \{\overline{\tilde D^2}(x) -
#' \bar{\tilde D}(x)^2\}}{psi_b = (rbar_b - mean(Dt) qbar_b) /
#' (mean(Dt^2) - mean(Dt)^2)} with \eqn{\bar r_b, \bar q_b}{rbar_b,
#' qbar_b} the leaf means of \eqn{\tilde D_i(\tilde Y_i - \tilde D_i
#' \hat\tau - \hat\mu)}{Dt_i (Yt_i - Dt_i tau - mu)} and \eqn{\tilde Y_i -
#' \tilde D_i \hat\tau - \hat\mu}{Yt_i - Dt_i tau - mu}, \eqn{\hat\mu =
#' \bar{\tilde Y}(x) - \bar{\tilde D}(x) \hat\tau}{mu = mean(Yt) - mean(Dt)
#' tau} (with scores \eqn{\psi_b = \bar\Gamma_b - \hat\tau}{psi_b =
#' Gbar_b - tau}). Over the \eqn{G} little bags \eqn{g} whose two trees
#' both reach \eqn{x}, \eqn{\bar\psi_g}{psibar_g} the mean of their two
#' \eqn{\psi_b}{psi_b},
#' \deqn{V_B = G^{-1} \sum_g \bar\psi_g^2, \quad V_W = (2G)^{-1} \sum_b
#'   \psi_b^2 - V_B, \quad \hat V = V_B - V_W,}{V_B = mean_g psibar_g^2,
#'   V_W = mean_b psi_b^2 - V_B, V = V_B - V_W,}
#' and the reported variance is the posterior mean of \eqn{\hat V}{V}
#' under a flat prior on \eqn{[0, \infty)}{[0, Inf)} with a normal error
#' of standard deviation \eqn{s = \max(V_B, V_W) \sqrt{2/G}}{s = max(V_B,
#' V_W) sqrt(2 / G)}: \eqn{\hat V + s\, \phi(\hat V / s) / \Phi(\hat V /
#' s)}{V + s dnorm(V / s) / pnorm(V / s)} (the debiasing of 'grf'). It is
#' `NA` with fewer than two little bags. The nuisances are treated as
#' known. The interval is \eqn{\hat\tau \pm z_{1 - (1 - level)/2}
#' \sqrt{\widehat{var}}}{tau +- qnorm(1 - (1 - level) / 2) sqrt(var)};
#' its coverage is asymptotic and in practice below nominal where
#' \eqn{\tau}{tau} varies sharply (the forest's bias is not in the variance).
#'
#' @section Average effect and scores:
#' With nuisances, \eqn{\hat m_0 = \hat m - \hat e \hat\tau}{m0 = m - e
#' tau}, \eqn{\hat m_1 = \hat m + (1 - \hat e) \hat\tau}{m1 = m + (1 - e)
#' tau} (all out of fold) and the AIPW scores \eqn{\Gamma_{i1} = \hat
#' m_1 + D_i (Y_i - \hat m_1)/\hat e}{G_i1 = m1 + D_i (Y_i - m1) / e},
#' \eqn{\Gamma_{i0} = \hat m_0 + (1 - D_i)(Y_i - \hat m_0)/(1 - \hat
#' e)}{G_i0 = m0 + (1 - D_i) (Y_i - m0) / (1 - e)}; the average effect is
#' \eqn{n^{-1} \sum_i (\Gamma_{i1} - \Gamma_{i0})}{mean(G_i1 - G_i0)}
#' with standard error \eqn{sd(\Gamma_{i1} - \Gamma_{i0}) /
#' \sqrt{n}}{sd(G_i1 - G_i0) / sqrt(n)} and a normal interval. With
#' `score` the same is computed from the scores given.
#'
#' @section Algorithm:
#' For each fold \eqn{k}{k}: (1) the nuisance forests on \eqn{T_k}{T_k}
#' (seed `seed + k`) and the residuals; (2) the causal forest of the
#' section Trees on \eqn{T_k}{T_k} (seed `seed + 1000 + k`), each tree
#' grown greedily by the gradient criterion until no node can be split;
#' (3) the estimate and its variance at the rows of fold \eqn{k}{k}, as
#' above. Then the AIPW scores and the average effect over all rows. No
#' iterative fitting: each tree is a fixed number of greedy splits. Cost
#' about \eqn{O(K B\, \mathrm{mtry}\, N \log N)}{O(K B mtry N log N)}.
#'
#' @section Assumptions:
#' Unconfoundedness (\eqn{\{Y_i(0), Y_i(1)\}}{(Y_i(0), Y_i(1))}
#' independent of \eqn{D_i} given \eqn{X_i}), overlap (\eqn{e(x)} bounded
#' away from 0 and 1), and for the forest's consistency and normality the
#' conditions of Athey, Tibshirani and Wager (2019): honesty, subsamples
#' of size \eqn{s \to \infty}{s -> Inf} with \eqn{s/N \to 0}{s / N -> 0},
#' splits that keep a share of the rows on each side (`imb`) and
#' randomised columns. A forest grown with `hon = FALSE` has no such
#' guarantee and its variances are too small.
#'
#' @section Variable importance:
#' The split counts of every fold's forest at depths \eqn{k = 1, \dots,
#' 4}{k = 1..4}, as shares \eqn{f_{kj}} of the splits at depth \eqn{k},
#' weighted by \eqn{k^{-2}}: \eqn{\sum_k k^{-2} f_{kj} / \sum_k
#' k^{-2}}{sum_k k^-2 f_kj / sum_k k^-2} (as `grf::variable_importance()`
#' with its defaults). It describes the forest, not the importance of a
#' column for the effect.
#'
#' @param y The outcome, one finite number per row. Not needed with
#'   `score`.
#' @param d The treatment, 0 or 1 per row, both present. Not needed with
#'   `score`.
#' @param x The covariates: a numeric matrix or data frame of numeric
#'   columns, one row per observation. For `print()`, a result of
#'   `cfrst()`.
#' @param fold The fold of each row (numbers, or labels), at least two
#'   folds.
#' @param m `NULL` (random forests estimate both nuisances), or the
#'   predicted outcome \eqn{\hat m(X_i)}{m(X_i)} of
#'   each row (out of fold); with `ps`.
#' @param ps `NULL` (estimated with `m`), or the propensity of each row,
#'   above 0 and below 1; with `m`.
#' @param score `NULL` (the R-learner forest on `y` and `d`), or doubly
#'   robust scores: an n x 2 matrix
#'   (untreated, treated), a vector of effect scores, or the result of
#'   [dmlx()] with `arm = TRUE` (its `score`); `y`, `d`, `m` and
#'   `ps` are then not used.
#' @param newx `NULL` (no `new` in the result), or a matrix with the
#'   columns of `x`: effects there from the mean of the fold forests.
#' @param ntree Trees per forest, at least 2 (rounded up to even).
#'   Default `500`.
#' @param mtry Columns tried at each split; `NULL` is
#'   `min(ceiling(sqrt(p) + 20), p)`.
#' @param minnode The smallest number of rows of a child (and of rows
#'   on each side of the mean treatment residual in it). Default `5`.
#' @param frac The share \eqn{f} of the training rows in each tree, above
#'   0 and at most 0.5. Default `0.5`.
#' @param hon `TRUE` for honest trees. Default `TRUE`.
#' @param imb The smallest share of a node each child must hold, at
#'   least 0 and below 0.5. Default `0.05`.
#' @param trim The clipping of the forest propensities, at least 0 and
#'   below 0.5 (not applied to `ps`). Default `0.01`.
#' @param seed A whole number: the seeds of the nuisance forests are
#'   `seed + k` and of the causal forests `seed + 1000 + k`. The forests
#'   draw from their own generator: R's random state is not used. Default `1`.
#' @inheritParams ctrhon
#' @inheritParams qntreg
#' @return An object of class `cfrst`, a list: `tau`, `var`, `lo`, `hi`
#'   (the out-of-fold effect of each row, its variance and interval);
#'   `ate`, a one-row data frame (`term`, `est`, `se`, `lo`, `hi`);
#'   `score`, the n x 2 AIPW scores (`g0`, `g1`) or the scores given (a
#'   one-column matrix `g` for a vector); `pred`, the out-of-fold `m` and
#'   `ps` (`NULL` with `score`); `imp`, the variable importance, named by
#'   column; `fold`; `mthd`, `"rlearner"` or `"drlearner"`; `level`; and
#'   with `newx`, `new`, a data frame of `tau` and `var`.
#' @references
#'   Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
#'   forests. *The Annals of Statistics*, 47(2), 1148-1178.
#'   \doi{10.1214/18-AOS1709}
#'
#'   Nie, X. and Wager, S. (2021). Quasi-oracle estimation of
#'   heterogeneous treatment effects. *Biometrika*, 108(2), 299-319.
#'   \doi{10.1093/biomet/asaa076}
#'
#'   Kennedy, E. H. (2023). Towards optimal doubly robust estimation of
#'   heterogeneous causal effects. *Electronic Journal of Statistics*,
#'   17(2), 3008-3049. \doi{10.1214/23-EJS2157}
#'
#'   Wager, S. and Athey, S. (2018). Estimation and inference of
#'   heterogeneous treatment effects using random forests. *Journal of the
#'   American Statistical Association*, 113(523), 1228-1242.
#'   \doi{10.1080/01621459.2017.1319839}
#'
#'   Sexton, J. and Laake, P. (2009). Standard errors for bagged and
#'   random forest estimators. *Computational Statistics and Data
#'   Analysis*, 53(3), 801-811. \doi{10.1016/j.csda.2008.08.007}
#' @seealso [ulcate()] for other learners, [cateq()], [catcal()],
#'   [ratetc()], [blproj()] and [poltr()] on its scores, [rfor()].
#' @examples
#' set.seed(1)
#' n <- 400
#' x <- matrix(rnorm(n * 3), n)
#' d <- rbinom(n, 1, 0.5)
#' y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
#' f <- cfrst(y, d, x, fold = rep(1:2, length.out = n), ntree = 50,
#'            m = x[, 1] + 0.5 * (1 + x[, 2]), ps = 0.5)
#' f
#' cor(f$tau, 1 + x[, 2])
#' @export
cfrst <- function(y = NULL, d = NULL, x, fold, m = NULL, ps = NULL,
                  score = NULL, newx = NULL, ntree = 500, mtry = NULL,
                  minnode = 5, frac = 0.5, hon = TRUE, imb = 0.05,
                  trim = 0.01, seed = 1, level = 0.95) {
  fn <- "cfrst"
  lv <- .pqlv(level, fn)
  score <- .pqdml(fn, score)
  r0 <- .pqcfy(fn, y, d, score, m, ps)
  g <- r0$g
  y <- r0$y
  d <- r0$d
  n <- r0$n
  x <- .pqx(fn, x, n)
  storage.mode(x) <- "double"
  p <- ncol(x)
  a <- .pqcfa(fn, ntree, mtry, minnode, frac, hon, imb, trim, seed, p)
  fold <- .pqfold(fn, fold, n)
  nk <- max(fold)
  if (nk < 2L) .ckstop(fn, "`fold` must have at least two folds")
  if (n - max(tabulate(fold)) < 4L * a$minnode) {
    .ckstop(fn, "too few rows outside the largest fold to grow a forest")
  }
  r0 <- .pqcfm(fn, m, ps, newx, n, p)
  m <- r0$m
  ps <- r0$ps
  newx <- r0$newx
  tv <- matrix(NA_real_, n, 2L)
  pr <- matrix(NA_real_, n, 2L, dimnames = list(NULL, c("m", "ps")))
  cnt <- matrix(0, 4L, p)
  nw <- if (is.null(newx)) NULL else matrix(0, nrow(newx), 2L)
  for (k in seq_len(nk)) {
    te <- fold == k
    r <- .pqcf1(fn, y, d, x, !te, m, ps, a, k, g)
    tv[te, ] <- r$te
    if (is.null(g)) pr[te, ] <- cbind(r$m, r$ps)
    cnt <- cnt + matrix(r$fit$imp, 4L, p, byrow = TRUE)
    if (!is.null(nw)) nw <- nw + .pqcfp(fn, r$fit, newx) / nk
  }
  sc <- if (is.null(g)) NULL else if (is.matrix(score)) {
    .pqsc(fn, NULL, NULL, NULL, NULL, NULL, score)
  } else {
    cbind(g = g)
  }
  .pqcfo(y, d, tv, pr, nw, cnt, fold, colnames(x), sc, lv)
}

#' @rdname cfrst
#' @export
print.cfrst <- function(x, ...) {
  cat("cfrst: ", if (x[["mthd"]] == "rlearner") "causal" else
        "doubly robust regression", " forest, ", length(x[["tau"]]),
      " rows in ", max(x[["fold"]]), " folds\n", sep = "")
  cat("effects: ", paste(format(stats::quantile(x[["tau"]],
                                                c(0, 0.25, 0.5, 0.75, 1),
                                                na.rm = TRUE),
                                digits = 4), collapse = " "),
      " (min, quartiles, max)\n", sep = "")
  print(x[["ate"]], row.names = FALSE, digits = 4)
  invisible(x)
}

# The causal forest of the kernel (src/cfr.cpp) on residuals, or with
# dr = NULL the regression forest of the effect scores yr; and its
# effects and variances at new rows.
.pqcfr <- function(fn, x, yr, dr, par) {
  f <- .Call(C_clab_r_cfrfit, x, as.numeric(yr),
             if (is.null(dr)) NULL else as.numeric(dr), as.numeric(par))
  if (is.null(f)) .ckstop(fn, "the forest could not be grown on %d rows",
                          nrow(x))
  f
}

.pqcfp <- function(fn, f, x) {
  r <- .Call(C_clab_r_cfrprd, f, x)
  if (is.null(r)) {
    .ckstop(fn, "the stored forest does not match the columns of `newx`")
  }
  r
}

# Depth-weighted split frequencies, as the variable importance of 'grf':
# cnt a 4 x p matrix of split counts at depths 1 to 4.
.pqimp <- function(cnt) {
  fr <- cnt / pmax(1, rowSums(cnt))
  wt <- seq_len(nrow(cnt))^-2
  as.vector(crossprod(fr, wt)) / sum(wt)
}

# One fold of cfrst(): nuisances from forests on the training rows (out
# of bag there, predicted on the held-out rows), then the causal forest;
# with g (effect scores) the regression forest of g instead.
.pqcf1 <- function(fn, y, d, x, tr, m, ps, a, k, g) {
  te <- !tr
  xt <- x[tr, , drop = FALSE]
  par <- c(a$ntree, a$mtry, a$minnode, a$frac, a$hon, a$imb,
           a$seed + 1000 + k)
  if (!is.null(g)) {
    f <- .pqcfr(fn, xt, g[tr], NULL, par)
    return(list(fit = f, te = .pqcfp(fn, f, x[te, , drop = FALSE])))
  }
  if (is.null(m)) {
    nu <- function(v) {
      r <- rfor(xt, v[tr], newx = x[te, , drop = FALSE], ntree = a$ntree,
                mtry = a$mtry, seed = a$seed + k)
      ob <- r$oob
      ob[!is.finite(ob)] <- mean(v[tr])
      list(tr = ob, te = r$pred)
    }
    fm <- nu(y)
    fe <- nu(d)
    clp <- function(e) pmin(pmax(e, a$trim), 1 - a$trim)
    m <- numeric(length(y))
    ps <- m
    m[tr] <- fm$tr
    m[te] <- fm$te
    ps[tr] <- clp(fe$tr)
    ps[te] <- clp(fe$te)
  }
  f <- .pqcfr(fn, xt, y[tr] - m[tr], d[tr] - ps[tr], par)
  list(fit = f, te = .pqcfp(fn, f, x[te, , drop = FALSE]), m = m[te],
       ps = ps[te])
}

# The outcome and treatment of cfrst(), or its effect scores g.
.pqcfy <- function(fn, y, d, score, m, ps) {
  if (!is.null(score)) {
    if (!is.null(m) || !is.null(ps)) {
      .ckstop(fn, "give `score`, or `m` and `ps`, not both")
    }
    g <- .pqdf(fn, NULL, NULL, NULL, NULL, NULL, score)
    return(list(g = g, y = y, d = d, n = length(g)))
  }
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  n <- length(y)
  d <- .pqvec(d, "d", fn, n)
  if (!all(d %in% c(0, 1)) || length(unique(d)) < 2L) {
    .ckstop(fn, "`d` must be 0 or 1, with both present")
  }
  list(g = NULL, y = y, d = d, n = n)
}

# The given nuisances and new rows of cfrst(), checked.
.pqcfm <- function(fn, m, ps, newx, n, p) {
  if (is.null(m) != is.null(ps)) {
    .ckstop(fn, "give both `m` and `ps`, or neither")
  }
  if (!is.null(m)) {
    m <- .pqvec(m, "m", fn, n)
    ps <- .pqvec(ps, "ps", fn, n)
    if (any(ps <= 0 | ps >= 1)) {
      .ckstop(fn, "`ps` must be above 0 and below 1")
    }
  }
  if (!is.null(newx)) {
    newx <- .pqx(fn, newx, NA, "newx")
    storage.mode(newx) <- "double"
    if (ncol(newx) != p) {
      .ckstop(fn, "`newx` must have the %d columns of `x`", p)
    }
  }
  list(m = m, ps = ps, newx = newx)
}

# The checked forest settings of cfrst().
.pqcfa <- function(fn, ntree, mtry, minnode, frac, hon, imb, trim, seed,
                   p) {
  ntree <- .cknum(ntree, "ntree", fn, min = 2, whole = TRUE)
  if (is.null(mtry)) mtry <- min(ceiling(sqrt(p) + 20), p)
  mtry <- min(.cknum(mtry, "mtry", fn, min = 1, whole = TRUE), p)
  minnode <- .cknum(minnode, "minnode", fn, min = 1, whole = TRUE)
  frac <- .cknum(frac, "frac", fn, positive = TRUE)
  if (frac > 0.5) .ckstop(fn, "`frac` must be above 0 and at most 0.5")
  imb <- .cknum(imb, "imb", fn, min = 0)
  if (imb >= 0.5) .ckstop(fn, "`imb` must be at least 0 and below 0.5")
  trim <- .cknum(trim, "trim", fn, min = 0)
  if (trim >= 0.5) .ckstop(fn, "`trim` must be at least 0 and below 0.5")
  seed <- .cknum(seed, "seed", fn, min = 0, max = 2^31 - 2000,
                 whole = TRUE)
  list(ntree = ntree + ntree %% 2, mtry = mtry, minnode = minnode,
       frac = frac, hon = .ckflag(hon, "hon", fn) + 0, imb = imb,
       trim = trim, seed = seed)
}

# The result of cfrst() from the out-of-fold effects and nuisances, or
# with sc (scores given) from those.
.pqcfo <- function(y, d, tv, pr, nw, cnt, fold, nm, sc, lv) {
  tau <- tv[, 1L]
  if (is.null(sc)) {
    m <- pr[, "m"]
    e <- pr[, "ps"]
    m0 <- m - e * tau
    m1 <- m + (1 - e) * tau
    sc <- cbind(g0 = m0 + (1 - d) * (y - m0) / (1 - e),
                g1 = m1 + d * (y - m1) / e)
    mt <- "rlearner"
  } else {
    pr <- NULL
    mt <- "drlearner"
  }
  g <- if (ncol(sc) == 2L) sc[, 2L] - sc[, 1L] else sc[, 1L]
  n <- length(tau)
  q <- stats::qnorm(1 - (1 - lv) / 2)
  se <- sqrt(tv[, 2L])
  out <- list(tau = tau, var = tv[, 2L], lo = tau - q * se,
              hi = tau + q * se,
              ate = .pqci("ate", mean(g), stats::sd(g) / sqrt(n), lv)[, 1:5],
              score = sc, pred = pr, imp = stats::setNames(.pqimp(cnt), nm),
              fold = fold, mthd = mt, level = lv)
  if (!is.null(nw)) {
    out$new <- data.frame(tau = nw[, 1L], var = nw[, 2L])
  }
  structure(out, class = "cfrst")
}
