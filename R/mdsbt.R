# Scaling, stability: bootstrap confidence regions for an MDS solution
# and generalised Procrustes analysis (kernels in src/mdsbt.cpp).

#' Bootstrap confidence regions for an MDS solution
#'
#' The procedure of Jacoby and Armstrong (2014): the respondents (rows of
#' `V`) are resampled with replacement, the dissimilarities between the
#' stimuli (columns) are computed again from each resample, the MDS is
#' refitted, each replicate is brought onto the full-data configuration
#' by a Procrustean similarity transformation, and each stimulus gets a
#' confidence ellipsoid from the covariance of its replicates. `plot()`
#' draws the ellipses.
#'
#' @details
#' \strong{Notation.} \eqn{V} the \eqn{n \times k}{n by k} data
#' (respondents by stimuli, `NA` for missing), \eqn{\Delta}{Delta} the
#' \eqn{k \times k}{k by k} dissimilarities computed from it, \eqn{X} the
#' \eqn{k \times m}{k by m} full-data configuration, \eqn{q} = `nboot`.
#'
#' \strong{Dissimilarities.} Over the respondents rating both stimuli
#' \eqn{i, j} (\eqn{M_{ij}}{M_ij} of them): `"rms"` \eqn{\delta_{ij} =
#' (M_{ij}^{-1} \sum_r (v_{ri} - v_{rj})^2)^{1/2}}{delta_ij = sqrt(mean_r
#' (v_ri - v_rj)^2)}, `"abs"` the mean of \eqn{|v_{ri} - v_{rj}|}{|v_ri -
#' v_rj|}, `"cor"` \eqn{1 - r_{ij}}{1 - r_ij} (Pearson). The paper used
#' the line-of-sight dissimilarities of Rabinowitz (1976), which are not
#' done here; any of these is a pairwise aggregate of the respondents'
#' ratings, which is what the procedure needs.
#'
#' \strong{Procedure.} For \eqn{p = 1, \dots, q}{p = 1, ..., q}: draw
#' \eqn{n} rows with replacement (as `sample.int(n, n, TRUE)` after
#' `set.seed(seed)`), make \eqn{\Delta^*_p}{Delta*_p} and fit
#' \eqn{Y_p} with [cmdsf()], [smacf()] (started from \eqn{X}) or
#' [nmdsf()]. With \eqn{\tilde X}{X~}, \eqn{\tilde Y_p}{Y~_p} column-centred
#' and \eqn{\tilde X^\top \tilde Y_p = A \Phi C^\top}{X~'Y~_p = A Phi C'},
#' the rotation \eqn{T = C A^\top}{T = C A'} (reflections allowed), the
#' dilation \eqn{s = \mathrm{tr}(\tilde X^\top \tilde Y_p T) /
#' \mathrm{tr}(\tilde Y_p^\top \tilde Y_p)}{s = tr(X~'Y~_p T) / tr(Y~_p'Y~_p)}
#' and the translation onto the centroid of \eqn{X} give \eqn{Y^*_p = s
#' \tilde Y_p T + 1 \bar x^\top}{Y*_p = s Y~_p T + 1 xbar'} (Schonemann and
#' Carroll 1970; Jacoby and Armstrong 2014, p. 270). The rotation is the
#' least-squares orthogonal Procrustes solution of Schonemann (1966): his
#' problem (1.1)-(1.3), p. 1, with \eqn{A = \tilde Y_p}{A = Y~_p} and
#' \eqn{B = \tilde X}{B = X~}, has the solution \eqn{T = W V^\top}{T = W V'}
#' (1.17), p. 3, here \eqn{C A^\top}{C A'}; sufficiency in his section 2,
#' pp. 3-4.
#'
#' \strong{Regions.} For stimulus \eqn{i}, \eqn{S_i} the \eqn{m \times
#' m}{m by m} covariance of its \eqn{q} aligned replicates (divisor \eqn{q
#' - 1}); the region is \deqn{\{z : (z - x_i)^\top S_i^{-1} (z - x_i) \le
#' \chi^2_{m}(\mathrm{level})\}}{{z : (z - x_i)' S_i^-1 (z - x_i) <=
#' qchisq(level, m)}} centred on the full-data point \eqn{x_i} (`crit` the
#' quantile). `inside` is the share of the replicates in the region, a
#' check of the normal shape the ellipsoid assumes (near `level` when it
#' holds). `se` are the square roots of the diagonal of \eqn{S_i}.
#'
#' \strong{Assumptions.} Respondents independent and identically
#' distributed; the MDS of each replicate finds the same solution as the
#' full data up to a similarity transformation (a replicate that falls in
#' another local minimum widens the regions); the ellipsoid treats the
#' replicates as normal. The regions describe the sampling variability of
#' the relative positions, not of the axes. A singular \eqn{S_i} gives
#' `inside` `NA`. The number of replicates the paper used was 50.
#'
#' Reproduces the procedure of Jacoby and Armstrong (2014), section "A
#' Bootstrap Procedure" (pp. 270-271); their data (the 2004 ANES
#' thermometers) are not reproduced.
#'
#' @param V A numeric matrix, respondents by stimuli, `NA` for missing.
#' @param diss `"rms"` (the default), `"abs"` or `"cor"`.
#' @param method `"cmds"` ([cmdsf()], the default), `"smacof"` ([smacf()])
#'   or `"nmds"` ([nmdsf()]).
#' @inheritParams vecunf
#' @param nboot The bootstrap replicates (2 at least). Default 200.
#' @param level The confidence level of the regions. Default 0.95.
#' @param seed The seed of the resampling, as [set.seed()] takes it, and of
#'   the random start of the SMACOF fit to all the data. Default 42.
#' @param maxit,tol Passed to [smacf()] or [nmdsf()]: 300 and `1e-6` by default.
#' @return A list of class `mdsbt`: `est` (\eqn{X}), `reps` (the aligned
#'   replicates, `nboot` by stimuli by dimensions), `mean`, `se`, `cov`
#'   (dimensions by dimensions by stimuli), `crit`, `inside`, `D` (the
#'   full-data dissimilarities), `stress` (full data), `bstress` (per
#'   replicate), `level` and `nboot`.
#' @references Jacoby, W. G. and Armstrong, D. A., II (2014). Bootstrap
#'   confidence regions for multidimensional scaling solutions. *American
#'   Journal of Political Science*, 58(1), 264-278.
#'   \doi{10.1111/ajps.12056}
#'
#'   \enc{Schönemann}{Schonemann}, P. H. (1966). A generalized solution of
#'   the orthogonal Procrustes problem. *Psychometrika*, 31(1), 1-10.
#'   \doi{10.1007/BF02289451}
#'
#'   \enc{Schönemann}{Schonemann}, P. H. and Carroll, R. M. (1970).
#'   Fitting one matrix to another under choice of a central dilation and
#'   a rigid motion. *Psychometrika*, 35(2), 245-255.
#'   \doi{10.1007/BF02291266}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' V <- matrix(rnorm(300, rep(c(0, 1, 3, 4, 6), each = 60)), 60)
#' b <- mdsbt(V, nboot = 30)
#' b$se
#' plot(b)
#' @seealso [scboot()] for one-dimensional positions; [procrs()].
#' @family scaling
#' @export
mdsbt <- function(V, diss = "rms", method = "cmds", ndim = 2, nboot = 200,
                  level = 0.95, seed = 42, maxit = 300, tol = 1e-6) {
  .sv("mdsbt", list(V = V, diss = diss, method = method, ndim = ndim,
                    nboot = nboot, level = level, seed = seed,
                    maxit = maxit, tol = tol))
}

#' Generalised Procrustes analysis
#'
#' Fits \eqn{K} configurations of the same \eqn{n} points (one MDS per
#' respondent, per year, per city) to each other by rotations and
#' reflections, dilations and translations, so that each is as close as
#' possible to the others; the centroid is their common configuration
#' (Borg and Groenen 2005, section 21.3).
#'
#' @details
#' \strong{Estimator.} With \eqn{\hat X_k = s_k X_k T_k + 1 t_k^\top}{Xh_k =
#' s_k X_k T_k + 1 t_k'}, \eqn{T_k^\top T_k = I}{T_k'T_k = I}, minimise
#' \deqn{\mathrm{GPA} = \sum_{k<l} \lVert \hat X_k - \hat X_l \rVert^2 = K
#' \sum_k \lVert \hat X_k - Z \rVert^2, \quad Z = K^{-1} \sum_k \hat
#' X_k,}{GPA = sum_(k<l) ||Xh_k - Xh_l||^2 = K sum_k ||Xh_k - Z||^2, Z =
#' mean of the Xh_k,} (eqs. 21.1, 21.6) subject to \eqn{\sum_k s_k^2
#' \lVert X_k \rVert^2 = \sum_k \lVert X_k \rVert^2}{sum_k s_k^2 ||X_k||^2 =
#' sum_k ||X_k||^2} (Commandeur 1991), the norms of the centred configurations.
#'
#' \strong{Algorithm.} Each configuration is centred (the translations,
#' Gower 1975). A sweep rotates each \eqn{X_k} in turn onto the mean
#' \eqn{Y} of the others: \eqn{X_k^\top Y = U \Phi W^\top}{X_k'Y = U Phi
#' W'}, \eqn{T_k = U W^\top}{T_k = U W'}; then, with `scale`, \eqn{s_k =
#' (\sum_l a_l / a_k)^{1/2} q_k}{s_k = sqrt(sum_l a_l / a_k) q_k},
#' \eqn{a_k = \lVert X_k \rVert^2}{a_k = ||X_k||^2} and \eqn{q} the leading
#' eigenvector of \eqn{r_{kl} = \mathrm{tr}(X_k T_k)^\top (X_l T_l) /
#' \sqrt{a_k a_l}}{r_kl = tr (X_k T_k)'(X_l T_l) / sqrt(a_k a_l)} (Ten
#' Berge 1977; this normalised matrix is what makes the formula exact, the
#' book's text states it with \eqn{\mathrm{tr}\,X_k^\top X_l}{tr X_k'X_l}).
#' Neither step increases the loss; sweeps stop when it falls by less
#' than a relative `tol`. The solution is unique only up to one common
#' rotation of all \eqn{\hat X_k}{Xh_k}.
#'
#' Individual-differences (dimension-weighting) and PINDIS models (Borg
#' and Groenen 2005, sections 21.4-21.7) are not done; see [indscl()].
#'
#' @param X A list of \eqn{K \ge 2}{K >= 2} numeric matrices of one size
#'   (points by dimensions, the rows the same points), or an \eqn{n \times m
#'   \times K}{n by m by K} array.
#' @param maxit The most sweeps, for `gproc()`. Default 100.
#' @param tol The convergence tolerance on the relative fall of the loss.
#'   Default `1e-10`.
#' @param scale `TRUE` (the default) to fit the dilations, `FALSE` for
#'   rigid motions only.
#' @return A list of class `gproc`: `fitted` (\eqn{n \times m \times K}{n by
#'   m by K}), `centroid` (\eqn{Z}), `scale` (\eqn{s_k}), `rotation` (\eqn{m
#'   \times m \times K}{m by m by K}), `gpa` (eq. 21.1), `rss` (\eqn{\sum_k
#'   \lVert \hat X_k - Z \rVert^2}{sum_k ||Xh_k - Z||^2}), `rssk` (per
#'   configuration), `iter` and `conv`.
#' @references Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling: Theory and Applications*, 2nd ed. Springer,
#'   section 21.3, pp. 454-457. \doi{10.1007/0-387-28981-X}
#'
#'   Gower, J. C. (1975). Generalized Procrustes analysis.
#'   *Psychometrika*, 40(1), 33-51. \doi{10.1007/BF02291478}
#'
#'   Ten Berge, J. M. F. (1977). Orthogonal Procrustes rotation for two or
#'   more matrices. *Psychometrika*, 42(2), 267-276.
#'   \doi{10.1007/BF02294053}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' Z <- matrix(rnorm(20), 10)
#' r <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
#' X <- lapply(1:3, function(k) {
#'   2 * k * Z %*% r(k) + k + matrix(rnorm(20, sd = 0.05), 10)
#' })
#' g <- gproc(X)
#' g$scale
#' plot(g)
#' @seealso [procrs()] for one configuration onto a target.
#' @family scaling
#' @export
gproc <- function(X, maxit = 100, tol = 1e-10, scale = TRUE) {
  if (is.array(X) && length(dim(X)) == 3L) {
    X <- lapply(seq_len(dim(X)[3L]), function(k) X[, , k])
  }
  .sv("gproc", list(X = X, maxit = maxit, tol = tol, scale = scale))
}
