# Scaling and ideal points: thin wrappers over the kernels of src/svt.cpp
# (src/svk.h). Each passes its arguments to the kernel table in
# src/svla.cpp, whose defaults the wrappers repeat, and classes the result.

#' Vote agreement between legislators
#'
#' The share of the roll calls on which each pair of legislators (judges,
#' council members) voted the same way, over the roll calls both took
#' part in (Armstrong et al. 2021, section 3.2.2): the similarity matrix
#' that metric scaling of a chamber starts from.
#'
#' With \eqn{M_{ij}} the votes cast by both \eqn{i} and \eqn{j},
#' \deqn{a_{ij} = \frac{1}{|M_{ij}|} \sum_{k \in M_{ij}} 1(x_{ik} =
#'   x_{jk}),}{a_ij = (number of k in M_ij with x_ik = x_jk) / |M_ij|,}
#' and `mean` averages \eqn{a_{ij}} over the pairs \eqn{i < j} with a vote
#' in common. High agreement between two judges says they decided alike on
#' these cases, not why.
#'
#' @param x A legislator-by-vote matrix of votes (any coding; equal
#'   values agree), `NA` for an absence. A vector is one vote.
#' @return A list of class `votagr`: `agree` (legislators by legislators,
#'   1 on the diagonal, `NA` for a pair with no vote in common), `mean`
#'   (the mean agreement over the pairs), `n` and `m` (legislators and
#'   votes).
#' @references Armstrong, D. A., Bakker, R., Carroll, R., Hare, C.,
#'   Poole, K. T. and Rosenthal, H. (2021). *Analyzing Spatial Models of
#'   Choice and Judgment*, 2nd ed. Chapman & Hall/CRC.
#'   \doi{10.1201/9781315197609}
#' @examples
#' # five judges on eight simulated cases
#' set.seed(1)
#' v <- matrix(rbinom(40, 1, 0.5), 5, 8)
#' v[2, 3] <- NA
#' votagr(v)$agree
#' @family scaling
#' @export
votagr <- function(x) .sv("votagr", list(x = x))

#' Aldrich-McKelvey scaling
#'
#' Recovers the positions of stimuli (parties, candidates, courts) on one
#' scale from respondents' placements of them, each respondent allowed
#' an own shift and stretch of the scale: \eqn{z_{ij} = a_i + b_i \hat
#' z_j + \epsilon_{ij}}{z_ij = a_i + b_i zhat_j + epsilon_ij}. The positions are
#' the least-squares solution of Aldrich and McKelvey (1977): with \eqn{X_i =
#' [1, z_i]} and \eqn{P_i} the projection onto its columns, \eqn{\hat z} is the
#' eigenvector of \eqn{\sum_i (I - P_i)} with the smallest eigenvalue orthogonal
#' to the constant. Respondents with a missing placement, or who place every
#' stimulus at the same point, are left out of that sum. The positions
#' are standardised to mean 0 and standard deviation 1, the first
#' stimulus on the left. The respondent intercepts and slopes are each
#' respondent's least-squares regression of the placements on those
#' positions (defined with two placements or more; a slope of zero is
#' set to 1e-10).
#'
#' @param Z A respondent-by-stimulus matrix of placements, `NA` for a
#'   missing one.
#' @return A list of class `amscal`: `zhat` (stimulus positions),
#'   `alpha` and `beta` (each respondent's intercept and slope) and
#'   `weights` (\eqn{|b_i|} scaled to sum to the number of respondents).
#' @references Aldrich, J. H. and McKelvey, R. D. (1977). A method of
#'   scaling with applications to the 1968 and 1972 presidential
#'   elections. *American Political Science Review*, 71(1), 111-130.
#'   \doi{10.2307/1956957}
#'
#'   Poole, K. T. (1998). Recovering a basic space from a set of issue
#'   scales. *American Journal of Political Science*, 42(3), 954-993.
#'   \doi{10.2307/2991737}
#' @examples
#' # 40 simulated respondents place five stimuli on a 1-7 scale
#' set.seed(1)
#' truth <- c(-1.2, -0.4, 0.1, 0.9, 1.5)
#' Z <- t(vapply(1:40, function(i) {
#'   4 + rnorm(1, 0, 0.3) + runif(1, 0.6, 1.4) * truth + rnorm(5, 0, 0.3)
#' }, numeric(5)))
#' round(amscal(Z)$zhat, 2)
#' round((truth - mean(truth)) / sd(truth), 2)
#' @family scaling
#' @export
amscal <- function(Z) .sv("amscal", list(Z = Z))

#' Basic Space (blackbox) scaling
#'
#' Recovers respondents' positions from a respondent-by-issue matrix of
#' responses by the decomposition of Poole (1998), \eqn{X_0 = \Psi W' +
#' J_n c' + E_0} over the observed cells. Each dimension starts from the
#' sign-corrected respondent means (column polarities from the pairwise
#' correlations) and is refined by four alternating least-squares sweeps
#' on the residuals of the earlier dimensions; up to five joint sweeps
#' follow, stopping once the two half-step error sums of squares differ
#' by less than 0.01; the fitted \eqn{\Psi W'} is then re-expressed by
#' its singular value decomposition, \eqn{\Psi = U D^{1/2}}, \eqn{W = V
#' D^{1/2}}. Respondents with fewer than `minscale` responses are not
#' scaled. The sign of each dimension is arbitrary.
#'
#' @param X A respondent-by-issue matrix of responses, `NA` for missing.
#' @param ndim The number of dimensions (at most one fewer than the
#'   issues and than the scaled respondents).
#' @param minscale The fewest responses a respondent needs to be scaled
#'   (capped at the number of issues).
#' @return A list of class `bbscal`: `ideal` (respondents by dimensions,
#'   `NA` rows for those not scaled), `weights` (issues by dimensions),
#'   `eigen` and `singular` (of the fitted \eqn{\Psi W'}), `fit`
#'   (\eqn{1 - SSE/SS}, SS about the grand mean of the observed cells), `cmeans`
#'   (the issue intercepts \eqn{c}) and `ndim`.
#' @references Poole, K. T. (1998). Recovering a basic space from a set of
#'   issue scales. *American Journal of Political Science*, 42(3),
#'   954-993. \doi{10.2307/2991737}
#' @examples
#' # 30 simulated respondents on eight issues, ten answers missing
#' set.seed(1)
#' X <- matrix(rnorm(60), 30, 2) %*% matrix(rnorm(16), 2, 8) +
#'   matrix(rnorm(240, 0, 0.3), 30, 8)
#' X[sample(240, 10)] <- NA
#' bbscal(X, ndim = 2)$fit
#' @family scaling
#' @export
bbscal <- function(X, ndim = 2, minscale = 8) {
  .sv("bbscal", list(X = X, ndim = ndim, minscale = minscale))
}

#' Optimal Classification scaling
#'
#' Nonparametric ideal points from binary votes in the spirit of Poole
#' (2000): each vote's cutting direction is the unit-length difference of
#' the mean positions of its yea and nay voters, each legislator moves to
#' the mean of the directions of the sides taken, for `maxit` sweeps
#' from each of `nstart` random starts; the start with the fewest
#' classification errors is kept. A vote is split at the point of its
#' direction that misclassifies fewest of its voters, either side voting
#' yea, so no vote has more errors than voting with the majority.
#'
#' @details
#' \strong{Notation.} Votes \eqn{y_{ij} \in \{1, 0, \mathrm{NA}\}}{y_ij in
#' {1, 0, NA}} of legislators \eqn{i = 1, \dots, n}{i = 1, ..., n} on
#' votes \eqn{j = 1, \dots, m}{j = 1, ..., m}; \eqn{J_i} the votes \eqn{i}
#' cast, \eqn{Y_j} and \eqn{N_j} the yea and nay voters of vote \eqn{j};
#' \eqn{s_{ij} = +1}{s_ij = +1} for a yea and \eqn{-1} for a nay. Ideal
#' points \eqn{x_i \in \mathbb{R}^d}{x_i in R^d} and unit normals
#' \eqn{n_j}, \eqn{d} = `ndim`.
#'
#' \strong{Sweeps.} Each start draws \eqn{X^{(0)}} as `ndim` columns of
#' \eqn{n} standard normals (R's `rnorm()` after `set.seed(seed)`, the
#' starts in turn from one stream) and sets every \eqn{n_j = 0}. A sweep
#' is
#' \deqn{n_j \leftarrow \frac{\bar x_{Y_j} - \bar x_{N_j}}{\lVert \bar
#' x_{Y_j} - \bar x_{N_j} \rVert}, \qquad x_i \leftarrow
#' \frac{1}{|J_i|} \sum_{j \in J_i} s_{ij}\, n_j,}{n_j = (mean of x over
#' Y_j - mean over N_j) / its length; x_i = (1 / |J_i|) sum over J_i of
#' s_ij n_j,}
#' \eqn{\bar x_{Y_j}}{the mean} the mean ideal point of the yea voters.
#' A vote with no yea or no nay, or with a zero difference of means,
#' keeps its normal (0 from the start); a vote whose normal is 0 is left
#' out of \eqn{J_i} in the mean (before 0.1.0 it counted in the divisor
#' and pulled such legislators towards the origin: results differ from
#' 0.0.4), and a legislator with no such vote is put at the origin.
#' Exactly `maxit` sweeps are made: there is no convergence test. Each \eqn{x_i}
#' is a mean of unit vectors, so
#' \eqn{\lVert x_i \rVert \le 1}{|x_i| <= 1}.
#'
#' \strong{Classification errors.} For vote \eqn{j}, with projections
#' \eqn{p_i = x_i^\top n_j}{p_i = x_i' n_j} of its voters sorted, every
#' split between two distinct consecutive projections is tried with yea
#' on either side, and also no split (everyone on the majority side);
#' \eqn{e_j} is the fewest errors found and \eqn{e^0_j = \min(|Y_j|,
#' |N_j|)}{e0_j = min(|Y_j|, |N_j|)} those of the majority. Then
#' \deqn{\mathrm{errors} = \sum_j e_j, \quad \mathrm{null} = \sum_j
#' e^0_j, \quad \mathrm{pre} = \frac{\mathrm{null} -
#' \mathrm{errors}}{\mathrm{null}}}{errors = sum e_j, null = sum e0_j,
#' pre = (null - errors) / null}
#' (`pre` = 0 when `null` = 0). Of the `nstart` starts the first with
#' the fewest errors is returned. The split points are not returned, and
#' the sweeps do not minimise the errors directly: this is a heuristic in
#' the spirit of Poole's method, not his algorithm (which moves each
#' legislator to the point of fewest errors given the cutting planes).
#' The sign and rotation of the space are not fixed. Cost
#' \eqn{O(\mathrm{nstart} \cdot \mathrm{maxit} \cdot n m d)}{O(nstart
#' maxit n m d)}.
#'
#' @param votes A legislator-by-vote matrix: 1 yea, 0 nay, `NA` absent.
#' @param ndim The number of dimensions; `ndim` times the points scaled
#'   must be at most 67108864 (2^26).
#' @param maxit The sweeps per start.
#' @param nstart The random starts.
#' @param seed The seed of the starts, as [set.seed()] takes it.
#' @return A list of class `optcls`: `ideal`, `normals` (votes by
#'   dimensions), `pre` (the proportional reduction in error), `errors`,
#'   `null` (the errors of voting with the majority on every vote) and
#'   `ndim`.
#' @references Poole, K. T. (2000). Nonparametric unfolding of binary
#'   choice data. *Political Analysis*, 8(3), 211-237.
#'   \doi{10.1093/oxfordjournals.pan.a029814}
#' @examples
#' # 20 simulated legislators, 30 votes cut along one dimension
#' set.seed(1)
#' x <- sort(rnorm(20))
#' v <- outer(x, rnorm(30), ">") * 1
#' optcls(v, maxit = 20, nstart = 2)$pre
#' @family scaling
#' @export
optcls <- function(votes, ndim = 1, maxit = 500, nstart = 10, seed = 42) {
  .sv(
    "optcls",
    list(votes = votes, ndim = ndim, maxit = maxit, nstart = nstart,
         seed = seed)
  )
}

#' Double-centre a distance matrix
#'
#' \eqn{B = -\frac{1}{2} H D^{(2)} H}{B = -(1/2) H D^(2) H} with \eqn{H = I -
#' n^{-1} 1 1'} and \eqn{D^{(2)}} the squared distances: the inner-product
#' matrix of classical scaling (Torgerson 1952).
#'
#' @param D A symmetric matrix of distances.
#' @return A list of class `dblctr` with the matrix `B`.
#' @references Torgerson, W. S. (1952). Multidimensional scaling: I.
#'   Theory and method. *Psychometrika*, 17(4), 401-419.
#'   \doi{10.1007/BF02288916}
#' @examples
#' D <- as.matrix(dist(cbind(c(0, 1, 3, 4), c(0, 1, 0, 2))))
#' dblctr(D)$B
#' @family scaling
#' @export
dblctr <- function(D) .sv("dblctr", list(D = D))

#' Classical (metric) multidimensional scaling
#'
#' Torgerson scaling: the leading eigenvectors of the double-centred
#' squared distances ([dblctr()]), each scaled by the square root of its
#' eigenvalue (negative ones set to 0). The fit is Mardia's criterion,
#' the kept positive eigenvalues over the sum of all absolute ones; the
#' stress is the square root of the raw stress normalised by the sum of
#' the squared positive dissimilarities (see Details). The sign
#' of each dimension is fixed as described below.
#'
#' @details
#' With \eqn{\delta_{ij}} the entries of `D` (\eqn{n \times n}{n x n}),
#' \eqn{B = -\tfrac12 H \Delta^{(2)} H}{B = -(1/2) H D^(2) H} as in
#' [dblctr()], and \eqn{B = \sum_k \lambda_k u_k u_k^\top}{B = sum_k
#' lambda_k u_k u_k'} its eigen-decomposition with \eqn{\lambda_1 \ge
#' \lambda_2 \ge \dots}{lambda_1 >= lambda_2 >= ...} and unit
#' \eqn{u_k}, the coordinates and summaries are
#' \deqn{X_{ik} = \sqrt{\max(\lambda_k, 0)}\, u_{ik}\ (k \le d), \quad
#' \mathrm{fit} = \frac{\sum_{k \le d} \max(\lambda_k, 0)}{\sum_{k=1}^n
#' |\lambda_k|}, \quad \mathrm{stress} = \sqrt{\frac{\sum_{\delta_{ij} >
#' 0} (\hat d_{ij} - \delta_{ij})^2}{\sum_{\delta_{ij} > 0}
#' \delta_{ij}^2}},}{X_ik = sqrt(max(lambda_k, 0)) u_ik (k <= d), fit =
#' sum_(k <= d) max(lambda_k, 0) / sum_k |lambda_k|, stress =
#' sqrt(sum (dhat_ij - delta_ij)^2 / sum delta_ij^2) over delta_ij > 0,}
#' \eqn{\hat d_{ij}} the Euclidean distances of \eqn{X} and \eqn{d} =
#' `ndim`. The stress is normalised by the dissimilarities, not by the
#' fitted distances as in Kruskal's original stress-1; `fit` is 0 when
#' every eigenvalue is 0. `D` need not be Euclidean: negative eigenvalues
#' (a non-Euclidean `D`) lower `fit`. The sign of each \eqn{u_k} is fixed
#' so that its entry of largest absolute value (the first such) is
#' positive. If \eqn{\delta} is a Euclidean distance matrix of a
#' configuration in \eqn{d} dimensions, \eqn{X} reproduces it up to a
#' rotation and translation and the stress is 0. The coordinates equal
#' `stats::cmdscale(D, k = ndim)` up to the sign of each column. The
#' eigen-decomposition is \eqn{O(n^3)}.
#'
#' @inheritParams dblctr
#' @param ndim The number of dimensions.
#' @return A list of class `cmdsf`: `coords`, `eigen` (the first `ndim`
#'   eigenvalues), `stress`, `fit` and `B`.
#' @references Torgerson, W. S. (1952). Multidimensional scaling: I.
#'   Theory and method. *Psychometrika*, 17(4), 401-419.
#'   \doi{10.1007/BF02288916}
#'
#'   Mardia, K. V. (1978). Some properties of classical
#'   multi-dimensional scaling. *Communications in Statistics - Theory and
#'   Methods*, 7(13), 1233-1241. \doi{10.1080/03610927808827707}
#' @examples
#' set.seed(1)
#' D <- as.matrix(dist(matrix(rnorm(40), 10)))
#' cmdsf(D)$fit
#' @family scaling
#' @export
cmdsf <- function(D, ndim = 2) .sv("cmdsf", list(D = D, ndim = ndim))

#' SMACOF stress minimisation
#'
#' Metric scaling by majorisation (de Leeuw 1977): each step is the
#' Guttman transform \eqn{X \leftarrow V^{+} B(X) X} with \eqn{V =
#' \mathrm{diag}(W 1) - W}, until the raw stress \eqn{\frac{1}{2} \sum
#' w_{ij} (d_{ij} - \delta_{ij})^2} changes by less than `tol`.
#'
#' @param D A symmetric matrix of dissimilarities.
#' @inheritParams optcls
#' @param maxit The most steps.
#' @param tol The convergence tolerance on the change in stress.
#' @param w `NULL` for equal weights, or a matrix of weights.
#' @param init `NULL` for a random start (normal, from seed 42 as
#'   [set.seed()] takes it), or a starting configuration.
#' @return A list of class `smacf`: `coords`, `stress`, `iter` and
#'   `conv`.
#' @references de Leeuw, J. (1977). Applications of convex analysis to
#'   multidimensional scaling. In J. R. Barra et al. (eds.), *Recent
#'   Developments in Statistics*, 133-145. North-Holland.
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
#'   Scaling*, 2nd ed. Springer. \doi{10.1007/0-387-28981-X}
#' @examples
#' set.seed(1)
#' D <- as.matrix(dist(matrix(rnorm(40), 10)))
#' smacf(D)$stress
#' @family scaling
#' @export
smacf <- function(D, ndim = 2, maxit = 300, tol = 1e-6, w = NULL,
                  init = NULL) {
  .sv(
    "smacf",
    list(D = D, ndim = ndim, maxit = maxit, tol = tol, w = w, init = init)
  )
}

#' Nonmetric multidimensional scaling
#'
#' Kruskal's nonmetric scaling: at each step the distances of the current
#' configuration are fitted by a monotone (isotonic, pool-adjacent-
#' violators) regression on the order of the dissimilarities, and one
#' SMACOF step ([smacf()]) is taken towards the fitted disparities, until
#' no coordinate moves by `tol`. The stress is Kruskal's stress-1 of the
#' last step. The start is normal from seed 42, as [set.seed()] takes it.
#'
#' @details
#' \strong{Notation.} Dissimilarities \eqn{\delta_{ij}}, \eqn{i < j}, of
#' \eqn{n} objects (only the upper triangle of `D` is read); the
#' \eqn{P = n(n - 1)/2}{P = n (n - 1) / 2} pairs ordered by increasing
#' \eqn{\delta}, ties kept in the order of the pairs (column by column of
#' the upper triangle); \eqn{X} the \eqn{n \times d}{n x d} configuration
#' and \eqn{d_{ij}(X)} its Euclidean distances.
#'
#' \strong{Step.} With \eqn{X^{(0)}} = `matrix(rnorm(n * ndim), n)` after
#' `set.seed(42)`, step \eqn{t} computes the disparities
#' \eqn{\hat d = \mathrm{PAVA}(d(X^{(t)}))}{dhat = PAVA(d(X))}, the least
#' squares nondecreasing fit to the distances in the order of
#' \eqn{\delta} (pool-adjacent-violators, equal weights), and one Guttman
#' transform towards them with unit weights,
#' \deqn{X^{(t+1)} = \frac{1}{n} B(X^{(t)}) X^{(t)}, \quad
#' B_{ij} = -\frac{\hat d_{ij}}{d_{ij}(X^{(t)})}\ (i \ne j,\ d_{ij} >
#' 10^{-12}), \quad B_{ii} = -\sum_{j \ne i} B_{ij}}{X(t+1) = (1/n) B(X)
#' X, B_ij = -dhat_ij / d_ij(X) (i != j, d_ij > 1e-12), B_ii = -sum_(j !=
#' i) B_ij}
#' (\eqn{\frac1n}{1/n} times the identity on centred configurations is the
#' pseudo-inverse of \eqn{V = nI - \mathbf{1}\mathbf{1}^\top}{V = n I -
#' 11'}, so this is the step of [smacf()]). The stress reported is
#' Kruskal's stress-1 of the distances before the step,
#' \deqn{S = \sqrt{\frac{\sum_{i<j} (d_{ij}(X^{(t)}) - \hat
#' d_{ij})^2}{\sum_{i<j} d_{ij}(X^{(t)})^2}}.}{S = sqrt(sum (d_ij - dhat_ij)^2
#' / sum d_ij^2).}
#' The iteration stops when \eqn{\max |X^{(t+1)} - X^{(t)}| <} `tol` or
#' after `maxit` steps; the configuration returned is \eqn{X^{(t+1)}},
#' one step after the one whose stress is reported. `conv` is `TRUE`
#' exactly when the criterion stopped the iteration, also at step `maxit`
#' (before 0.1.0 a stop at step `maxit` counted as not converged).
#'
#' \strong{Ties.} Tied dissimilarities are neither free (Kruskal's
#' primary approach) nor forced equal (the secondary approach): the
#' monotone fit runs along the fixed order of the tied pairs above. The
#' solution is a local minimum from one start and is defined up to
#' rotation, reflection and translation; it is not centred or scaled.
#' Each step is \eqn{O(n^2 d)}{O(n^2 d)} plus a sort of the \eqn{P}
#' pairs once.
#'
#' @inheritParams smacf
#' @param tol The convergence tolerance on the largest change of a
#'   coordinate.
#' @return A list of class `nmdsf`: `coords`, `stress`, `iter` and
#'   `conv`.
#' @references Kruskal, J. B. (1964). Nonmetric multidimensional scaling:
#'   a numerical method. *Psychometrika*, 29(2), 115-129.
#'   \doi{10.1007/BF02289694}
#' @examples
#' set.seed(1)
#' D <- as.matrix(dist(matrix(rnorm(40), 10)))
#' nmdsf(D, maxit = 50)$stress
#' @family scaling
#' @export
nmdsf <- function(D, ndim = 2, maxit = 300, tol = 1e-6) {
  .sv("nmdsf", list(D = D, ndim = ndim, maxit = maxit, tol = tol))
}

#' Fit of a scaling by its eigenvalues
#'
#' Mardia's criterion: the share of each dimension, its eigenvalue (0 when
#' negative) over the sum of the absolute values of all eigenvalues, and
#' the cumulative shares:
#' \deqn{f_k = \frac{\max(\lambda_k, 0)}{\sum_l |\lambda_l|}, \quad
#'   c_k = \sum_{l \le k} f_l.}{f_k = max(lambda_k, 0) / sum_l
#'   |lambda_l|, c_k = sum_(l <= k) f_l.}
#'
#' @param ev The eigenvalues.
#' @return A list of class `mdsfit`: `fit`, `cumfit` and `ev` (empty fits
#'   when every eigenvalue is 0).
#' @references Mardia, K. V. (1978). Some properties of classical
#'   multi-dimensional scaling. *Communications in Statistics - Theory and
#'   Methods*, 7(13), 1233-1241. \doi{10.1080/03610927808827707}
#' @examples
#' mdsfit(c(4, 2, 1, 0.5))
#' @family scaling
#' @export
mdsfit <- function(ev) .sv("mdsfit", list(ev = ev))

#' Stress of an unfolding
#'
#' The weighted sum of squared differences between the distances from
#' respondents to stimuli in a configuration and the observed
#' dissimilarities, over the observed cells:
#' \deqn{S = \sum_{(i,j) \, observed} w_{ij} (\|x_i - z_j\| -
#'   \delta_{ij})^2,}{S = sum over observed (i, j) of w_ij (||x_i - z_j|| -
#'   delta_ij)^2,}
#' \eqn{x_i} the rows of `xr`, \eqn{z_j} those of `xs`, \eqn{w_{ij} = 1}
#' without `w`. The raw stress depends on the units of `D`.
#'
#' @param xr Respondent coordinates (respondents by dimensions).
#' @param xs Stimulus coordinates (stimuli by dimensions).
#' @param D The respondent-by-stimulus dissimilarities, `NA` for missing.
#' @param w `NULL` for equal weights, or a matrix of weights like `D`.
#' @return A list of class `unfstr` with `stress`.
#' @references Coombs, C. H. (1964). *A Theory of Data*. Wiley.
#' @examples
#' set.seed(1)
#' unfstr(matrix(rnorm(6), 3), matrix(rnorm(8), 4), matrix(runif(12), 3))
#' @family scaling
#' @export
unfstr <- function(xr, xs, D, w = NULL) {
  .sv("unfstr", list(xr = xr, xs = xs, D = D, w = w))
}

#' Least-squares metric unfolding
#'
#' Metric unfolding of a respondent-by-stimulus matrix by alternating
#' least squares in the manner of Poole (1984): the stimuli are held fixed
#' while every respondent point moves, then the respondents are held fixed
#' while every stimulus point moves. Each move is one majorisation step
#' towards the point's conditional least-squares position, so the stress
#' ([unfstr()]) never increases. Missing cells are left out of the
#' stress. Of `nstart` normal starts (seed 42, as [set.seed()] takes it)
#' the lowest stress is kept.
#'
#' @details
#' \strong{Notation.} Dissimilarities \eqn{\delta_{ij} \ge 0}{delta_ij
#' >= 0} of respondents \eqn{i = 1, \dots, r}{i = 1, ..., r} to stimuli
#' \eqn{j = 1, \dots, c}{j = 1, ..., c}, observed on the set \eqn{O} of
#' non-missing cells; \eqn{O_i = \{j : (i, j) \in O\}}{O_i = {j : (i, j)
#' in O}} and \eqn{O^j = \{i : (i, j) \in O\}}{O^j = {i : (i, j) in O}};
#' respondent points \eqn{x_i} and stimulus points \eqn{z_j} in
#' \eqn{\mathbb{R}^d}{R^d}, \eqn{d} = `ndim`, and \eqn{d_{ij} = \lVert
#' x_i - z_j \rVert}{d_ij = |x_i - z_j|}.
#'
#' \strong{Objective.} The raw stress
#' \deqn{S(X, Z) = \sum_{(i,j) \in O} (d_{ij} - \delta_{ij})^2,}{S(X, Z)
#' = sum over observed (i, j) of (d_ij - delta_ij)^2,}
#' the same quantity that [unfstr()] computes and that is returned.
#'
#' \strong{Steps.} Each start draws \eqn{X} (\eqn{r \times d}{r x d})
#' then \eqn{Z} (\eqn{c \times d}{c x d}) as standard normals from one
#' stream seeded 42 (R's `rnorm()` after `set.seed(42)`, the starts in
#' turn). A sweep updates every respondent with \eqn{Z} fixed, then every
#' stimulus with the new \eqn{X} fixed:
#' \deqn{x_i \leftarrow \frac{1}{|O_i|} \sum_{j \in O_i} \Big(z_j +
#' \delta_{ij} \frac{x_i - z_j}{d_{ij}}\Big), \qquad z_j \leftarrow
#' \frac{1}{|O^j|} \sum_{i \in O^j} \Big(x_i + \delta_{ij} \frac{z_j -
#' x_i}{d_{ij}}\Big),}{x_i = mean over j in O_i of (z_j + delta_ij (x_i -
#' z_j) / d_ij); z_j = mean over i in O^j of (x_i + delta_ij (z_j - x_i)
#' / d_ij),}
#' a fraction with \eqn{d_{ij} = 0} taken as 0. With the other set fixed,
#' the stress of one point is \eqn{f(x) = \sum_j (\lVert x - z_j \rVert -
#' \delta_{ij})^2}{f(x) = sum_j (|x - z_j| - delta_ij)^2}; by the
#' Cauchy-Schwarz inequality \eqn{\lVert x - z_j \rVert \ge (x -
#' z_j)^\top (y - z_j) / \lVert y - z_j \rVert}{|x - z_j| >= (x - z_j)'(y
#' - z_j) / |y - z_j|}, so with \eqn{\delta \ge 0}{delta >= 0} the
#' quadratic \eqn{g(x, y)} obtained by that substitution majorises
#' \eqn{f} and touches it at \eqn{x = y}; the update is the minimiser of
#' \eqn{g(\cdot, x_i)}{g(., x_i)}, hence \eqn{f} does not increase
#' (de Leeuw 1977; Borg and Groenen 2005, chapter 8). The points of one
#' set do not interact, so the whole sweep does not increase \eqn{S}. In
#' one dimension the update reads \eqn{x_i \leftarrow
#' |O_i|^{-1} \sum_j (z_j + \delta_{ij} \operatorname{sign}(x_i -
#' z_j))}{x_i = mean_j (z_j + delta_ij sign(x_i - z_j))}.
#'
#' \strong{Stopping.} After sweep \eqn{t} the iteration stops when
#' \eqn{S_{t-1} - S_t \le \mathrm{tol} \cdot S_{t-1}}{S(t-1) - S(t) <=
#' tol S(t-1)} (\eqn{S_0} the stress of the start), or after `maxit`
#' sweeps; `conv` is `TRUE` exactly when the criterion stopped it. The
#' returned configuration is translated so that the mean of all
#' \eqn{r + c} points is 0 (distances unchanged). The start of lowest
#' final \eqn{S} is returned (the first one on ties).
#'
#' \strong{What is not done.} Poole (1984) finds, in one dimension, the
#' conditional global minimum of each point; here each point takes one
#' majorisation step per sweep, which applies in any dimension but may
#' stop at a local minimum. No starting values from a double-centred
#' matrix, no weights, no transformation of the data (such as feeling
#' thermometers to distances) and no standard errors. The solution is
#' defined up to rotation and reflection. A respondent or stimulus with
#' no observed cell, and a negative or infinite \eqn{\delta}, are
#' refused. Each sweep is \eqn{O(|O| d)}{O(|O| d)}. Before 0.1.0 the steps
#' were gradient steps against row-centred dissimilarities while the
#' stress was measured against the raw ones, each set was centred on its
#' own (which moved the two clouds against each other), and any missing
#' cell failed: results differ from 0.0.4.
#'
#' @inheritParams optcls
#' @inheritParams smunf
#' @param maxit The most sweeps per start.
#' @param tol The convergence tolerance on the relative decrease in
#'   stress.
#' @return A list of class `mlsmu`: `xr` (respondents by dimensions),
#'   `xs` (stimuli by dimensions), `stress` (\eqn{S}), `iter` (the sweeps
#'   made) and `conv`.
#' @references Poole, K. T. (1984). Least squares metric, unidimensional
#'   unfolding. *Psychometrika*, 49(3), 311-323. \doi{10.1007/BF02306022}
#'
#'   de Leeuw, J. (1977). Applications of convex analysis to
#'   multidimensional scaling. In J. R. Barra et al. (eds.), *Recent
#'   Developments in Statistics*, 133-145. North-Holland.
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
#'   Scaling*, 2nd ed. Springer. \doi{10.1007/0-387-28981-X}
#' @examples
#' set.seed(1)
#' D <- matrix(runif(120), 20, 6)
#' D[3, 2] <- NA
#' mlsmu(D, nstart = 1, maxit = 50)$stress
#' @family scaling
#' @export
mlsmu <- function(D, ndim = 2, maxit = 200, tol = 1e-6, nstart = 5) {
  .sv(
    "mlsmu",
    list(D = D, ndim = ndim, maxit = maxit, tol = tol, nstart = nstart)
  )
}

#' SMACOF unfolding
#'
#' Unfolding by SMACOF (Borg and Groenen 2005, chapter 14): respondents
#' and stimuli are embedded in one space by Guttman transforms of the
#' joint configuration, with weight 1 between a respondent and a stimulus
#' whose dissimilarity is observed and 0 otherwise (within each set and
#' for missing cells). The stress never increases. The start is normal
#' from seed 42, as [set.seed()] takes it.
#'
#' @details
#' \strong{Notation.} \eqn{\delta_{ij} \ge 0}{delta_ij >= 0} the
#' dissimilarity of respondent \eqn{i = 1, \dots, r}{i = 1, ..., r} to
#' stimulus \eqn{j = 1, \dots, c}{j = 1, ..., c}, observed on the cells
#' \eqn{O}; the joint configuration \eqn{X} stacks the \eqn{r} respondent
#' rows \eqn{x_i} over the \eqn{c} stimulus rows \eqn{z_j} (\eqn{N = r +
#' c}{N = r + c} points in \eqn{d} = `ndim` dimensions); \eqn{W} is the
#' symmetric \eqn{N \times N}{N x N} matrix with \eqn{w = 1} for a
#' respondent-stimulus pair in \eqn{O} and 0 otherwise, \eqn{\Delta}
#' holds \eqn{\delta} in those cells, and \eqn{V = \mathrm{diag}(W
#' \mathbf{1}) - W}{V = diag(W 1) - W}.
#'
#' \strong{Objective and step.} The raw stress
#' \deqn{\sigma(X) = \sum_{(i,j) \in O} (\delta_{ij} - \lVert x_i - z_j
#' \rVert)^2 = \tfrac12 \sum_{k,l} w_{kl} (\Delta_{kl} -
#' d_{kl}(X))^2}{sigma(X) = sum over observed (i, j) of (delta_ij - |x_i -
#' z_j|)^2 = (1/2) sum_kl w_kl (Delta_kl - d_kl(X))^2}
#' is minimised by the Guttman transform of [smacf()],
#' \deqn{X^{(t+1)} = V^{+} B(X^{(t)}) X^{(t)}, \quad B_{kl} =
#' -\frac{w_{kl} \Delta_{kl}}{d_{kl}(X)}\ (k \ne l,\ d_{kl} > 10^{-12}),
#' \quad B_{kk} = -\sum_{l \ne k} B_{kl},}{X(t+1) = V^+ B(X) X, B_kl =
#' -w_kl Delta_kl / d_kl(X) (k != l, d_kl > 1e-12), B_kk = -sum_(l != k)
#' B_kl,}
#' \eqn{V^{+}}{V^+} the Moore-Penrose inverse (singular values below
#' \eqn{N \cdot s_{\max} \cdot \epsilon}{N s_max eps} dropped). With
#' \eqn{\delta \ge 0}{delta >= 0} this is the majorisation step of de
#' Leeuw (1977), so \eqn{\sigma(X^{(t+1)}) \le \sigma(X^{(t)})}{sigma does
#' not increase}. The iteration stops when \eqn{\sigma}{sigma} changes by
#' less than `tol` in absolute value, or after `maxit` steps; `conv` is
#' `TRUE` exactly when the criterion stopped it.
#'
#' \strong{What is not done.} No penalty against degenerate solutions
#' (PREFSCAL), no transformation of the data, no row-conditional stress
#' and no random restarts; the solution is a local minimum from one start
#' and is defined up to rotation, reflection and translation. A
#' respondent or stimulus with no observed cell, and a negative or
#' infinite \eqn{\delta}, are refused. Each step is \eqn{O(N^2 d)}{O(N^2
#' d)} after one \eqn{O(N^3)}{O(N^3)} pseudo-inverse. Before 0.1.0 the
#' step multiplied by \eqn{\mathrm{diag}(W\mathbf{1})^{-1}}{diag(W 1)^-1}
#' instead of \eqn{V^{+}}{V^+}, which is not a SMACOF step and could
#' increase the stress, and missing cells were refused: results differ
#' from 0.0.4.
#'
#' @param D A respondent-by-stimulus matrix of dissimilarities, `NA` for
#'   missing.
#' @inheritParams smacf
#' @return A list of class `smunf`: `xr` (respondents by dimensions),
#'   `xs` (stimuli by dimensions), `stress` (\eqn{\sigma}{sigma}), `iter`
#'   and `conv`.
#' @references de Leeuw, J. (1977). Applications of convex analysis to
#'   multidimensional scaling. In J. R. Barra et al. (eds.), *Recent
#'   Developments in Statistics*, 133-145. North-Holland.
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling*, 2nd ed. Springer.
#'   \doi{10.1007/0-387-28981-X}
#' @examples
#' set.seed(1)
#' smunf(matrix(runif(12), 3), maxit = 20)$stress
#' @family scaling
#' @export
smunf <- function(D, ndim = 2, maxit = 300, tol = 1e-6) {
  .sv("smunf", list(D = D, ndim = ndim, maxit = maxit, tol = tol))
}

#' Ideal points from an unfolding
#'
#' In an unfolding the respondents' coordinates are their ideal points
#' (Armstrong et al. 2021, section 4.5): the respondent coordinates as a
#' matrix.
#'
#' @details
#' No computation is made: `ideal` is `xr` as a numeric matrix,
#' \eqn{\hat x_i = x_i}{x_i^ = x_i}, the respondent rows of an unfolding
#' (respondents by dimensions). `xs`, if given, must be a numeric matrix
#' but is not used. The ideal points inherit the indeterminacy of the
#' unfolding they come from (rotation, reflection, translation and, for
#' some methods, scale): compare them across fits only after aligning,
#' for example with [procrs()].
#'
#' @param xr Respondent coordinates, as [mlsmu()] or [smunf()] give them.
#' @param xs The stimulus coordinates (not used).
#' @return A list of class `ipsrec` with the matrix `ideal`.
#' @references Armstrong, D. A., Bakker, R., Carroll, R., Hare, C.,
#'   Poole, K. T. and Rosenthal, H. (2021). *Analyzing Spatial Models of
#'   Choice and Judgment*, 2nd ed. Chapman & Hall/CRC.
#'   \doi{10.1201/9781315197609}
#' @examples
#' set.seed(1)
#' u <- smunf(matrix(runif(12), 3), maxit = 20)
#' ipsrec(u$xr, u$xs)$ideal
#' @family scaling
#' @export
ipsrec <- function(xr, xs = NULL) .sv("ipsrec", list(xr = xr, xs = xs))

#' NOMINATE utilities and vote probabilities
#'
#' The Gaussian utility of Poole and Rosenthal (1985): legislator \eqn{i}
#' gains \eqn{U = \beta \exp(-\frac{1}{2} \sum_k w_k^2 (x_{ik} -
#' z_{jk})^2)}{U = beta exp(-(1/2) sum_k w_k^2 (x_ik - z_jk)^2)} from the
#' outcome \eqn{z_j}; the probability of a yea is the logistic function of the
#' yea utility minus the nay utility.
#'
#' @param x Legislators' ideal points (legislators by dimensions).
#' @param zy The yea outcomes (votes by dimensions).
#' @param zn The nay outcomes (votes by dimensions).
#' @param beta The signal-to-noise ratio.
#' @param w `NULL` for weights of 1, or one weight per dimension.
#' @return A list of class `nomutl`: `uyea`, `unay`, `udiff` and `prob`
#'   (legislators by votes).
#' @references Poole, K. T. and Rosenthal, H. (1985). A spatial model for
#'   legislative roll call analysis. *American Journal of Political
#'   Science*, 29(2), 357-384. \doi{10.2307/2111172}
#' @examples
#' set.seed(1)
#' nomutl(matrix(rnorm(8), 4), matrix(rnorm(6), 3), matrix(rnorm(6), 3))$prob
#' @family scaling
#' @export
nomutl <- function(x, zy, zn, beta = 15, w = NULL) {
  .sv("nomutl", list(x = x, zy = zy, zn = zn, beta = beta, w = w))
}

#' One NOMINATE vote probability
#'
#' The probability of a yea of [nomutl()] for one legislator and one
#' vote.
#'
#' @details
#' For one legislator with ideal point \eqn{x \in \mathbb{R}^d}{x in
#' R^d}, the yea and nay outcomes \eqn{z_y, z_n}{zy, zn}, the weights
#' \eqn{w_k} and the signal-to-noise ratio \eqn{\beta}{beta},
#' \deqn{P(\mathrm{yea}) = \frac{1}{1 + \exp\{-\beta [e^{-\frac12
#' \sum_k w_k^2 (x_k - z_{yk})^2} - e^{-\frac12 \sum_k w_k^2 (x_k -
#' z_{nk})^2}]\}},}{P(yea) = 1 / (1 + exp(-beta [exp(-(1/2) sum_k w_k^2
#' (x_k - zy_k)^2) - exp(-(1/2) sum_k w_k^2 (x_k - zn_k)^2)])),}
#' the logistic function of the utility difference of [nomutl()] (the
#' errors of the two utilities are taken to differ by a standard
#' logistic variable). The weights enter squared, so their signs do not
#' matter; \eqn{\beta = 0}{beta = 0} or \eqn{z_y = z_n}{zy = zn} gives
#' 0.5, and \eqn{\beta < 0}{beta < 0} is accepted and reverses the
#' model. In the midpoint and spread form of the outcomes, \eqn{z_y = m
#' - s}{zy = m - s} and \eqn{z_n = m + s}{zn = m + s} or the reverse,
#' depending on the convention. `x`, `zy`, `zn` (and `w`) must have one
#' value per dimension.
#'
#' @param x The ideal point (one value per dimension).
#' @param zy The yea outcome.
#' @param zn The nay outcome.
#' @inheritParams nomutl
#' @return A list of class `nompr` with `prob`.
#' @references Poole, K. T. and Rosenthal, H. (1985). A spatial model for
#'   legislative roll call analysis. *American Journal of Political
#'   Science*, 29(2), 357-384. \doi{10.2307/2111172}
#' @examples
#' nompr(0.1, 0.3, -0.3)$prob
#' @family scaling
#' @export
nompr <- function(x, zy, zn, beta = 15, w = NULL) {
  .sv("nompr", list(x = x, zy = zy, zn = zn, beta = beta, w = w))
}

#' NOMINATE log-likelihood and classification
#'
#' The log-likelihood of the observed votes under the probabilities of
#' [nomutl()] (clamped to \eqn{[10^{-10}, 1 - 10^{-10}]}) and `gmp`, the
#' share of votes the model classifies correctly:
#' \deqn{LL = \sum_{(i,j)} [y_{ij} \log q_{ij} + (1 - y_{ij}) \log(1 -
#'   q_{ij})],}{LL = sum_(i,j) (y_ij log q_ij + (1 - y_ij) log(1 - q_ij)),}
#' over the votes cast, \eqn{q_{ij}} the clamped probability; a yea is
#' classified correctly when \eqn{q_{ij} > 0.5} and a nay when
#' \eqn{q_{ij} < 0.5} (a probability of exactly 0.5 counts as an error).
#'
#' @inheritParams nomutl
#' @inheritParams optcls
#' @return A list of class `nomll`: `loglik`, `gmp`, `correct` and
#'   `total`.
#' @references Poole, K. T. and Rosenthal, H. (1997). *Congress: A
#'   Political-Economic History of Roll Call Voting*. Oxford University
#'   Press.
#' @examples
#' set.seed(1)
#' v <- matrix(rbinom(20, 1, 0.5), 4, 5)
#' nomll(v, matrix(rnorm(4)), matrix(rnorm(5)), matrix(rnorm(5)))
#' @family scaling
#' @export
nomll <- function(votes, x, zy, zn, beta = 15, w = NULL) {
  .sv(
    "nomll",
    list(votes = votes, x = x, zy = zy, zn = zn, beta = beta, w = w)
  )
}

#' Procrustes rotation
#'
#' The orthogonal rotation (a proper rotation: no reflection) that best
#' carries the centred configuration `X` onto the centred `target` in
#' least squares, the target's centre added back (Gower and Dijksterhuis
#' 2004).
#'
#' @param X The configuration to rotate.
#' @param target The target configuration, of the same dimensions.
#' @return A list of class `procrs`: `rotated`, `rotation`, `scale` (the
#'   sum of the singular values of \eqn{X_c' T_c}) and `mse`.
#' @references Gower, J. C. and Dijksterhuis, G. B. (2004). *Procrustes
#'   Problems*. Oxford University Press.
#' @examples
#' set.seed(1)
#' A <- matrix(rnorm(20), 10)
#' procrs(A, A %*% matrix(c(0, 1, -1, 0), 2))$rotation
#' @family scaling
#' @export
procrs <- function(X, target) .sv("procrs", list(X = X, target = target))

#' Binary IRT likelihood
#'
#' The log-likelihood of the votes under the probit item response model
#' of Clinton, Jackman and Rivers (2004), \eqn{P(y_{ij} = 1) =
#' \Phi(\beta_j' x_i - \alpha_j)} (clamped to \eqn{[10^{-10}, 1 -
#' 10^{-10}]}), with the share of votes classified correctly.
#'
#' @inheritParams optcls
#' @param x Ideal points (legislators by dimensions).
#' @param alpha One difficulty per vote.
#' @param beta Discriminations (votes by dimensions).
#' @return A list of class `irtlik`: `loglik`, `prob` (0 where absent),
#'   `correct`, `total` and `accuracy`.
#' @references Clinton, J., Jackman, S. and Rivers, D. (2004). The
#'   statistical analysis of roll call data. *American Political Science
#'   Review*, 98(2), 355-370. \doi{10.1017/S0003055404001194}
#' @examples
#' set.seed(1)
#' v <- matrix(rbinom(20, 1, 0.5), 4, 5)
#' irtlik(v, matrix(rnorm(4)), rep(0, 5), matrix(rnorm(5)))$loglik
#' @family scaling
#' @export
irtlik <- function(votes, x, alpha, beta) {
  .sv("irtlik", list(votes = votes, x = x, alpha = alpha, beta = beta))
}

#' Posterior summaries of ideal-point draws
#'
#' Means, standard deviations and central 95% intervals (R's default
#' quantile, type 7) of a chain of ideal points, each draw first
#' standardised dimension by dimension when `std` is `TRUE` (location and
#' scale are not identified in IRT models; Jackman 2009).
#'
#' @details
#' With draws \eqn{x^{(s)}_{ik}}{x(s)_ik}, \eqn{s = 1, \dots, S}{s = 1,
#' ..., S} draws, \eqn{i = 1, \dots, n}{i = 1, ..., n} legislators and
#' \eqn{k = 1, \dots, d}{k = 1, ..., d} dimensions, `std = TRUE` first
#' replaces each draw by
#' \deqn{\tilde x^{(s)}_{ik} = \frac{x^{(s)}_{ik} - \bar
#' x^{(s)}_{\cdot k}}{s^{(s)}_k}, \quad s^{(s)}_k = \Big[\frac{1}{n - 1}
#' \sum_i (x^{(s)}_{ik} - \bar x^{(s)}_{\cdot k})^2\Big]^{1/2},}{x~(s)_ik =
#' (x(s)_ik - mean_i x(s)_ik) / sd_i(x(s)_ik),}
#' the mean and standard deviation (divisor \eqn{n - 1}) taken over
#' legislators within the draw and dimension; a standard deviation that
#' is 0 or undefined (\eqn{n = 1}) is replaced by 1. Then, for each
#' \eqn{(i, k)} over the \eqn{S} draws, `mean` is the sample mean, `sd`
#' the standard deviation with divisor \eqn{S - 1} (`NaN` when
#' \eqn{S = 1}), and `lo`, `hi` the 0.025 and 0.975 quantiles of type 7,
#' \eqn{Q(p) = (1 - h) x_{(\lfloor u \rfloor)} + h\, x_{(\lceil u
#' \rceil)}}{Q(p) = (1 - h) x_(floor(u)) + h x_(ceiling(u))}, \eqn{u = 1 +
#' (S - 1)p}{u = 1 + (S - 1) p}, \eqn{h = u - \lfloor u \rfloor}{h = u -
#' floor(u)}, as `quantile(type = 7)`. The interval is an equal-tailed
#' posterior interval only if the draws come from the posterior.
#' Standardising fixes location and scale but not the sign (reflection)
#' or, for \eqn{d > 1}, the rotation: a chain that flips between
#' reflections gives means near 0 and wide intervals. No convergence
#' diagnostic is computed.
#'
#' @param chain An array of draws by legislators by dimensions (a matrix
#'   for one dimension).
#' @param std Whether to standardise each draw.
#' @return A list of class `irtpst`: `mean`, `sd`, `lo` and `hi`
#'   (legislators by dimensions), `nsamp` and `std`.
#' @references Jackman, S. (2009). *Bayesian Analysis for the Social
#'   Sciences*. Wiley. \doi{10.1002/9780470686621}
#' @examples
#' set.seed(1)
#' irtpst(array(rnorm(100 * 5 * 2), c(100, 5, 2)))$mean
#' @family scaling
#' @export
irtpst <- function(chain, std = TRUE) {
  .sv("irtpst", list(chain = chain, std = std))
}

#' Ordered Optimal Classification
#'
#' Ordinal responses (a survey's agree-disagree items, a court's graded
#' outcomes) classified by item directions and cutpoints in the spirit of
#' Hare, Liu and Lupton (2018): respondents and item directions start
#' normal (seed 42, as [set.seed()] takes it), the cutpoints of each item
#' at equal steps on \eqn{[-1, 1]}; each sweep moves every cutpoint to
#' the median of the midpoints between neighbouring respondents (in
#' projection order) on either side of it, until the share classified
#' correctly stops changing.
#'
#' @param Y A respondent-by-item matrix of ordinal responses, `NA` for
#'   missing.
#' @inheritParams optcls
#' @param maxit The most sweeps.
#' @return A list of class `ordocl`: `ideal`, `cuts` (one vector per
#'   item), `normals`, `correct` (the share classified correctly) and
#'   `iter`.
#' @references Hare, C., Liu, T.-P. and Lupton, R. N. (2018). What
#'   Ordered Optimal Classification reveals about ideological structure,
#'   cleavages, and polarization in the American mass public. *Public
#'   Choice*, 176(1-2), 57-78. \doi{10.1007/s11127-018-0540-6}
#' @examples
#' set.seed(1)
#' Y <- matrix(sample(1:4, 60, replace = TRUE), 15, 4)
#' ordocl(Y, ndim = 1, maxit = 20)$correct
#' @family scaling
#' @export
ordocl <- function(Y, ndim = 2, maxit = 500) {
  .sv("ordocl", list(Y = Y, ndim = ndim, maxit = maxit))
}

#' Anchoring vignettes
#'
#' Corrects self-ratings for differential item functioning with
#' anchoring vignettes, nonparametrically (King et al. 2004): each
#' respondent's ratings of the vignettes, sorted, give that respondent's
#' thresholds between categories, and the self-rating is recoded as the
#' number of thresholds at or below it. The spread of each threshold
#' across respondents measures the differential item functioning.
#'
#' @details
#' \strong{As implemented.} For respondent \eqn{i} with \eqn{m_i \ge 2}{m_i
#' >= 2} non-missing vignette ratings sorted, \eqn{v_{i(1)} \le \dots \le
#' v_{i(m_i)}}{v_i(1) <= ... <= v_i(m_i)}, and \eqn{K} = `ncat`, the
#' \eqn{K - 1} thresholds are the order statistics
#' \deqn{\tau_{ik} = v_{i(q_k)}, \qquad q_k = \min\Big(\Big\lfloor
#' \frac{(k - 1) m_i}{K - 1} \Big\rfloor + 1,\ m_i\Big), \quad k = 1,
#' \dots, K - 1;}{tau_ik = v_i(q_k), q_k = min(floor((k - 1) m_i / (K -
#' 1)) + 1, m_i), k = 1, ..., K - 1;}
#' with fewer than 2 vignette ratings they are `seq(1, K, length.out = K
#' - 1)`. The corrected score is the number of thresholds at or below the
#' self-rating,
#' \deqn{C_i = \#\{k : \tau_{ik} \le y_i\} \in \{0, \dots, K -
#' 1\},}{C_i = #{k : tau_ik <= y_i}, from 0 to K - 1,}
#' `NA` when \eqn{y_i} is missing; `dif` is the standard deviation
#' (divisor \eqn{n - 1}) of each threshold over all respondents, those
#' with the default thresholds included; `order` lists the vignettes by
#' increasing mean rating (missing ratings left out, ties in column
#' order, a vignette rated by no one last).
#'
#' \strong{Differences from King et al. (2004).} Their nonparametric
#' measure compares the self-rating with each vignette in the order
#' fixed for all respondents and takes values \eqn{1, \dots, 2J + 1}{1,
#' ..., 2J + 1} for \eqn{J} vignettes, with ties to a vignette as
#' categories of their own and inconsistent orderings flagged. Here each
#' respondent's ratings are sorted, so which vignette is which is not
#' used, order violations are not detected, ties are not separated, and
#' the scale has \eqn{K} values (0 to \eqn{K - 1}). The scores are a
#' threshold count, not King et al.'s \eqn{C}. No parametric (compound
#' hierarchical ordered probit) model is fitted.
#'
#' @param y Each respondent's self-rating, `NA` for missing.
#' @param V The respondents' ratings of the vignettes (respondents by
#'   vignettes), `NA` for missing.
#' @param ncat The number of ordered categories; `ncat` times the ratings
#'   must be at most 67108864 (2^26).
#' @return A list of class `anchv`: `scores` (the corrected ratings),
#'   `thresh` (respondents by thresholds), `dif` (the standard deviation
#'   of each threshold), `order` (the vignettes by mean rating), `n` and
#'   `nvig`.
#' @references King, G., Murray, C. J. L., Salomon, J. A. and Tandon, A.
#'   (2004). Enhancing the validity and cross-cultural comparability of
#'   measurement in survey research. *American Political Science Review*,
#'   98(1), 191-207. \doi{10.1017/S000305540400108X}
#' @examples
#' set.seed(1)
#' anchv(sample(1:5, 30, TRUE), matrix(sample(1:5, 90, TRUE), 30))$dif
#' @family scaling
#' @export
anchv <- function(y, V, ncat = 5) .sv("anchv", list(y = y, V = V, ncat = ncat))

#' INDSCAL: scaling with individual differences
#'
#' The weighted Euclidean model of Carroll and Chang (1970): one stimulus
#' space shared by every individual, each individual weighting its
#' dimensions. The configuration starts from classical scaling of the
#' mean dissimilarities; then the weights of each individual and
#' dimension (at least 0.01) and the stimulus coordinates are updated in
#' turn until the configuration changes by a relative `tol`. The stress
#' is the sum of squared differences between each individual's
#' dissimilarities and the distances in its weighted space.
#'
#' @details
#' \strong{Model.} The weighted Euclidean model: individual \eqn{k = 1,
#' \dots, K}{k = 1, ..., K} sees the distance \eqn{d^{(k)}_{ij} = [\sum_s
#' w_{ks} (x_{is} - x_{js})^2]^{1/2}}{d(k)_ij = sqrt(sum_s w_ks (x_is -
#' x_js)^2)} between stimuli \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n}
#' with a common configuration \eqn{X} (\eqn{n \times d}{n x d}) and
#' weights \eqn{w_{ks} \ge 0}{w_ks >= 0}.
#'
#' \strong{Algorithm as implemented.} \eqn{X^{(0)}} is the classical
#' scaling ([cmdsf()]) of \eqn{\bar\Delta = K^{-1}\sum_k
#' \Delta^{(k)}}{the mean dissimilarity matrix}. A sweep first sets, for
#' each \eqn{k} and \eqn{s}, with \eqn{a_{ijs} = [(x_{is} - x_{js})^2 +
#' 10^{-12}]^{1/2}}{a_ijs = sqrt((x_is - x_js)^2 + 1e-12)} over all
#' ordered pairs \eqn{(i, j)},
#' \deqn{w_{ks} = \max\Big(\frac{\sum_{i,j} \delta^{(k)}_{ij}
#' a_{ijs}}{\sum_{i,j} a_{ijs}^2 + 10^{-12}},\ 0.01\Big),}{w_ks =
#' max(sum delta(k)_ij a_ijs / (sum a_ijs^2 + 1e-12), 0.01),}
#' then, stimulus by stimulus (each update used at once),
#' \deqn{x_{js} = \frac{\sum_k \sum_{l \ne j} w_{ks}
#' \delta^{(k)}_{jl} x_{ls}}{\sum_k \sum_{l \ne j} (w_{ks}^2 +
#' 10^{-12})},}{x_js = sum_k sum_(l != j) w_ks delta(k)_jl x_ls / sum_k
#' sum_(l != j) (w_ks^2 + 1e-12),}
#' and stops when \eqn{\lVert X^{(t)} - X^{(t-1)} \rVert_F / (\lVert
#' X^{(t-1)} \rVert_F + 10^{-12}) <}{|X(t) - X(t-1)|_F / (|X(t-1)|_F +
#' 1e-12) <} `tol` or after `maxit` sweeps (no convergence flag is
#' returned; `iter` = `maxit` means the limit was reached or the stop
#' came at the last sweep). The stress is
#' \deqn{S = \sum_k \sum_{i,j} \big(\delta^{(k)}_{ij} -
#' d^{(k)}_{ij}\big)^2}{S = sum_k sum_(i,j) (delta(k)_ij - d(k)_ij)^2}
#' over all ordered pairs (twice the sum over \eqn{i < j} when the
#' matrices are symmetric with zero diagonals).
#'
#' \strong{Caveats.} The weight step is the least-squares slope of
#' \eqn{\delta^{(k)}} on the one-dimensional distances \eqn{|x_{is} -
#' x_{js}|}{|x_is - x_js|}, so it treats \eqn{w_{ks}} as a multiplier of
#' a distance, while the model and the stress use it as a multiplier of a
#' squared coordinate difference; the coordinate step is not the
#' minimiser of \eqn{S} either. The scheme is a heuristic: it is not the
#' CANDECOMP alternating least squares of Carroll and Chang (1970) on
#' scalar products, \eqn{S} need not decrease, and the results will not
#' match SINDSCAL or `smacof::smacofIndDiff()`. Rotation is identified
#' only through the weights, and the scale of \eqn{X} against \eqn{W} is
#' not normalised.
#'
#' @param D A list of square dissimilarity matrices of one size, one per
#'   individual (judge, panel, survey wave).
#' @inheritParams ordocl
#' @inheritParams optcls
#' @param tol The convergence tolerance on the relative change of the
#'   configuration.
#' @return A list of class `indscl`: `config` (stimuli by dimensions),
#'   `weights` (individuals by dimensions), `stress`, `iter`, `nind` and
#'   `nstim`.
#' @references Carroll, J. D. and Chang, J.-J. (1970). Analysis of
#'   individual differences in multidimensional scaling via an N-way
#'   generalization of "Eckart-Young" decomposition. *Psychometrika*,
#'   35(3), 283-319. \doi{10.1007/BF02310791}
#' @examples
#' set.seed(1)
#' D1 <- as.matrix(dist(matrix(rnorm(20), 5)))
#' D2 <- as.matrix(dist(matrix(rnorm(20), 5)))
#' indscl(list(D1, D2), maxit = 30)$weights
#' @family scaling
#' @export
indscl <- function(D, ndim = 2, maxit = 300, tol = 1e-6) {
  .sv("indscl", list(D = D, ndim = ndim, maxit = maxit, tol = tol))
}

#' Normal vector of an outside measure
#'
#' Projects an outside measure (a judge's party, a legislator's vote
#' share) into an ideal-point space: the least-squares regression of the
#' measure on the coordinates, its slopes scaled to unit length give the
#' direction along which the measure rises, with its angle and the
#' \eqn{R^2} (Armstrong et al. 2021, section 2.6).
#'
#' @param x Ideal points (units by dimensions).
#' @param y The outside measure, `NA` for missing.
#' @return A list of class `nrmvec`: `normal`, `degrees`, `radians`,
#'   `r2` and `coef` (intercept first).
#' @references Armstrong, D. A., Bakker, R., Carroll, R., Hare, C.,
#'   Poole, K. T. and Rosenthal, H. (2021). *Analyzing Spatial Models of
#'   Choice and Judgment*, 2nd ed. Chapman & Hall/CRC.
#'   \doi{10.1201/9781315197609}
#' @examples
#' set.seed(1)
#' nrmvec(matrix(rnorm(20), 10), rnorm(10))$degrees
#' @family scaling
#' @export
nrmvec <- function(x, y) .sv("nrmvec", list(x = x, y = y))

#' Cutting lines of votes in two dimensions
#'
#' The ends of each vote's cutting line \eqn{n_1 x + n_2 y = c} across
#' the horizontal range `xlim` (or from -10 to 10 vertically when the
#' line is vertical), its midpoint and the angle of its normal: the
#' lines of a Coombs mesh (Poole 2005). The plot itself is not drawn
#' here.
#'
#' @param normals The normal vectors of the votes (votes by 2).
#' @param cuts Each vote's cutpoint \eqn{c}.
#' @param xlim The horizontal range.
#' @return A list of class `cutlns`: `ends` (votes by 4: x1, y1, x2,
#'   y2), `angles` (degrees), `mids` (votes by 2) and `nlines`.
#' @references Poole, K. T. (2005). *Spatial Models of Parliamentary
#'   Voting*. Cambridge University Press. \doi{10.1017/CBO9780511614644}
#' @examples
#' set.seed(1)
#' cutlns(matrix(rnorm(6), 3), c(0.1, -0.2, 0))$ends
#' @family scaling
#' @export
cutlns <- function(normals, cuts, xlim = c(-1, 1)) {
  .sv("cutlns", list(normals = normals, cuts = cuts, xlim = xlim))
}

#' DW-NOMINATE-style ideal points
#'
#' A deterministic fixed-point fit in the Gaussian-utility family of
#' Poole and Rosenthal (1997): from normal starts (seed 42, as
#' [set.seed()] takes it), each vote's normal vector and midpoint follow
#' the mean positions of its two sides, and each legislator moves to the
#' mean of the outcome locations (midpoint plus or minus half the normal)
#' of the sides taken, the cloud shrunk into the unit ball, for `maxit`
#' sweeps. The log-likelihood and the share classified correctly use the
#' probit of the Gaussian utility difference with \eqn{\beta = 15} and
#' equal dimension weights.
#'
#' @inheritParams optcls
#' @param maxit The sweeps.
#' @return A list of class `dwnom`: `ideal`, `weights`, `normals`, `mids`
#'   (the outcome midpoints), `cuts`, `loglik`, `gmp` and `ndim`.
#' @references Poole, K. T. and Rosenthal, H. (1997). *Congress: A
#'   Political-Economic History of Roll Call Voting*. Oxford University
#'   Press.
#' @examples
#' set.seed(1)
#' v <- matrix(rbinom(600, 1, 0.5), 20, 30)
#' dwnom(v, maxit = 20)$gmp
#' @family scaling
#' @export
dwnom <- function(votes, ndim = 2, maxit = 100) {
  .sv("dwnom", list(votes = votes, ndim = ndim, maxit = maxit))
}

#' Parametric bootstrap of ideal points
#'
#' Standard errors of ideal points by the parametric bootstrap of Lewis
#' and Poole (2004): votes are simulated from the fitted logistic
#' probabilities (\eqn{\beta = 15} times the projection minus the
#' cutpoint), absences kept, and each legislator re-estimated by 20
#' gradient steps from the fitted point plus normal noise of standard
#' deviation 0.1. Draws come from `seed`, as [set.seed()] takes it.
#'
#' @param x Fitted ideal points.
#' @param normals Fitted normal vectors (votes by dimensions).
#' @param cuts Fitted cutpoints, one per vote.
#' @param nboot The bootstrap replicates.
#' @inheritParams bamscl
#' @inheritParams optcls
#' @return A list of class `nombt`: `se` and `mean` (legislators by
#'   dimensions) and `nboot`.
#' @references Lewis, J. B. and Poole, K. T. (2004). Measuring bias and
#'   uncertainty in ideal point estimates via the parametric bootstrap.
#'   *Political Analysis*, 12(2), 105-127. \doi{10.1093/pan/mph015}
#' @examples
#' set.seed(1)
#' v <- matrix(rbinom(40, 1, 0.5), 5, 8)
#' f <- dwnom(v, maxit = 5)
#' nombt(v, f$ideal, f$normals, f$cuts, nboot = 5)$se
#' @family scaling
#' @export
nombt <- function(votes, x, normals, cuts, nboot = 100, seed = 42) {
  .sv(
    "nombt",
    list(votes = votes, x = x, normals = normals, cuts = cuts,
         nboot = nboot, seed = seed)
  )
}

#' EM estimation of binary IRT ideal points
#'
#' The EM algorithm of Imai, Lo and Olmsted (2016) for the probit model
#' \eqn{y^*_{ij} = \alpha_j + \beta_j' x_i + e_{ij}}, yea when
#' \eqn{y^*_{ij} > 0}, with priors \eqn{x_i \sim N(\mu_x, s^2_x I)} and
#' \eqn{(\alpha_j, \beta_j) \sim N(\mu_b, s^2_b I)}. The E-step replaces
#' \eqn{y^*} by its truncated-normal mean (untruncated when absent); the
#' M-step is the pair of ridge regressions; the fixed point is the
#' posterior mode. The default start is \eqn{\alpha = \beta = 0} and
#' \eqn{x} from 50 steps of orthogonal iteration on the cross-product of
#' the column-centred +1/-1 votes.
#'
#' @inheritParams optcls
#' @param maxit The most iterations.
#' @param tol The convergence threshold.
#' @param xprior The prior mean and variance of the ideal points.
#' @param bprior The prior mean and variance of the intercepts and
#'   slopes.
#' @param start `NULL`, or a list of the starting intercepts, slopes and
#'   ideal points.
#' @param conv `"cor"` (1 minus the smallest correlation of old and new
#'   values, column by column) or `"abs"` (the largest absolute change).
#' @return A list of class `irtem`: `ideal`, `disc`, `diff` (the
#'   intercepts), `loglik`, `iter` and `conv`.
#' @references Imai, K., Lo, J. and Olmsted, J. (2016). Fast estimation
#'   of ideal points with massive data. *American Political Science
#'   Review*, 110(4), 631-656. \doi{10.1017/S000305541600037X}
#' @examples
#' set.seed(1)
#' x <- rnorm(20)
#' v <- matrix(rbinom(600, 1, pnorm(outer(x, rnorm(30)))), 20)
#' cor(irtem(v)$ideal[, 1], x)
#' @family scaling
#' @export
irtem <- function(votes, ndim = 1, maxit = 500, tol = 1e-6,
                  xprior = c(0, 1), bprior = c(0, 25), start = NULL,
                  conv = "cor") {
  .sv(
    "irtem",
    list(votes = votes, ndim = ndim, maxit = maxit, tol = tol,
         xprior = xprior, bprior = bprior, start = start, conv = conv)
  )
}

#' Bootstrap of scaling positions
#'
#' Standard errors and percentile intervals of Aldrich-McKelvey stimulus
#' positions ([amscal()]) or Basic Space weights ([bbscal()], first
#' dimension, of the matrix or of its transpose) by resampling
#' respondents with replacement (Efron and Tibshirani 1993). Draws come
#' from `seed`, as [set.seed()] takes it. The sign of a Basic Space
#' dimension is arbitrary, so its replicates are best compared after
#' aligning them.
#'
#' @details
#' \strong{Resampling.} With \eqn{n} respondents (rows of `Z`), replicate
#' \eqn{b = 1, \dots, B}{b = 1, ..., B} (\eqn{B} = `nboot`) draws row
#' numbers \eqn{r_1, \dots, r_n}{r_1, ..., r_n} independently and
#' uniformly with replacement, as `sample.int(n, n, replace = TRUE)` does
#' after `set.seed(seed)` (the replicates in turn from one stream), and
#' recomputes \eqn{\hat\theta^*_b}{theta*_b}: the stimulus positions
#' `zhat` of [amscal()] (`"am"`), or the first column of the weights of
#' [bbscal()] with `ndim = 2` and `minscale = 8` on the resampled matrix
#' (`"blackbox"`) or on its transpose (`"blackbox_t"`).
#'
#' \strong{Summaries.} For each position \eqn{j},
#' \deqn{\mathrm{se}_j = \Big[\frac{1}{B - 1} \sum_b (\hat\theta^*_{bj} -
#' \bar\theta^*_j)^2\Big]^{1/2}, \quad \mathrm{mean}_j =
#' \bar\theta^*_j,}{se_j = sd_b(theta*_bj) (divisor B - 1), mean_j =
#' mean_b(theta*_bj),}
#' and `lo`, `hi` the 0.025 and 0.975 quantiles of type 7 of the
#' \eqn{\hat\theta^*_{bj}}{theta*_bj} (the percentile interval; no bias
#' correction or acceleration). The bootstrap treats respondents as
#' independent and identically distributed and is valid to the extent
#' that the scaling is a smooth function of their empirical distribution.
#' The estimate on the full data is not returned (compute it with
#' [amscal()] or [bbscal()]); `mean - estimate` estimates the bias. A
#' replicate on which the scaling fails stops the whole call. The
#' replicates are not aligned: a Basic Space dimension whose sign flips
#' between replicates inflates `se`. `nboot = 1` gives `se` `NaN`.
#'
#' @param Z A respondent-by-stimulus (or issue) matrix, `NA` for missing.
#' @param method `"am"`, `"blackbox"` or `"blackbox_t"`.
#' @param nboot The replicates; `nboot` times the positions (rows and
#'   columns of `Z`) must be at most 67108864 (2^26).
#' @inheritParams bamscl
#' @return A list of class `scboot`: `se`, `mean`, `lo`, `hi` (2.5% and
#'   97.5%) and `nboot`.
#' @references Efron, B. and Tibshirani, R. J. (1993). *An Introduction to
#'   the Bootstrap*. Chapman & Hall.
#' @examples
#' set.seed(1)
#' Z <- matrix(rnorm(100), 20, 5) + rep(1:5, each = 20)
#' scboot(Z, nboot = 10)$se
#' @family scaling
#' @export
scboot <- function(Z, method = "am", nboot = 200, seed = 42) {
  .sv("scboot", list(Z = Z, method = method, nboot = nboot, seed = seed))
}

#' Wordfish: positions from word counts
#'
#' The Poisson scaling model of Slapin and Proksch (2008),
#' \eqn{y_{ij} \sim \mathrm{Poisson}(\exp(\psi_i + \alpha_j + \beta_j
#' \omega_i))}, for documents (judgments, briefs, platforms) by their
#' word counts: alternating Newton steps on the document positions
#' \eqn{\omega} (standardised after each sweep, the word parameters
#' adjusted to keep the linear predictor) and on the word parameters,
#' from normal starts (seed 42, as [set.seed()] takes it), until the
#' positions change by a relative `tol`. The sign of the scale is
#' arbitrary.
#'
#' @param dtm A document-by-term matrix of counts.
#' @inheritParams ordocl
#' @param tol The convergence tolerance.
#' @return A list of class `wrdfsh`: `pos` (\eqn{\omega}), `beta`,
#'   `alpha`, `psi`, `loglik` and `iter`.
#' @references Slapin, J. B. and Proksch, S.-O. (2008). A scaling model
#'   for estimating time-series party positions from texts. *American
#'   Journal of Political Science*, 52(3), 705-722.
#'   \doi{10.1111/j.1540-5907.2008.00338.x}
#' @examples
#' set.seed(1)
#' wrdfsh(matrix(rpois(600, 5), 20), maxit = 20)$pos
#' @family scaling
#' @export
wrdfsh <- function(dtm, maxit = 100, tol = 1e-6) {
  .sv("wrdfsh", list(dtm = dtm, maxit = maxit, tol = tol))
}

#' Calls the survey kernel `fn` on `args` and classes the result.
#' @noRd
.sv <- function(fn, args, cls = "svfit") {
  args <- lapply(args, function(a) if (is.data.frame(a)) as.matrix(a) else a)
  r <- .Call(C_clab_r_svk, fn, args)
  class(r) <- c(fn, cls)
  r
}
