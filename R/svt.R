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
#' @details
#' \strong{Notation.} Legislators \eqn{i, j = 1, \dots, n}{i, j = 1, ...,
#' n}, votes \eqn{k = 1, \dots, m}{k = 1, ..., m}, \eqn{x_{ik}} the vote
#' of \eqn{i} on \eqn{k}, missing for an absence.
#'
#' \strong{Algorithm.} One pass over the pairs and votes, \eqn{O(n^2
#' m)}{O(n^2 m)}; exact counts.
#'
#' \strong{Assumptions.} None of a model: agreement is a share of these
#' votes; pairs with few common votes have noisy agreements, and the
#' agenda (which cases are decided) shapes every value.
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' [1, z_i]} and \eqn{P_i} the projection onto its columns, \eqn{\hat z}{z_hat}
#' is the
#' eigenvector of \eqn{\sum_i (I - P_i)}{sum_i (I - P_i)} with the smallest
#' eigenvalue orthogonal
#' to the constant. Respondents with a missing placement, or who place every
#' stimulus at the same point, are left out of that sum. The positions
#' are standardised to mean 0 and standard deviation 1, the first
#' stimulus on the left. The respondent intercepts and slopes are each
#' respondent's least-squares regression of the placements on those
#' positions (defined with two placements or more; a slope of zero is
#' set to 1e-10).
#'
#' @details
#' \strong{Notation.} Respondents \eqn{i = 1, \dots, n}{i = 1, ..., n},
#' stimuli \eqn{j = 1, \dots, J}{j = 1, ..., J}, \eqn{z_i} the vector of
#' respondent \eqn{i}'s placements, \eqn{a_i}, \eqn{b_i} the intercept
#' (`alpha`) and slope (`beta`), \eqn{\hat z}{zhat} the positions.
#'
#' \strong{Algorithm.} The \eqn{J \times J}{J x J} matrix \eqn{\sum_i (I -
#' P_i)}{sum_i (I - P_i)} is accumulated over the complete respondents
#' and eigen-decomposed; the eigenvector of the smallest eigenvalue
#' orthogonal to the constant is standardised and signed; each
#' respondent's \eqn{(a_i, b_i)} is then a least-squares line, no
#' iteration.
#'
#' \strong{Assumptions.} Every respondent sees the same positions up to a
#' linear distortion, with errors of equal variance across stimuli; the
#' solution is the least-squares one, with no standard error (see
#' [scboot()] or [bamscl()]).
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' J_n c' + E_0}{X_0 = Psi W' + J_n c' + E_0} over the observed cells. Each
#' dimension starts from the
#' sign-corrected respondent means (column polarities from the pairwise
#' correlations) and is refined by four alternating least-squares sweeps
#' on the residuals of the earlier dimensions; up to five joint sweeps
#' follow, stopping once the two half-step error sums of squares differ
#' by less than 0.01; the fitted \eqn{\Psi W'}{Psi W'} is then re-expressed by
#' its singular value decomposition, \eqn{\Psi = U D^{1/2}}{Psi = U D^(1/2)},
#' \eqn{W = V
#' D^{1/2}}. Respondents with fewer than `minscale` responses are not
#' scaled. The sign of each dimension is arbitrary.
#'
#' @details
#' \strong{Notation.} Respondents \eqn{i = 1, \dots, n}{i = 1, ..., n},
#' issues \eqn{j = 1, \dots, m}{j = 1, ..., m}, \eqn{X_0} the observed
#' cells, \eqn{\Psi}{Psi} (\eqn{n \times d}{n x d}) the positions,
#' \eqn{W} (\eqn{m \times d}{m x d}) the weights, \eqn{c} the issue
#' intercepts, \eqn{J_n} a column of ones.
#'
#' \strong{Algorithm.} The alternating least-squares sweeps and their
#' stopping rule described above (at most four sweeps per dimension and
#' five joint sweeps, the joint ones stopping when the error sums of
#' squares of two half-steps differ by less than 0.01), then the singular
#' value decomposition; a fixed amount of work, not a minimisation run to
#' convergence.
#'
#' \strong{Assumptions.} A common low-dimensional space underlies the
#' issues, each issue a linear function of it plus independent error;
#' missing responses missing at random. The dimensions are defined up to
#' sign (and rotation within the space); no standard errors.
#'
#' @param X A respondent-by-issue matrix of responses, `NA` for missing.
#' @param ndim The number of dimensions (at most one fewer than the
#'   issues and than the scaled respondents). Default 2.
#' @param minscale The fewest responses a respondent needs to be scaled
#'   (capped at the number of issues). Default 8.
#' @return A list of class `bbscal`: `ideal` (respondents by dimensions,
#'   `NA` rows for those not scaled), `weights` (issues by dimensions),
#'   `eigen` and `singular` (of the fitted \eqn{\Psi W'}{Psi W'}), `fit`
#'   (\eqn{1 - SSE/SS}, SS about the grand mean of the observed cells), `cmeans`
#'   (the issue intercepts \eqn{c}) and `ndim`.
#' @references Poole, K. T. (1998). Recovering a basic space from a set of
#'   issue scales. *American Journal of Political Science*, 42(3),
#'   954-993. \doi{10.2307/2991737}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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

#' Ideal points from binary votes by a classification-error heuristic
#'
#' Places legislators and votes in `ndim` dimensions so that each vote is
#' split by one cutting plane, and reports the number of votes the planes
#' misclassify. The criterion is the total classification error defined
#' below (the criterion of Poole's (2000) nonparametric unfolding); the
#' search is a heuristic of averaging steps, not Poole's algorithm, and it
#' has no optimality guarantee: on small tables it often stops above the
#' fewest errors possible (see Details for measured gaps). Each vote's
#' cutting direction is the unit-length difference of the mean positions
#' of its yea and nay voters, each legislator moves to the mean of the
#' directions of the sides taken, for `maxit` sweeps from each of `nstart`
#' random starts; the start with the fewest classification errors is
#' kept. A vote is split at the point of its direction that misclassifies
#' fewest of its voters, either side voting yea, so no vote has more
#' errors than voting with the majority.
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
#' out of \eqn{J_i} in the mean, and a legislator with no such vote is
#' put at the origin.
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
#' the fewest errors is returned. The split points are not returned.
#'
#' \strong{The criterion and the gap.} The quantity the result is judged
#' by is
#' \deqn{E(X) = \sum_j \min_{n_j, c_j, \pm} \operatorname{card}\{i \in
#' Y_j \cup N_j : i \text{ on the wrong side of } x^\top n_j =
#' c_j\},}{E(X) = sum over j of the fewest voters of j on the wrong side
#' of a plane x' n_j = c_j,}
#' minimised over the planes for fixed ideal points; `errors` is
#' \eqn{E(X)} at the returned points with the directions \eqn{n_j} of the
#' last sweep (only the split point \eqn{c_j} and the side are optimised
#' for them). The sweeps do not minimise \eqn{E} directly (they neither
#' search over \eqn{n_j} for fewest errors nor move a legislator to the
#' region of fewest errors given the planes), so the result is a heuristic
#' with no guarantee of the minimum of \eqn{E}. Measured on 100 random
#' 6 by 8 tables of yea/nay with \eqn{d = 1} and the default `maxit` and
#' `nstart` (the minimum found exhaustively over all 720 orderings of the
#' legislators, which in one dimension fix \eqn{E}), the result reached
#' the minimum in 23 of 100 tables and was 1, 2 and 3 errors above it in
#' 41, 32 and 4; on 50 tables generated without error by one-dimensional
#' cut points it found 0 errors every time. Treat `errors` and `pre` as
#' those of this configuration, not of the best one.
#' The sign and rotation of the space are not fixed. Cost
#' \eqn{O(\mathrm{nstart} \cdot \mathrm{maxit} \cdot n m d)}{O(nstart
#' maxit n m d)}.
#'
#' \strong{Assumptions.} Votes are perfect spatial choices up to
#' classification errors (no error model, no probabilities); the
#' heuristic finds a good, not necessarily the best, classification, and
#' the space is identified only up to rotation and reflection.
#'
#' @param votes A legislator-by-vote matrix: 1 yea, 0 nay, `NA` absent.
#' @param ndim The number of dimensions; `ndim` times the points scaled
#'   must be at most 67108864 (2^26). Default 1.
#' @param maxit The sweeps per start (default 500).
#' @param nstart The random starts (default 10).
#' @param seed The seed of the starts, as [set.seed()] takes it (default 42).
#' @return A list of class `optcls`: `ideal`, `normals` (votes by
#'   dimensions), `pre` (the proportional reduction in error), `errors`,
#'   `null` (the errors of voting with the majority on every vote) and
#'   `ndim`.
#' @references Poole, K. T. (2000). Nonparametric unfolding of binary
#'   choice data. *Political Analysis*, 8(3), 211-237.
#'   \doi{10.1093/oxfordjournals.pan.a029814}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} \eqn{D = (d_{ij})}{D = (d_ij)} an \eqn{n \times
#' n}{n x n} symmetric matrix, \eqn{D^{(2)} = (d_{ij}^2)}{D^(2) = (d_ij^2)},
#' \eqn{H} the centring matrix, \eqn{1} a column of ones.
#'
#' \strong{Algorithm.} Closed form: \eqn{B_{ij} = -\tfrac12 (d^2_{ij} -
#' \bar d^2_{i\cdot} - \bar d^2_{\cdot j} + \bar d^2_{\cdot\cdot})}{B_ij =
#' -(1/2) (d_ij^2 - row mean - column mean + grand mean)}, \eqn{O(n^2)}.
#'
#' \strong{Assumptions.} None; \eqn{B} is positive semidefinite exactly
#' when \eqn{D} is a Euclidean distance matrix.
#'
#' @param D A symmetric matrix of distances.
#' @return A list of class `dblctr` with the matrix `B`.
#' @references Torgerson, W. S. (1952). Multidimensional scaling: I.
#'   Theory and method. *Psychometrika*, 17(4), 401-419.
#'   \doi{10.1007/BF02288916}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' D <- as.matrix(dist(cbind(c(0, 1, 3, 4), c(0, 1, 0, 2))))
#' dblctr(D)$B
#' @family scaling
#' @export
dblctr <- function(D) .sv("dblctr", list(D = D))

#' Classical (metric) multidimensional scaling
#'
#' Torgerson scaling: the leading eigenvectors of the double-centred
#' squared distances ([dblctr()]), each scaled by the square root of its
#' eigenvalue (negative ones set to 0), as Borg and Groenen (2005, chapter
#' 12, section 12.1, pp. 261-263) construct it: with \eqn{\Delta^{(2)}}{D2}
#' the squared dissimilarities and \eqn{J = I - n^{-1} 1 1^\top}{J = I -
#' 11'/n}, \eqn{B = -\tfrac12 J \Delta^{(2)} J = Q \Lambda Q^\top}{B =
#' -(1/2) J D2 J = Q L Q'} and \eqn{X = Q_+ \Lambda_+^{1/2}}{X = Q+ L+^(1/2)}
#' on the first `ndim` eigenvalues. Classical scaling minimises strain,
#' \eqn{\lVert B - X X^\top \rVert^2}{||B - XX'||^2} (Groenen and Borg,
#' "Past, present, and future of multidimensional scaling", section
#' 7.3.1), not stress; the two summaries below describe the result.
#'
#' `fit` is Mardia's criterion, the kept positive eigenvalues over the
#' sum of all absolute ones,
#' \deqn{\mathrm{fit} = \frac{\sum_{k \le d} \max(\lambda_k, 0)}{\sum_k
#' |\lambda_k|},}{fit = sum_(k <= d) max(lambda_k, 0) / sum_k |lambda_k|,}
#' the first `GOF` of [stats::cmdscale()] when the kept eigenvalues are
#' positive.
#'
#' `stress` is the square root of the normalised stress of Borg and
#' Groenen (2005, section 11.1, eq. 11.1, p. 248),
#' \deqn{\sigma_n(X) = \frac{\sum_{i<j} w_{ij} (\delta_{ij} -
#' d_{ij}(X))^2}{\sum_{i<j} w_{ij} \delta_{ij}^2}, \qquad \mathrm{stress} =
#' \sqrt{\sigma_n(X)},}{sigma_n(X) = sum_(i<j) w_ij (delta_ij - d_ij(X))^2
#' / sum_(i<j) w_ij delta_ij^2, stress = sqrt(sigma_n(X)),}
#' with weights \eqn{w_{ij} = 1}{w_ij = 1} for \eqn{\delta_{ij} > 0}{delta_ij
#' > 0} and 0 otherwise (a pair of dissimilarity 0 is left out of both
#' sums), \eqn{d_{ij}(X)} the Euclidean distances of the coordinates.
#' The book defines three measures: raw stress \eqn{\sigma_r(X) = \sum
#' (\delta_{ij} - d_{ij}(X))^2}{sigma_r = sum (delta_ij - d_ij)^2} (section
#' 3.2, eq. 3.9, p. 42, there with transformed proximities
#' \eqn{f(p_{ij})}), normalised stress \eqn{\sigma_n}{sigma_n} above
#' (no square root is taken in the book), and Kruskal's Stress-1,
#' \eqn{\sigma_1 = \sqrt{\sigma_r / \sum d_{ij}^2(X)}}{sigma_1 =
#' sqrt(sigma_r / sum d_ij(X)^2)} (eq. 3.11, p. 42), normalised by the
#' fitted distances. The value returned is \eqn{\sqrt{\sigma_n}}{sqrt(sigma_n)}
#' at the classical solution, which is not a minimum of stress, so the
#' identity \eqn{\sigma_1^2 = \sigma_n}{sigma_1^2 = sigma_n} that holds at
#' a minimum after rescaling (section 11.1, pp. 249-250) does not apply
#' and `stress` is not Stress-1.
#' The sign of each \eqn{u_k} is fixed so that its entry of largest
#' absolute value (the first such) is positive. If \eqn{\delta}{delta} is
#' a Euclidean distance matrix of a configuration in \eqn{d} dimensions,
#' \eqn{X} reproduces it up to a rotation and translation and the stress
#' is 0. The coordinates equal `stats::cmdscale(D, k = ndim)` up to the
#' sign of each column. The eigen-decomposition is \eqn{O(n^3)}.
#'
#' \strong{Notation and assumptions.} The symbols are those of the
#' display above. Classical scaling assumes the dissimilarities are (or
#' are close to) Euclidean distances; it is exact for Euclidean input and
#' otherwise a least-squares fit to \eqn{B}, not to the dissimilarities.
#'
#' \strong{Algorithm.} Closed form: one symmetric eigen-decomposition of
#' \eqn{B}, no iteration.
#'
#' @inheritParams dblctr
#' @param ndim The number of dimensions (default 2).
#' @return A list of class `cmdsf`: `coords`, `eigen` (the first `ndim`
#'   eigenvalues), `stress`, `fit`, `B` and `ev` (every eigenvalue of `B`,
#'   decreasing: negative ones show that `D` is not Euclidean, Borg and
#'   Groenen 2005, section 12.2; [addcst()] gives the constant that removes
#'   them).
#' @references Torgerson, W. S. (1952). Multidimensional scaling: I.
#'   Theory and method. *Psychometrika*, 17(4), 401-419.
#'   \doi{10.1007/BF02288916}
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
#'   Scaling: Theory and Applications*, 2nd ed. Springer.
#'   \doi{10.1007/0-387-28981-X}
#'
#'   Mardia, K. V. (1978). Some properties of classical
#'   multi-dimensional scaling. *Communications in Statistics - Theory and
#'   Methods*, 7(13), 1233-1241. \doi{10.1080/03610927808827707}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' D <- as.matrix(dist(matrix(rnorm(40), 10)))
#' cmdsf(D)$fit
#' @family scaling
#' @export
cmdsf <- function(D, ndim = 2) .sv("cmdsf", list(D = D, ndim = ndim))

#' SMACOF stress minimisation
#'
#' Metric scaling by majorisation (de Leeuw 1977): each step is the
#' Guttman transform \eqn{X \leftarrow V^{+} B(X) X}{X <- V^(+) B(X) X} with
#' \eqn{V =
#' \mathrm{diag}(W 1) - W}{V = diag(W 1) - W}, until the raw stress
#' \eqn{\frac{1}{2} \sum
#' w_{ij} (d_{ij} - \delta_{ij})^2}{(1 / 2) sum w_ij (d_ij - delta_ij)^2}
#' changes by less than `tol`.
#'
#' @details
#' \strong{Notation.} Dissimilarities \eqn{\delta_{ij}}{delta_ij} of
#' \eqn{n} objects, weights \eqn{w_{ij}} (1 without `w`), \eqn{X} the
#' \eqn{n \times d}{n x d} configuration and \eqn{d_{ij}(X)} its
#' distances; \eqn{B(X)_{ij} = -w_{ij} \delta_{ij} / d_{ij}(X)}{B(X)_ij =
#' -w_ij delta_ij / d_ij(X)} for \eqn{i \ne j}{i != j} and \eqn{d_{ij} >
#' 0}, \eqn{B_{ii} = -\sum_{j \ne i} B_{ij}}{B_ii = -sum_(j != i) B_ij}.
#'
#' \strong{Algorithm.} From the start, Guttman transforms with \eqn{V^{+}}
#' the pseudo-inverse of \eqn{V} (eigenvalues at the tolerance of
#' Armadillo's `pinv()`: \eqn{n \max \sigma \epsilon}{n max(sigma) eps});
#' the stress never increases (majorisation); the loop stops when the
#' stress decreases by less than `tol` or after `maxit` steps.
#'
#' \strong{Assumptions.} A local minimum from one start; the solution is
#' defined up to rotation, reflection and translation.
#'
#' @param D A symmetric matrix of dissimilarities.
#' @inheritParams optcls
#' @param ndim The number of dimensions (default 2).
#' @param maxit The most steps (default 300).
#' @param tol The convergence tolerance on the change in stress (default 1e-6).
#' @param w `NULL` for equal weights, or a matrix of weights.
#' @param init `NULL` for a random start (normal, from `seed` as
#'   [set.seed()] takes it), or a starting configuration.
#' @param cons `NULL`, or an n by q matrix \eqn{E} of external variables:
#'   the configuration is restricted to \eqn{X = E C} (confirmatory MDS).
#' @param nstart The number of starts; the lowest stress is kept (default 1).
#' @param p The Minkowski exponent, \eqn{p \ge 1}{p >= 1} (2 is
#'   Euclidean, 1 city block, `Inf` the dominance metric). Default 2.
#' @param smooth The number \eqn{R} of distance-smoothing stages run
#'   before the fit (Groenen, Heiser and Meulman 1999); 0 (the default)
#'   for none, 20 as in their experiments.
#' @param seed The seed of the random starts, as [set.seed()] takes it
#'   (default 42).
#' @details
#' \strong{Options.} With `cons`, `p` other than 2 or `nstart` above 1 the
#' fit is the majorisation of De Leeuw and Heiser (1980) and Groenen,
#' Mathar and Heiser (1995), as Borg and Groenen (2005, sections 10.3, 13.4
#' and 17.2) present it. With \eqn{d_{ij}(X) = (\sum_s |x_{is} -
#' x_{js}|^p)^{1/p}}{d_ij(X) = (sum_s |x_is - x_js|^p)^(1/p)}, the raw stress
#' \eqn{\sigma_r(X) = \sum_{i<j} w_{ij} (\delta_{ij} - d_{ij}(X))^2}{sigma_r(X)
#' = sum_(i<j) w_ij (delta_ij - d_ij(X))^2} is majorised at the current
#' \eqn{Z} by \deqn{\tau(X, Z) = \eta_\delta^2 + \sum_s x_s^\top A_s x_s - 2
#' \sum_s x_s^\top g_s,}{tau(X, Z) = eta_delta^2 + sum_s x_s' A_s x_s - 2
#' sum_s x_s' g_s,} \eqn{A_s} the weighted Laplacian of \eqn{a_{ijs} =
#' |z_{is} - z_{js}|^{p-2} d_{ij}(Z)^{2-p}}{a_ijs = |z_is - z_js|^(p-2)
#' d_ij(Z)^(2-p)} (by Hoelder, \eqn{d_{ij}(X)^2 \le \sum_s a_{ijs} (x_{is} -
#' x_{js})^2}{d_ij(X)^2 <= sum_s a_ijs (x_is - x_js)^2}) and \eqn{g_{is} =
#' \sum_j w_{ij} \delta_{ij} \mathrm{sign}(z_{is} - z_{js}) |z_{is} -
#' z_{js}|^{p-1} / d_{ij}(Z)^{p-1}}{g_is = sum_j w_ij delta_ij sign(z_is -
#' z_js) |z_is - z_js|^(p-1) / d_ij(Z)^(p-1)} (the supporting hyperplane of
#' the norm at Z). Each step takes \eqn{x_s = (A_s + 11^\top/n)^{-1} g_s}{x_s
#' = (A_s + 11'/n)^-1 g_s}; at \eqn{p = 2}, \eqn{A_s = V} and this is the
#' Guttman transform. Coordinate differences below \eqn{10^{-10}} times the
#' largest dissimilarity enter \eqn{a_{ijs}} as that bound (the bound stays
#' valid). With `cons`, \eqn{E} is column-centred (a constant column is
#' refused: it moves no point) and each step takes \eqn{c_s = (E^\top A_s
#' E)^{+} E^\top g_s}{c_s = (E' A_s E)^+ E' g_s}, \eqn{x_s = E c_s}: the
#' minimum of \eqn{\tau}{tau} over \eqn{X = E C} (Borg and Groenen 2005, eq.
#' 10.3), the start projected onto \eqn{X = E C}. Stress never increases.
#' At \eqn{p = 2} the result splits the raw stress (eq. 10.2) into
#' `lackfit` \eqn{= \eta_\delta^2 - \mathrm{tr}\,\bar X^\top V \bar X}{=
#' eta_delta^2 - tr Xb'V Xb} and `lackcon` \eqn{= \mathrm{tr}(X - \bar
#' X)^\top V (X - \bar X)}{= tr (X - Xb)'V(X - Xb)}, \eqn{\bar X}{Xb} the
#' Guttman transform of the solution. Each start is a normal configuration
#' drawn from `seed` (the first is `init` when given); `starts` holds the
#' stress of each, `nlocal` the number of distinct values (relative
#' \eqn{10^{-6}}) and `nexp` the estimate \eqn{n_m (n_s - 1) / (n_s - n_m -
#' 2)}{nm (ns - 1) / (ns - nm - 2)} of the number of local minima (Boender
#' 1984; Borg and Groenen 2005, eq. 13.1), `NA` unless \eqn{n_s > n_m +
#' 2}{ns > nm + 2}. Ordinal transformations in this form are not done
#' (see [nmdsf()]).
#' @section Exponents above 2 and the dominance metric:
#' For \eqn{2 < p < \infty}{2 < p < Inf} the Hessian of \eqn{d^2(t) =
#' (\sum_s |t_s|^p)^{2/p}}{d^2(t) = (sum_s |t_s|^p)^(2/p)} has largest
#' eigenvalue at most \eqn{2(p - 1)}{2 (p - 1)} (Groenen, Heiser and
#' Meulman 1999, sec. 3.2; the bound used follows from the two-point
#' inequality of Bonami 1970, Théorème 3, p. 376, and Gross 1975, Theorem
#' 3, p. 1068, and the 2-uniform smoothness of Ball, Carlen and Lieb
#' 1994, Theorem 1, p. 465), so with \eqn{u = z_i - z_j}{u = z_i - z_j}
#' \deqn{d_{ij}^2(X) \le (p - 1) \sum_s t_s^2 - 2 \sum_s t_s u_s \Big(p -
#' 1 - \frac{|u_s|^{p-2}}{d_{ij}^{p-2}(Z)}\Big) + c_{ij}}{d_ij^2(X) <= (p -
#' 1) sum_s t_s^2 - 2 sum_s t_s u_s (p - 1 - |u_s|^(p-2) / d_ij(Z)^(p-2)) +
#' c_ij}
#' (their eq. 11 with \eqn{a = \lambda/2}{a = lambda/2}), \eqn{t_s = x_{is}
#' - x_{js}}{t_s = x_is - x_js}. For \eqn{p = \infty}{p = Inf}, with
#' \eqn{v_1 \ge v_2}{v1 >= v2} the two largest \eqn{|u_s|}{|u_s|} (the first
#' on dimension \eqn{\phi_1}{phi1}), \eqn{a = v_1/(v_1 - v_2)}{a = v1 / (v1
#' - v2)} and
#' \deqn{d_{ij}^2(X) \le a \sum_s t_s^2 - 2 a \Big(\sum_{s \ne \phi_1} t_s
#' u_s + t_{\phi_1} v_2 \operatorname{sign}(u_{\phi_1})\Big) + c_{ij}}{d_ij^2(X)
#' <= a sum_s t_s^2 - 2 a (sum_(s != phi1) t_s u_s + t_phi1 v2
#' sign(u_phi1)) + c_ij}
#' (eq. 12), which touches \eqn{d^2}{d^2} at \eqn{u}{u} and at \eqn{u}{u}
#' with its two largest entries swapped; it is a valid bound for every
#' \eqn{t}{t}. When \eqn{v_1 - v_2}{v1 - v2} is below \eqn{g = 10^{-3} \max_s
#' |u_s|}{g = 1e-3 max_s |u_s|} (plus the tiny bound above), \eqn{v_1}{v1} is
#' replaced by \eqn{v_2 + g}{v2 + g}: the bound is then tight at that point
#' instead of \eqn{u}{u} (the paper adds a small constant the same way), so a
#' step may raise stress slightly; the lowest stress met is returned. The
#' term \eqn{-d_{ij}(X)}{-d_ij(X)} is bounded by its supporting hyperplane
#' (eq. 9: \eqn{-\sum_s t_s \operatorname{sign}(u_s)
#' |u_s|^{p-1}/d_{ij}^{p-1}(Z)}{-sum_s t_s sign(u_s) |u_s|^(p-1) /
#' d_ij(Z)^(p-1)}; for \eqn{p = \infty}{p = Inf} the term
#' \eqn{-t_{\phi_1}\operatorname{sign}(u_{\phi_1})}{-t_phi1 sign(u_phi1)}).
#' The update is as above, \eqn{x_s = (A_s + 11^\top/n)^{-1} g_s}{x_s = (A_s
#' + 11'/n)^-1 g_s} (their eq. 18).
#' @section Distance smoothing:
#' With `smooth` \eqn{= R > 0}{= R > 0} each absolute coordinate difference
#' is replaced by the smoother (Groenen, Heiser and Meulman 1999, eq. 5)
#' \deqn{h_\varepsilon(t) = \begin{cases} t^2/(2\varepsilon) +
#' \varepsilon/2, & |t| < \varepsilon \\ |t|, & |t| \ge \varepsilon
#' \end{cases}}{h_e(t) = t^2 / (2 e) + e / 2 if |t| < e, |t| otherwise}
#' so that \eqn{d_{ij}(X \mid \varepsilon) = (\sum_s
#' h_\varepsilon^p(x_{is} - x_{js}))^{1/p}}{d_ij(X | e) = (sum_s h_e(x_is -
#' x_js)^p)^(1/p)} (eq. 7) and the smoothed stress \eqn{\sum_{i<j} w_{ij}
#' (\delta_{ij} - d_{ij}(X \mid \varepsilon))^2}{sum w_ij (delta_ij - d_ij(X
#' | e))^2} (eq. 8) has fewer local minima for large \eqn{\varepsilon}{e}.
#' Stage \eqn{r = 1, \dots, R}{r = 1, ..., R} minimises it with
#' \eqn{\varepsilon_r = \varepsilon_0 (R - r + 1)/R}{e_r = e0 (R - r + 1) /
#' R} from the previous stage's solution, and the ordinary fit follows from
#' the last. \eqn{\varepsilon_0 = 0.6922 \sqrt{p} \max_i \sum_j w_{ij}
#' \delta_{ij} / \sum_j w_{ij}}{e0 = 0.6922 sqrt(p) max_i sum_j w_ij
#' delta_ij / sum_j w_ij}, at most \eqn{\varepsilon_{\max} = 2 m^{-1/p}
#' \max \delta_{ij}}{e_max = 2 m^(-1/p) max delta_ij} (\eqn{m}{m} = `ndim`;
#' for \eqn{p = \infty}{p = Inf}, \eqn{\varepsilon_{\max}}{e_max}), the
#' paper's choice. Each stage is a majorisation (Appendix C): the bounds
#' above are applied to \eqn{v_s = h_\varepsilon(u_s)}{v_s = h_e(u_s)} in
#' place of \eqn{|u_s|}{|u_s|} (Hoelder for \eqn{p \le 2}{p <= 2}), then
#' \eqn{h_\varepsilon^2(t) \le 2t^2 - 2t(2u - h_\varepsilon(u)
#' h_\varepsilon'(u)) + c}{h_e(t)^2 <= 2 t^2 - 2 t (2 u - h_e(u) h_e'(u)) +
#' c} (the second derivative of \eqn{h_\varepsilon^2}{h_e^2} is at most 4)
#' and \eqn{-h_\varepsilon(t) \le -t h_\varepsilon'(u) + c}{-h_e(t) <= -t
#' h_e'(u) + c} (convexity); for \eqn{p = \infty}{p = Inf} the gap repair
#' uses \eqn{g = \varepsilon}{g = e} (Appendix C). The constants are the
#' tight ones (\eqn{p - 1}{p - 1} and 2; the paper writes \eqn{\lambda}{lambda}
#' and \eqn{\kappa}{kappa}, twice as large, in Appendix C), which give the
#' same fixed points with larger steps. `stress` and
#' `iter` are those of the final, unsmoothed fit. Smoothing raises the
#' chance of the global minimum; it does not guarantee it: for the
#' dominance metric on a five-object example in the tests, 100 smoothed
#' starts end at stress 0.304 (100 plain starts: 0.379) while the global
#' minimum, 0.098, which the iteration keeps once near it, has a narrow
#' basin. The paper reports the same for this metric (section 5.2: with
#' the dominance distance smoothing did worse than KYST, which approximates
#' it by \eqn{p = 21}{p = 21}); here no \eqn{\varepsilon_0}{e0} from 0.08
#' to 1 times \eqn{\varepsilon_{\max}}{e_max} (`eps0`) changes it, while
#' smoothing with `p = 21` and refining with `p = Inf` from that solution
#' (`init`) reaches 0.098: a remedy in the spirit of their remark, not a
#' method of the paper.
#' @section Faster updates:
#' `upd = "bound"` replaces the solve of \eqn{x_s = (A_s +
#' 11^\top/n)^{-1} g_s}{x_s = (A_s + 11'/n)^-1 g_s} by one more
#' majorisation (their Appendix B, eqs. 19-22): with \eqn{\lambda = 2
#' \max_i a_{ii}}{lambda = 2 max_i a_ii}, an upper bound of the largest
#' eigenvalue of \eqn{A_s}{A_s} by Gerschgorin's theorem, \deqn{x_s =
#' \lambda^{-1}\big(g_s + (\lambda I - A_s) y_s\big),}{x_s = (g_s +
#' (lambda I - A_s) y_s) / lambda,} \eqn{y_s}{y_s} the current coordinates:
#' no linear system, more iterations, stress still non-increasing. `"auto"`
#' takes it when \eqn{n > 50}{n > 50}, as their algorithm does. `relax =
#' TRUE` tries the relaxed update \eqn{2X^+ - Y}{2 X+ - Y} (De Leeuw and
#' Heiser 1980) at each step and keeps it when its stress is the lower (so
#' the descent property is kept). Neither applies with `cons`. `eps0` sets
#' \eqn{\varepsilon_0}{e0} of the smoothing schedule in place of the rule
#' above.
#' @param eps0 `NULL` (the default: the rule above) or the first
#'   smoothing value \eqn{\varepsilon_0}{e0} (with `smooth`).
#' @param upd `"exact"`, `"bound"` (their eq. 22) or `"auto"` (eq. 22 when
#'   \eqn{n > 50}{n > 50}). Default `"exact"`.
#' @param relax `TRUE` to try the relaxed update \eqn{2X^+ - Y}{2 X+ - Y}
#'   (default `FALSE`).
#' @return A list of class `smacf`: `coords`, `stress` (raw stress), `iter`
#'   and `conv`; with the options also `p` (and `smooth` and the
#'   \eqn{\varepsilon_0}{e0} used, `eps0`, when above 0), with `cons` `C` (and
#'   at
#'   \eqn{p = 2} `lackfit` and `lackcon`), with `nstart > 1` `starts`,
#'   `nlocal` and `nexp`.
#' @references de Leeuw, J. (1977). Applications of convex analysis to
#'   multidimensional scaling. In J. R. Barra, F. Brodeau, G. Romier and
#'   B. Van Cutsem (eds.), *Recent Developments in Statistics*, 133-146.
#'   North-Holland, Amsterdam. Reprinted (2005), UCLA Department of
#'   Statistics Papers, <https://escholarship.org/uc/item/7wg0k7xq>.
#'
#'   Ball, K., Carlen, E. A. and Lieb, E. H. (1994). Sharp uniform
#'   convexity and smoothness inequalities for trace norms. *Inventiones
#'   Mathematicae*, 115(1), 463-482. \doi{10.1007/BF01231769}
#'
#'   Bonami, A. (1970). \enc{Étude}{Etude} des coefficients de Fourier des
#'   fonctions de \eqn{L^p(G)}{L^p(G)}. *Annales de l'Institut Fourier*,
#'   20(2), 335-402. \doi{10.5802/aif.357}
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
#'   Scaling*, 2nd ed. Springer. \doi{10.1007/0-387-28981-X}
#'
#'   De Leeuw, J. and Heiser, W. J. (1980). Multidimensional scaling with
#'   restrictions on the configuration. In P. R. Krishnaiah (ed.),
#'   *Multivariate Analysis*, Vol. V, 501-522. North-Holland.
#'
#'   Groenen, P. J. F., Mathar, R. and Heiser, W. J. (1995). The
#'   majorization approach to multidimensional scaling for Minkowski
#'   distances. *Journal of Classification*, 12(1), 3-19.
#'   \doi{10.1007/bf01202265}
#'
#'   Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#'   optimization in least-squares multidimensional scaling by distance
#'   smoothing. *Journal of Classification*, 16(2), 225-254.
#'   \doi{10.1007/s003579900055}
#'
#'   Gross, L. (1975). Logarithmic Sobolev inequalities. *American Journal
#'   of Mathematics*, 97(4), 1061-1083. \doi{10.2307/2373688}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' D <- as.matrix(dist(matrix(rnorm(40), 10)))
#' smacf(D)$stress
#' # confirmatory: coordinates linear in two external scales
#' E <- matrix(rnorm(20), 10)
#' smacf(D, cons = E)$C
#' smacf(D, p = 1, nstart = 3)$starts
#' smacf(D, p = Inf, smooth = 5)$stress
#' @family scaling
#' @export
smacf <- function(D, ndim = 2, maxit = 300, tol = 1e-6, w = NULL,
                  init = NULL, cons = NULL, nstart = 1, p = 2, seed = 42,
                  smooth = 0, eps0 = NULL, upd = "exact", relax = FALSE) {
  .sv(
    "smacf",
    list(D = D, ndim = ndim, maxit = maxit, tol = tol, w = w, init = init,
         cons = cons, nstart = nstart, p = p, seed = seed, smooth = smooth,
         eps0 = eps0, upd = upd, relax = relax)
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
#' \strong{Notation.} Dissimilarities \eqn{\delta_{ij}}{delta_ij}, \eqn{i < j},
#' of
#' \eqn{n} objects (only the upper triangle of `D` is read); the
#' \eqn{P = n(n - 1)/2}{P = n (n - 1) / 2} pairs ordered by increasing
#' \eqn{\delta}{delta}, ties kept in the order of the pairs (column by column of
#' the upper triangle); \eqn{X} the \eqn{n \times d}{n x d} configuration
#' and \eqn{d_{ij}(X)} its Euclidean distances.
#'
#' \strong{Step.} With \eqn{X^{(0)}} = `matrix(rnorm(n * ndim), n)` after
#' `set.seed(42)`, step \eqn{t} computes the disparities
#' \eqn{\hat d = \mathrm{PAVA}(d(X^{(t)}))}{dhat = PAVA(d(X))}, the least
#' squares nondecreasing fit to the distances in the order of
#' \eqn{\delta}{delta} (pool-adjacent-violators, equal weights), and one Guttman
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
#' The iteration stops when \eqn{\max |X^{(t+1)} - X^{(t)}| <}{max |X^(t+1) -
#' X^(t)| <} `tol` or
#' after `maxit` steps; the configuration returned is \eqn{X^{(t+1)}},
#' one step after the one whose stress is reported. `conv` is `TRUE`
#' exactly when the criterion stopped the iteration, also at step `maxit`.
#'
#' \strong{Ties.} Tied dissimilarities are neither free (Kruskal's
#' primary approach) nor forced equal (the secondary approach): the
#' monotone fit runs along the fixed order of the tied pairs above. The
#' solution is a local minimum from one start and is defined up to
#' rotation, reflection and translation; it is not centred or scaled.
#' Each step is \eqn{O(n^2 d)}{O(n^2 d)} plus a sort of the \eqn{P}
#' pairs once.
#'
#' \strong{Assumptions.} Only the order of the dissimilarities is used
#' (an ordinal model); the result is a local minimum from one start.
#'
#' @inheritParams smacf
#' @param tol The convergence tolerance on the largest change of a
#'   coordinate (default 1e-6).
#' @return A list of class `nmdsf`: `coords`, `stress`, `iter` and
#'   `conv`.
#' @references Kruskal, J. B. (1964). Nonmetric multidimensional scaling:
#'   a numerical method. *Psychometrika*, 29(2), 115-129.
#'   \doi{10.1007/BF02289694}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} Eigenvalues \eqn{\lambda_1, \dots,
#' \lambda_n}{lambda_1, ..., lambda_n} as given (not sorted here).
#'
#' \strong{Algorithm.} Closed form.
#'
#' \strong{Assumptions.} Meaningful for the eigenvalues of a double
#' centred matrix ([cmdsf()]); negative eigenvalues measure departure
#' from a Euclidean configuration.
#'
#' @param ev The eigenvalues.
#' @return A list of class `mdsfit`: `fit`, `cumfit` and `ev` (empty fits
#'   when every eigenvalue is 0).
#' @references Mardia, K. V. (1978). Some properties of classical
#'   multi-dimensional scaling. *Communications in Statistics - Theory and
#'   Methods*, 7(13), 1233-1241. \doi{10.1080/03610927808827707}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} Respondents \eqn{i}, stimuli \eqn{j}, as above.
#'
#' \strong{Algorithm.} One pass over the observed cells.
#'
#' \strong{Assumptions.} None; the raw stress has no reference
#' distribution.
#'
#' @param xr Respondent coordinates (respondents by dimensions).
#' @param xs Stimulus coordinates (stimuli by dimensions).
#' @param D The respondent-by-stimulus dissimilarities, `NA` for missing.
#' @inheritParams udscl
#' @return A list of class `unfstr` with `stress`.
#' @references Coombs, C. H. (1964). *A Theory of Data*. Wiley.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' no observed cell, and a negative or infinite \eqn{\delta}{delta}, are
#' refused. Each sweep is \eqn{O(|O| d)}{O(|O| d)}.
#'
#' \strong{Assumptions.} Each respondent's dissimilarities are distances
#' to the stimuli in one common space, observed with error of equal
#' variance; the result is a local minimum, defined up to rotation,
#' reflection and translation.
#'
#' @inheritParams optcls
#' @inheritParams smunf
#' @param ndim The number of dimensions (default 2).
#' @param maxit The most sweeps per start (default 200).
#' @param nstart The random starts (default 5).
#' @param tol The convergence tolerance on the relative decrease in
#'   stress (default 1e-6).
#' @return A list of class `mlsmu`: `xr` (respondents by dimensions),
#'   `xs` (stimuli by dimensions), `stress` (\eqn{S}), `iter` (the sweeps
#'   made) and `conv`.
#' @references Poole, K. T. (1984). Least squares metric, unidimensional
#'   unfolding. *Psychometrika*, 49(3), 311-323. \doi{10.1007/BF02306022}
#'
#'   de Leeuw, J. (1977). Applications of convex analysis to
#'   multidimensional scaling. In J. R. Barra, F. Brodeau, G. Romier and
#'   B. Van Cutsem (eds.), *Recent Developments in Statistics*, 133-146.
#'   North-Holland, Amsterdam. Reprinted (2005), UCLA Department of
#'   Statistics Papers, <https://escholarship.org/uc/item/7wg0k7xq>.
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
#'   Scaling*, 2nd ed. Springer. \doi{10.1007/0-387-28981-X}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' respondent-stimulus pair in \eqn{O} and 0 otherwise, \eqn{\Delta}{Delta}
#' holds \eqn{\delta}{delta} in those cells, and \eqn{V = \mathrm{diag}(W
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
#' \strong{Without the options.} No penalty against degenerate solutions
#' (PREFSCAL), no transformation of the data, no row-conditional stress
#' and no random restarts; the solution is a local minimum from one start
#' and is defined up to rotation, reflection and translation. A
#' respondent or stimulus with no observed cell, and a negative or
#' infinite \eqn{\delta}{delta}, are refused. Each step is \eqn{O(N^2 d)}{O(N^2
#' d)} after one \eqn{O(N^3)}{O(N^3)} pseudo-inverse.
#'
#' \strong{Assumptions.} Those of [mlsmu()]: distances in one common space
#' with errors of equal variance; a local minimum from one start.
#'
#' @param D A respondent-by-stimulus matrix of dissimilarities, `NA` for
#'   missing.
#' @inheritParams smacf
#' @param type `"ratio"` (the dissimilarities are fitted as they are),
#'   `"interval"` (d-hats \eqn{\hat d_{ij} = b(\delta_{ij} + t)}{dhat_ij =
#'   b (delta_ij + t)}, \eqn{t} and \eqn{b > 0} estimated) or `"ordinal"`
#'   (d-hats non-negative and non-decreasing in \eqn{\delta}{delta}).
#'   Default `"ratio"`.
#' @param pen `NULL` (the default: no penalty), or `c(lambda, omega)` for
#'   the PREFSCAL penalty of Busing, Groenen and Heiser (2005) with
#'   `type = "interval"` or `"ordinal"`; `c(0.5, 0.5)` is their
#'   recommendation.
#' @param xs `NULL` (the default: respondents and stimuli are both
#'   placed), or the stimulus coordinates (stimuli by `ndim`) held fixed:
#'   external unfolding, only the respondents are placed.
#' @param cond `"matrix"` (one transformation for all cells) or `"row"`
#'   (one per respondent, with `type = "ordinal"`; the penalty is then
#'   eq. 15.6). Default `"matrix"`.
#' @section Options:
#' With `type = "interval"` or `"ordinal"`, `pen`, `xs` or `cond` the fit is a
#' block relaxation over the observed cells \eqn{(i, j)}. The configuration
#' step is one Guttman transform of the joint configuration for the
#' current d-hats (weights 1 on observed respondent-stimulus cells and 0
#' elsewhere); with `xs` fixed it is the majorisation update of each
#' respondent, \eqn{x_i \leftarrow m_i^{-1} \sum_j (z_j + \hat d_{ij} (x_i -
#' z_j) / d_{ij})}{x_i <- (1/m_i) sum_j (z_j + dhat_ij (x_i - z_j) / d_ij)},
#' \eqn{m_i} its observed cells (Borg and Groenen 2005, section 16.1). The
#' transformation step (interval) chooses \eqn{t \ge -\min \delta}{t >=
#' -min delta} (d-hats non-negative) and \eqn{b = \sum d^2 / \sum (\delta +
#' t) d}{b = sum d^2 / sum (delta + t) d}, which minimises normalised stress
#' \deqn{\sigma_n = \frac{\sum (\hat d_{ij} - d_{ij})^2}{\sum \hat
#' d_{ij}^2} = 1 - \frac{(\sum g_{ij} d_{ij})^2}{\sum g_{ij}^2 \sum
#' d_{ij}^2}, \quad g = \delta + t,}{sigma_n = sum (dhat - d)^2 / sum dhat^2
#' = 1 - (sum g d)^2 / (sum g^2 sum d^2), g = delta + t,} and with `pen`
#' the penalised stress (Borg and Groenen 2005, eq. 15.5)
#' \deqn{\sigma_p = \sigma_n^\lambda \left(1 + \frac{\omega}{\nu^2(\hat
#' d)}\right),}{sigma_p = sigma_n^lambda (1 + omega / nu(dhat)^2),}
#' \eqn{\nu}{nu} the variation coefficient of the d-hats (standard deviation
#' with divisor \eqn{K}, the number of observed cells, over the mean, eq.
#' 15.4), which grows without bound as the d-hats become constant, the
#' degenerate solution. \eqn{t} is searched on 201 points of
#' \eqn{[-\min\delta, -\min\delta + 100\,\mathrm{range}(\delta)]}{[-min
#' delta, -min delta + 100 range(delta)]} (quadratic spacing) and refined
#' by golden section; the current \eqn{t} is kept unless a lower value is
#' found, so the criterion never increases. Iteration stops when it
#' changes by a relative `tol`. Without `pen`, interval unfolding tends to
#' the degenerate solution of constant d-hats (Borg and Groenen 2005,
#' section 14.4); the penalty is there to prevent it. This is the
#' unconditional penalty (one transformation for all cells).
#'
#' \strong{Ordinal and row-conditional} (`type = "ordinal"`, `cond`).
#' The d-hats \eqn{g} lie in the cone \eqn{C} of non-negative vectors
#' that are non-decreasing in \eqn{\delta}{delta} within each group (all
#' cells, or each row with `cond = "row"`), tied \eqn{\delta}{delta} in
#' a group sharing one d-hat (the secondary approach to ties). The
#' transformation step lowers
#' \deqn{F(g) = \sigma_n(g)^\lambda \, \frac{1}{G} \sum_{h=1}^{G}
#' \left(1 + \frac{\omega}{\nu^2(g_h)}\right),}{F(g) = sigma_n(g)^lambda
#' (1/G) sum_h (1 + omega / nu(g_h)^2),}
#' \eqn{G = 1} (eq. 15.5) or \eqn{G = r}{G = r}, \eqn{g_h} the d-hats of
#' row \eqn{h} (eq. 15.6, \eqn{\sigma_n}{sigma_n} over all cells); without
#' `pen`, \eqn{F = \sigma_n}{F = sigma_n} (\eqn{\lambda = 1}{lambda = 1},
#' no penalty factor). \eqn{F} is scale free in \eqn{g}; with
#' \eqn{\nu^2(g_h) = m_h \sum g^2 / (\sum g)^2 - 1}{nu^2 = m_h sum g^2 /
#' (sum g)^2 - 1} over the \eqn{m_h} cells of the group, its gradient is
#' taken in closed form and one projected-gradient step is made, \eqn{g
#' \leftarrow \Pi_C(g - a \nabla F)}{g <- Pi_C(g - a grad F)}, the step
#' \eqn{a} halved (at most 60 times) until \eqn{F} falls and doubled
#' after each success; \eqn{\Pi_C}{Pi_C} is the least-squares projection,
#' pool-adjacent-violators on the tie blocks of each group followed by
#' \eqn{\max(0, \cdot)}{max(0, .)}. Then \eqn{g} is scaled by \eqn{\sum
#' d^2 / \sum g d}{sum d^2 / sum g d}, as for interval d-hats. The start is
#' \eqn{g = \delta}{g = delta}. This minimises the PREFSCAL criterion by
#' block relaxation; the iterations are not those of the PREFSCAL
#' program (Busing, Groenen and Heiser 2005), which uses another
#' majorisation, and the solution is a local minimum. With `pen`, a row
#' (`cond = "row"`) with fewer than two distinct observed
#' \eqn{\delta}{delta} is refused (its \eqn{\nu}{nu} is 0). Without `pen`
#' ordinal unfolding tends to the degenerate solution. `int` and
#' `slope` are `NA`; with `cond = "row"` `nur` holds \eqn{\nu(g_h)}{nu(g_h)}
#' per row. Spline transformations and row-conditional ratio or interval
#' d-hats are not done.
#' @return A list of class `smunf`: `xr` (respondents by dimensions),
#'   `xs` (stimuli by dimensions), `stress` (\eqn{\sigma}{sigma}), `iter`
#'   and `conv`. With the options also `nstress` (\eqn{\sigma_n}{sigma_n}),
#'   `pstress` (\eqn{\sigma_p}{sigma_p}, `NA` without `pen`), `dhat`,
#'   `int` (\eqn{b t}), `slope` (\eqn{b}) and `nu`; `stress` is then the raw
#'   stress of the d-hats.
#' @references de Leeuw, J. (1977). Applications of convex analysis to
#'   multidimensional scaling. In J. R. Barra, F. Brodeau, G. Romier and
#'   B. Van Cutsem (eds.), *Recent Developments in Statistics*, 133-146.
#'   North-Holland, Amsterdam. Reprinted (2005), UCLA Department of
#'   Statistics Papers, <https://escholarship.org/uc/item/7wg0k7xq>.
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling*, 2nd ed. Springer.
#'   \doi{10.1007/0-387-28981-X}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' smunf(matrix(runif(12), 3), maxit = 20)$stress
#' @family scaling
#' @export
smunf <- function(D, ndim = 2, maxit = 300, tol = 1e-6, type = "ratio",
                  pen = NULL, xs = NULL, cond = "matrix") {
  .sv("smunf", list(D = D, ndim = ndim, maxit = maxit, tol = tol,
                    type = type, pen = pen, xs = xs, cond = cond))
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
#' \strong{Notation, algorithm and assumptions.} \eqn{x_i} the rows of
#' `xr`; the algorithm is the identity; the assumptions are those of the
#' unfolding that produced `xr`.
#'
#' @param xr Respondent coordinates, as [mlsmu()] or [smunf()] give them.
#' @param xs The stimulus coordinates (not used).
#' @return A list of class `ipsrec` with the matrix `ideal`.
#' @references Armstrong, D. A., Bakker, R., Carroll, R., Hare, C.,
#'   Poole, K. T. and Rosenthal, H. (2021). *Analyzing Spatial Models of
#'   Choice and Judgment*, 2nd ed. Chapman & Hall/CRC.
#'   \doi{10.1201/9781315197609}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} Legislators \eqn{i}, votes \eqn{j}, dimensions
#' \eqn{k}; \eqn{U^y_{ij}}{uyea} and \eqn{U^n_{ij}}{unay} the utilities of
#' the yea and nay outcomes; \eqn{u_{ij} = U^y_{ij} - U^n_{ij}}{udiff}.
#'
#' \strong{Algorithm.} Closed form: `prob` \eqn{= 1 / (1 + e^{-u_{ij}})}{=
#' 1 / (1 + exp(-udiff))}, the logit of [nompr()].
#'
#' \strong{Assumptions.} Gaussian utilities with logistic errors on the
#' utility difference; the weights and \eqn{\beta}{beta} are taken as
#' given.
#'
#' @param x Legislators' ideal points (legislators by dimensions).
#' @param zy The yea outcomes (votes by dimensions).
#' @param zn The nay outcomes (votes by dimensions).
#' @param beta The signal-to-noise ratio (default 15).
#' @param w `NULL` for weights of 1, or one weight per dimension.
#' @return A list of class `nomutl`: `uyea`, `unay`, `udiff` and `prob`
#'   (legislators by votes).
#' @references Poole, K. T. and Rosenthal, H. (1985). A spatial model for
#'   legislative roll call analysis. *American Journal of Political
#'   Science*, 29(2), 357-384. \doi{10.2307/2111172}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' \strong{Notation, algorithm and assumptions.} As in [nomutl()]: one
#' closed-form evaluation, no estimation.
#'
#' @param x The ideal point (one value per dimension).
#' @param zy The yea outcome.
#' @param zn The nay outcome.
#' @inheritParams nomutl
#' @return A list of class `nompr` with `prob`.
#' @references Poole, K. T. and Rosenthal, H. (1985). A spatial model for
#'   legislative roll call analysis. *American Journal of Political
#'   Science*, 29(2), 357-384. \doi{10.2307/2111172}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} \eqn{y_{ij} \in \{0, 1\}}{y_ij in {0, 1}} the
#' votes cast (absences skipped), \eqn{q_{ij}} the probability of
#' [nomutl()] clamped to \eqn{[10^{-10}, 1 - 10^{-10}]}{[1e-10, 1 -
#' 1e-10]}; `gmp` \eqn{=} `correct` \eqn{/} `total`.
#'
#' \strong{Algorithm.} One pass, closed form.
#'
#' \strong{Assumptions.} Votes independent given the parameters; the
#' value is a log-likelihood at given parameters, not maximised here.
#'
#' @inheritParams nomutl
#' @inheritParams optcls
#' @return A list of class `nomll`: `loglik`, `gmp`, `correct` and
#'   `total`.
#' @references Poole, K. T. and Rosenthal, H. (1997). *Congress: A
#'   Political-Economic History of Roll Call Voting*. Oxford University
#'   Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} \eqn{X} and \eqn{T} (`target`), \eqn{n \times
#' d}{n x d}; \eqn{X_c}, \eqn{T_c} centred; \eqn{X_c^\top T_c = U \Sigma
#' V^\top}{X_c' T_c = U S V'} a singular value decomposition.
#'
#' \strong{Algorithm.} Closed form: the rotation \eqn{R = U\,
#' \mathrm{diag}(1, \dots, 1, \operatorname{sign}\det(U V^\top))\,
#' V^\top}{R = U diag(1, ..., 1, sign det(U V')) V'} (the last singular
#' direction flipped when needed to exclude a reflection), `rotated`
#' \eqn{= X_c R + \bar T}{= X_c R + Tbar}.
#'
#' \strong{Assumptions.} None of a model: the least-squares orthogonal
#' fit among proper rotations.
#'
#' @param X The configuration to rotate.
#' @param target The target configuration, of the same dimensions.
#' @return A list of class `procrs`: `rotated`, `rotation`, `scale` (the
#'   sum of the singular values of \eqn{X_c' T_c}) and `mse`.
#' @references Gower, J. C. and Dijksterhuis, G. B. (2004). *Procrustes
#'   Problems*. Oxford University Press.
#'   \doi{10.1093/acprof:oso/9780198510581.001.0001}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' \Phi(\beta_j' x_i - \alpha_j)}{P(y_ij = 1) = Phi(beta_j' x_i - alpha_j)}
#' (clamped to \eqn{[10^{-10}, 1 -
#' 10^{-10}]}), with the share of votes classified correctly.
#'
#' @details
#' \strong{Notation.} Legislators \eqn{i}, votes \eqn{j}, \eqn{y_{ij}
#' \in \{0, 1\}}{y_ij in {0, 1}} (absences skipped), \eqn{p_{ij}} the
#' clamped probit probability.
#'
#' \strong{Algorithm.} Closed form: \eqn{\ell = \sum [y \log p + (1 - y)
#' \log(1 - p)]}{l = sum (y log p + (1 - y) log(1 - p))} over the votes
#' cast; a vote is classified correctly when \eqn{p > 0.5} for a yea and
#' \eqn{p < 0.5} for a nay; `accuracy` \eqn{=} `correct` / `total`.
#'
#' \strong{Assumptions.} Votes independent given the parameters, which
#' are taken as given.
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' \strong{Notation and algorithm.} As above: a pass over the draws.
#'
#' \strong{Assumptions.} The draws are from a converged chain of the
#' posterior, aligned in sign and rotation.
#'
#' @param chain An array of draws by legislators by dimensions (a matrix
#'   for one dimension).
#' @param std Whether to standardise each draw (default `TRUE`).
#' @return A list of class `irtpst`: `mean`, `sd`, `lo` and `hi`
#'   (legislators by dimensions), `nsamp` and `std`.
#' @references Jackman, S. (2009). *Bayesian Analysis for the Social
#'   Sciences*. Wiley. \doi{10.1002/9780470686621}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} Respondents \eqn{i}, items \eqn{j}, ordinal
#' responses \eqn{y_{ij}} with categories in their order, respondent
#' points \eqn{x_i}, item directions \eqn{n_j}, cutpoints \eqn{c_{jk}}.
#'
#' \strong{Algorithm.} The sweeps above, from the normal start; they stop
#' when the share classified correctly does not change between two
#' sweeps, or after `maxit`.
#'
#' \strong{Assumptions.} Responses are perfect ordered spatial choices up
#' to classification errors; a heuristic in the spirit of the cited
#' method, not its exact algorithm; the space is identified up to
#' rotation and reflection.
#'
#' @param Y A respondent-by-item matrix of ordinal responses, `NA` for
#'   missing.
#' @inheritParams optcls
#' @param ndim The number of dimensions (default 2).
#' @param maxit The most sweeps (default 500).
#' @return A list of class `ordocl`: `ideal`, `cuts` (one vector per
#'   item), `normals`, `correct` (the share classified correctly) and
#'   `iter`.
#' @references Hare, C., Liu, T.-P. and Lupton, R. N. (2018). What
#'   Ordered Optimal Classification reveals about ideological structure,
#'   cleavages, and polarization in the American mass public. *Public
#'   Choice*, 176(1-2), 57-78. \doi{10.1007/s11127-018-0540-6}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' The nonparametric DIF-corrected self-assessment \eqn{C} of King et al.
#' (2004): each respondent's self-rating is placed relative to that
#' respondent's own ratings of the vignettes, taken in the order the
#' researcher assumes (the columns of `V`, lowest first). Ties and order
#' violations among the vignette ratings make \eqn{C} an interval
#' \eqn{[C_s, C_e]}{[Cs, Ce]}, as defined by Wand, King and Lau (2011).
#'
#' @details
#' \strong{Definition.} For respondent \eqn{i} with self-rating \eqn{y_i}
#' and vignette ratings \eqn{z_{i1}, \dots, z_{iJ}}{z_i1, ..., z_iJ} (the
#' columns of `V`, in the assumed order of increasing level), the
#' \eqn{2J + 1} conditions are
#' \deqn{\begin{aligned} c &= 1: && y_i < z_{i1}; \\ c &= 2j: && y_i =
#' z_{ij}\ (j = 1, \dots, J); \\ c &= 2j + 1: && z_{ij} < y_i < z_{i,j+1}\
#' (j = 1, \dots, J - 1); \\ c &= 2J + 1: && y_i > z_{iJ},
#' \end{aligned}}{c = 1: y_i < z_i1; c = 2j: y_i = z_ij
#' (j = 1, ..., J); c = 2j + 1: z_ij < y_i < z_i,j+1 (j = 1, ..., J - 1);
#' c = 2J + 1: y_i > z_iJ,}
#' and \eqn{C_{s,i}}{Cs_i} and \eqn{C_{e,i}}{Ce_i} are the smallest and the
#' largest \eqn{c} whose condition holds (at least one always holds).
#' When the vignette ratings are strictly increasing exactly one holds and
#' \eqn{C_i = C_{s,i} = C_{e,i}}{C_i = Cs_i = Ce_i}; otherwise the interval
#' may span several values (for \eqn{J = 2}, \eqn{z_2 < y < z_1}{z2 < y <
#' z1} gives \eqn{[1, 5]}). `scores` is \eqn{C_i} when the interval is a
#' single value and `NA` otherwise; `incons` is `TRUE` when the ratings
#' of respondent \eqn{i} are not strictly increasing across the columns
#' (a tie or an order violation); `order` lists the vignettes by
#' increasing mean rating over the respondents who rated them (ties in
#' column order, a vignette rated by no one last), a check on the assumed
#' order.
#'
#' \strong{Missing values.} A respondent with a missing self-rating or
#' any missing vignette rating gets `NA` in `scores`, `cs`, `ce` and
#' `incons`; drop the vignette columns you do not want first.
#'
#' \strong{What is not done.} No allocation of interval values to scalar
#' ones (omission, uniform, censored ordered probit or minimum entropy,
#' Wand, King and Lau 2011, section 2) and no parametric model (the
#' compound hierarchical ordered probit).
#'
#' \strong{Notation.} As above: respondents \eqn{i}, self-rating
#' \eqn{y_i}, vignette ratings \eqn{z_{ij}}, \eqn{J} vignettes.
#'
#' \strong{Algorithm.} The conditions are checked for each respondent, a
#' direct count with no iteration.
#'
#' @param y Each respondent's self-rating, `NA` for missing.
#' @param V The respondents' ratings of the vignettes (respondents by
#'   vignettes, in the assumed order of increasing level), `NA` for
#'   missing.
#' @param ncat The number of ordered response categories: every rating
#'   must be a whole number from 1 to `ncat` (default 5).
#' @return A list of class `anchv`: `scores` (\eqn{C}, `NA` when it is an
#'   interval), `cs` and `ce` (\eqn{C_s}{Cs} and \eqn{C_e}{Ce}, integers
#'   from 1 to \eqn{2J + 1}), `incons` (logical), `order` (the vignettes
#'   by mean rating), `n` (respondents) and `nvig` (\eqn{J}).
#' @references King, G., Murray, C. J. L., Salomon, J. A. and Tandon, A.
#'   (2004). Enhancing the validity and cross-cultural comparability of
#'   measurement in survey research. *American Political Science Review*,
#'   98(1), 191-207. \doi{10.1017/S000305540400108X}
#'
#'   Wand, J., King, G. and Lau, O. (2011). anchors: Software for
#'   anchoring vignette data. *Journal of Statistical Software*, 42(3),
#'   1-25. \doi{10.18637/jss.v042.i03}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' a <- anchv(sample(1:5, 30, TRUE), matrix(sample(1:5, 90, TRUE), 30))
#' table(a$cs, a$ce)
#' @family scaling
#' @export
anchv <- function(y, V, ncat = 5) .sv("anchv", list(y = y, V = V, ncat = ncat))

#' INDSCAL: scaling with individual differences
#'
#' The weighted Euclidean model of Carroll and Chang (1970), fitted as
#' they fit it: the double-centred scalar products of each individual are
#' decomposed by CANDECOMP (three-way alternating least squares) into a
#' common stimulus space and one weight per individual and dimension.
#' The loss of the alternating steps never increases.
#'
#' @details
#' \strong{Model.} Individual \eqn{k = 1, \dots, K}{k = 1, ..., K} sees
#' the distances \eqn{d^{(k)}_{ij} = [\sum_s w_{ks} (x_{is} -
#' x_{js})^2]^{1/2}}{d(k)_ij = sqrt(sum_s w_ks (x_is - x_js)^2)} between
#' stimuli \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n}, with one
#' configuration \eqn{X} (\eqn{n \times d}{n x d}, \eqn{d} = `ndim`) and
#' weights \eqn{w_{ks}}. Then the scalar products \eqn{B_k = -\tfrac12 H
#' \Delta_k^{(2)} H}{B_k = -(1/2) H D_k^(2) H} (as [dblctr()], \eqn{H =
#' I - n^{-1}\mathbf{1}\mathbf{1}^\top}{H = I - 11'/n},
#' \eqn{\Delta_k^{(2)}}{D_k^(2)} the squared dissimilarities) equal \eqn{X W_k
#' X^\top}{X W_k X'} with
#' \eqn{W_k = \mathrm{diag}(w_{k1}, \dots, w_{kd})}{W_k = diag(w_k)} for
#' a centred \eqn{X}.
#'
#' \strong{Fit.} Carroll and Chang (1970) minimise
#' \deqn{L(X, Y, W) = \sum_k \lVert B_k - X W_k Y^\top \rVert_F^2}{L(X,
#' Y, W) = sum_k |B_k - X W_k Y'|_F^2}
#' over \eqn{X}, \eqn{Y} and \eqn{W} in turn, each step a linear least
#' squares problem: with \eqn{\circ}{*} the elementwise product,
#' \deqn{X \leftarrow \Big[\sum_k B_k Y W_k\Big] \big[(Y^\top Y) \circ
#' (W^\top W)\big]^{-1},\quad Y \leftarrow \Big[\sum_k B_k X W_k\Big]
#' \big[(X^\top X) \circ (W^\top W)\big]^{-1},}{X = [sum_k B_k Y W_k]
#' [(Y'Y) * (W'W)]^-1, Y = [sum_k B_k X W_k] [(X'X) * (W'W)]^-1,}
#' \deqn{w_k \leftarrow \big[(X^\top X) \circ (Y^\top Y)\big]^{-1}
#' \big(x_s^\top B_k y_s\big)_{s=1}^d,}{w_k = [(X'X) * (Y'Y)]^-1 (x_s'
#' B_k y_s)_s,}
#' \eqn{x_s}, \eqn{y_s} the columns. Each step minimises \eqn{L} over its
#' block exactly, so \eqn{L} does not increase; `hist` holds \eqn{L}
#' after each sweep. Start: \eqn{X = Y} the classical scaling of the mean
#' scalar products \eqn{\bar B = K^{-1} \sum_k B_k}{B = mean of B_k} (the
#' leading eigenvectors times the square roots of their eigenvalues),
#' \eqn{W = 1}. Stop when \eqn{L_{t-1} - L_t \le \mathrm{tol} \cdot
#' L_{t-1}}{L(t-1) - L(t) <= tol L(t-1)} (\eqn{L_0} at the start) or after
#' `maxit` sweeps; `conv` is `TRUE` exactly when the criterion stopped it.
#'
#' \strong{Result.} With symmetric \eqn{B_k}, \eqn{X} and \eqn{Y}
#' usually converge to the same columns up to scale, but this is not
#' enforced during the sweeps. The configuration returned is \eqn{X},
#' each column scaled to sum of squares \eqn{n} and signed so that its entry of
#' largest absolute value
#' (the first such) is positive (a convention of this function), and the
#' weights are then refitted by least squares with \eqn{Y = X},
#' \eqn{w_k = [(X^\top X) \circ (X^\top X)]^{-1} (x_s^\top B_k
#' x_s)_s}{w_k = [(X'X) * (X'X)]^-1 (x_s' B_k x_s)_s}. `strain` is
#' \eqn{\sum_k \lVert B_k - X W_k X^\top \rVert_F^2 / \sum_k \lVert B_k
#' \rVert_F^2}{sum_k |B_k - X W_k X'|^2 / sum_k |B_k|^2} for that final
#' pair, and `stress` is \eqn{\sum_k \sum_{i,j} (\delta^{(k)}_{ij} -
#' d^{(k)}_{ij})^2}{sum_k sum_(i,j) (delta(k)_ij - d(k)_ij)^2} over all
#' ordered pairs with \eqn{d^{(k)}} from \eqn{\max(w_{ks}, 0)}{max(w_ks,
#' 0)}. Weights are not constrained to be non-negative: a negative weight
#' says the model does not fit that individual.
#'
#' \strong{Assumptions and limits.} The dimensions are identified (up to
#' order and scale) when the individuals' weight patterns differ; there is
#' no rotation freedom then. The loss is that of scalar products
#' (strain), not of distances (stress) as in `smacof::smacofIndDiff()`,
#' so the two give different solutions. A local minimum may be found. The
#' matrices must be symmetric, finite and of one size; mean scalar
#' products with fewer than `ndim` positive eigenvalues, or a step that
#' meets a singular system, are refused. Each sweep is \eqn{O(K n^2
#' d)}{O(K n^2 d)}.
#'
#' \strong{Notation.} Subjects \eqn{k}, stimuli \eqn{i}, the
#' double-centred matrices \eqn{B_k}, the group space \eqn{X} and the
#' subject weights \eqn{w_k}, as in the steps above.
#'
#' \strong{Assumptions.} Every subject's distances are those of one group
#' space with its dimensions stretched by subject weights; the dimensions
#' are identified (no rotation) when the weights differ across subjects,
#' up to order and sign.
#'
#' @param D A list (or a K by n by n array) of symmetric dissimilarity
#'   matrices of one size, one per individual (judge, panel, survey
#'   wave).
#' @inheritParams ordocl
#' @inheritParams optcls
#' @param ndim The number of dimensions (default 2).
#' @param maxit The most sweeps (default 300).
#' @param tol The convergence tolerance on the relative decrease of the
#'   loss (default 1e-6).
#' @return A list of class `indscl`: `config` (stimuli by dimensions),
#'   `weights` (individuals by dimensions), `strain`, `stress`, `hist`
#'   (the loss after each sweep), `iter`, `conv`, `nind` and `nstim`.
#' @references Carroll, J. D. and Chang, J.-J. (1970). Analysis of
#'   individual differences in multidimensional scaling via an N-way
#'   generalization of "Eckart-Young" decomposition. *Psychometrika*,
#'   35(3), 283-319. \doi{10.1007/BF02310791}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' X <- matrix(rnorm(20), 10)
#' D1 <- as.matrix(dist(X %*% diag(c(1, 0.5))))
#' D2 <- as.matrix(dist(X %*% diag(c(0.4, 1.2))))
#' indscl(list(D1, D2))$weights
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
#' @details
#' \strong{Notation.} Units \eqn{i} with coordinates \eqn{x_i \in
#' \mathbb{R}^d}{x_i in R^d} and the measure \eqn{y_i}; \eqn{\hat b}{b_hat} the
#' slopes of the least-squares fit \eqn{y_i = a + b^\top x_i + e_i}{y_i =
#' a + b' x_i + e_i} over the units with \eqn{y_i} observed.
#'
#' \strong{Algorithm.} Closed form: `normal` \eqn{= \hat b / \lVert \hat
#' b \rVert}{= b / ||b||}, `radians` \eqn{= \operatorname{atan2}(n_2,
#' n_1)}{= atan2(n_2, n_1)} of its first two entries, `degrees` the same
#' in degrees, `r2` the usual \eqn{R^2} of the fit.
#'
#' \strong{Assumptions.} A linear relation of the measure to the space;
#' no standard error of the direction is given.
#'
#' @param x Ideal points (units by dimensions).
#' @param y The outside measure, `NA` for missing.
#' @return A list of class `nrmvec`: `normal`, `degrees`, `radians`,
#'   `r2` and `coef` (intercept first).
#' @references Armstrong, D. A., Bakker, R., Carroll, R., Hare, C.,
#'   Poole, K. T. and Rosenthal, H. (2021). *Analyzing Spatial Models of
#'   Choice and Judgment*, 2nd ed. Chapman & Hall/CRC.
#'   \doi{10.1201/9781315197609}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' @details
#' \strong{Notation.} Vote \eqn{j} with normal \eqn{(n_{j1}, n_{j2})}{(n_j1,
#' n_j2)} and cutpoint \eqn{c_j}.
#'
#' \strong{Algorithm.} Closed form: the line is solved for \eqn{y} at the
#' two ends of `xlim`, or for \eqn{x} at \eqn{y = \pm 10}{y = +/- 10} when
#' \eqn{n_{j2} = 0}{n_j2 = 0}.
#'
#' \strong{Assumptions.} None; geometry only.
#'
#' @param normals The normal vectors of the votes (votes by 2).
#' @param cuts Each vote's cutpoint \eqn{c}.
#' @param xlim The horizontal range (default `c(-1, 1)`).
#' @return A list of class `cutlns`: `ends` (votes by 4: x1, y1, x2,
#'   y2), `angles` (degrees), `mids` (votes by 2) and `nlines`.
#' @references Poole, K. T. (2005). *Spatial Models of Parliamentary
#'   Voting*. Cambridge University Press. \doi{10.1017/CBO9780511614644}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' probit of the Gaussian utility difference with \eqn{\beta = 15}{beta = 15}
#' and
#' equal dimension weights.
#'
#' @details
#' \strong{Notation.} Legislators \eqn{i}, votes \eqn{j}, ideal points
#' \eqn{x_i \in \mathbb{R}^d}{x_i in R^d}, normals \eqn{n_j}, midpoints
#' \eqn{m_j}; the outcome locations \eqn{m_j \pm n_j / 2}{m_j +/- n_j /
#' 2}.
#'
#' \strong{Algorithm.} Exactly `maxit` sweeps of the fixed-point updates
#' above; no likelihood is maximised and there is no convergence test.
#'
#' \strong{Assumptions.} A heuristic in the family of DW-NOMINATE, not
#' its estimator: no dynamics over Congresses, no estimated
#' \eqn{\beta}{beta} or weights; the space is identified up to rotation
#' and reflection.
#'
#' @inheritParams optcls
#' @param ndim The number of dimensions (default 2).
#' @param maxit The sweeps (default 100).
#' @return A list of class `dwnom`: `ideal`, `weights`, `normals`, `mids`
#'   (the outcome midpoints), `cuts`, `loglik`, `gmp` and `ndim`.
#' @references Poole, K. T. and Rosenthal, H. (1997). *Congress: A
#'   Political-Economic History of Roll Call Voting*. Oxford University
#'   Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' probabilities (\eqn{\beta = 15}{beta = 15} times the projection minus the
#' cutpoint), absences kept, and each legislator re-estimated by 20
#' gradient steps from the fitted point plus normal noise of standard
#' deviation 0.1. Draws come from `seed`, as [set.seed()] takes it.
#'
#' @details
#' \strong{Notation.} As in [nomll()]: \eqn{x_i}, normals \eqn{n_j},
#' cutpoints \eqn{c_j}; \eqn{p_{ij} = 1 / (1 + e^{-15 (n_j^\top x_i -
#' c_j)})}{p_ij = 1 / (1 + exp(-15 (n_j' x_i - c_j)))}.
#'
#' \strong{Algorithm.} For each replicate, every cast vote is redrawn as
#' a Bernoulli \eqn{p_{ij}}; each legislator is re-estimated with the
#' votes' parameters fixed, by the 20 gradient steps above; `se` and
#' `mean` are the standard deviation and mean over the replicates.
#'
#' \strong{Assumptions.} The fitted model is true (parametric bootstrap);
#' the vote parameters are held fixed, so their uncertainty is not
#' carried, and 20 steps need not reach the re-estimate.
#'
#' @param x Fitted ideal points.
#' @param normals Fitted normal vectors (votes by dimensions).
#' @param cuts Fitted cutpoints, one per vote.
#' @param nboot The bootstrap replicates (default 100).
#' @inheritParams bamscl
#' @inheritParams optcls
#' @return A list of class `nombt`: `se` and `mean` (legislators by
#'   dimensions) and `nboot`.
#' @references Lewis, J. B. and Poole, K. T. (2004). Measuring bias and
#'   uncertainty in ideal point estimates via the parametric bootstrap.
#'   *Political Analysis*, 12(2), 105-127. \doi{10.1093/pan/mph015}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' \eqn{y^*_{ij} = \alpha_j + \beta_j' x_i + e_{ij}}{y^(*)_ij = alpha_j +
#' beta_j' x_i + e_ij}, yea when
#' \eqn{y^*_{ij} > 0}, with priors \eqn{x_i \sim N(\mu_x, s^2_x I)}{x_i ~
#' N(mu_x, s^2_x I)} and
#' \eqn{(\alpha_j, \beta_j) \sim N(\mu_b, s^2_b I)}{(alpha_j, beta_j) ~ N(mu_b,
#' s^2_b I)}. The E-step replaces
#' \eqn{y^*} by its truncated-normal mean (untruncated when absent); the
#' M-step is the pair of ridge regressions; the fixed point is the
#' posterior mode. The default start is \eqn{\alpha = \beta = 0}{alpha = beta =
#' 0} and
#' \eqn{x} from 50 steps of orthogonal iteration on the cross-product of
#' the column-centred +1/-1 votes.
#'
#' @details
#' \strong{Assumptions.} The probit model with the stated normal priors;
#' the result is a posterior mode (no standard errors), identified up to
#' rotation and reflection by the priors.
#'
#' \strong{Notation.} Legislators \eqn{i}, votes \eqn{j}, ideal points
#' \eqn{x_i \in \mathbb{R}^d}{x_i in R^d}, intercepts \eqn{\alpha_j}{alpha_j}
#' and slopes \eqn{\beta_j}{beta_j}, latent \eqn{y^*_{ij}}{y*_ij}.
#'
#' @inheritParams optcls
#' @param maxit The most iterations, for `irtem()` (default 500).
#' @param tol The convergence threshold (default 1e-6).
#' @param xprior The prior mean and variance of the ideal points
#'   (default `c(0, 1)`).
#' @param bprior The prior mean and variance of the intercepts and
#'   slopes (default `c(0, 25)`).
#' @param start `NULL` (the default: the start described above), or a
#'   list of the starting intercepts, slopes and ideal points.
#' @param conv `"cor"` (1 minus the smallest correlation of old and new
#'   values, column by column) or `"abs"` (the largest absolute change).
#'   Default `"cor"`.
#' @return A list of class `irtem`: `ideal`, `disc`, `diff` (the
#'   intercepts), `loglik`, `iter` and `conv`.
#' @references Imai, K., Lo, J. and Olmsted, J. (2016). Fast estimation
#'   of ideal points with massive data. *American Political Science
#'   Review*, 110(4), 631-656. \doi{10.1017/S000305541600037X}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' from `seed`, as [set.seed()] takes it.
#'
#' \strong{Alignment.} The positions of a scaling solution are fixed only
#' up to reflection, rotation, dilation and translation, so each replicate
#' is brought onto the full-data fit before it is summarised, by the
#' Procrustean similarity transformation of
#' \enc{Schönemann}{Schonemann} and Carroll (1970),
#' as Jacoby and Armstrong (2014, p. 271) apply it to bootstrap
#' replicates: with \eqn{\hat\theta}{theta} the \eqn{p} positions on the
#' full data, \eqn{y} those of replicate \eqn{b}, both centred
#' (\eqn{\tilde x = \hat\theta - \bar{\hat\theta}}{x = theta -
#' mean(theta)}, \eqn{\tilde y = y - \bar y}{y~ = y - mean(y)}), the
#' rotation (in one dimension a sign) \eqn{T = \mathrm{sign}(\tilde x^\top
#' \tilde y)}{T = sign(x'y~)} (1 at 0), the dilation \eqn{s = |\tilde
#' x^\top \tilde y| / \tilde y^\top \tilde y}{s = |x'y~| / y~'y~} (1 when
#' \eqn{\tilde y = 0}{y~ = 0}) and the translation onto the full-data
#' centroid give the aligned replicate
#' \deqn{\theta^*_b = s\, T\, \tilde y + \bar{\hat\theta},}{theta*_b = s T
#' y~ + mean(theta),}
#' the least-squares fit of \eqn{\hat\theta}{theta} by a similarity
#' transformation of \eqn{y}. The replicates of all positions are in
#' `reps`.
#'
#' \strong{Summaries.} For each position \eqn{j}, `se` is the standard
#' deviation of \eqn{\theta^*_{bj}}{theta*_bj} over the \eqn{B} replicates
#' (divisor \eqn{B - 1}), `mean` their mean, `lo` and `hi` their 2.5% and
#' 97.5% quantiles (type 7: the percentile interval), and `elo`, `ehi`
#' the 95% confidence region of Jacoby and Armstrong (2014, p. 271), the
#' set of \eqn{z} with \eqn{(z - \hat\theta_j)^2 / S_j = \chi^2_{1,
#' 0.95}}{(z - theta_j)^2 / S_j = qchisq(0.95, 1)}, \eqn{S_j} the variance
#' of the aligned replicates: in one dimension the ellipse is the
#' interval \eqn{\hat\theta_j \pm 1.959964\, \mathrm{se}_j}{theta_j +/-
#' 1.959964 se_j}, centred on the full-data position `est`. The paper
#' draws ellipses of two-dimensional configurations; positions here are
#' one-dimensional, so the region is that interval. The bootstrap treats
#' respondents as independent and identically distributed. With
#' `"blackbox_t"` the weights belong to the resampled rows, so a
#' replicate's positions are not the same units as the full-data ones;
#' the alignment cannot repair that. `nboot = 1` gives `se` `NaN`.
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
#' \strong{Summaries.} For each position \eqn{j}, over the replicates
#' (aligned as above unless `align = FALSE`),
#' \deqn{\mathrm{se}_j = \Big[\frac{1}{B - 1} \sum_b (\hat\theta^*_{bj} -
#' \bar\theta^*_j)^2\Big]^{1/2}, \quad \mathrm{mean}_j =
#' \bar\theta^*_j,}{se_j = sd_b(theta*_bj) (divisor B - 1), mean_j =
#' mean_b(theta*_bj),}
#' and `lo`, `hi` the 0.025 and 0.975 quantiles of type 7 of the
#' \eqn{\hat\theta^*_{bj}}{theta*_bj} (the percentile interval; no bias
#' correction or acceleration). The bootstrap treats respondents as
#' independent and identically distributed and is valid to the extent
#' that the scaling is a smooth function of their empirical distribution.
#' The estimate on the full data is `est`; `mean - est` estimates the
#' bias. A replicate on which the scaling fails stops the whole call.
#' With `align = FALSE` the replicates are not aligned, and a Basic Space
#' dimension whose sign flips between replicates inflates `se`.
#'
#' \strong{Notation, algorithm and assumptions.} As in the paragraphs
#' above; the assumption is that respondents are independent and
#' identically distributed.
#'
#' @param Z A respondent-by-stimulus (or issue) matrix, `NA` for missing.
#' @param method `"am"`, `"blackbox"` or `"blackbox_t"` (default `"am"`).
#' @param nboot The replicates; `nboot` times the positions (rows and
#'   columns of `Z`) must be at most 67108864 (2^26). Default 200.
#' @param align `TRUE` (the default) to align each replicate as above;
#'   `FALSE` summarises the replicates as they come, as rmorie's
#'   nonparametric bootstrap does (a dimension whose sign or scale
#'   changes between replicates then inflates `se`).
#' @inheritParams bamscl
#' @return A list of class `scboot`: `se`, `mean`, `lo`, `hi` (2.5% and
#'   97.5%), `est` (the full-data positions), `elo`, `ehi` (the 95% region
#'   of Jacoby and Armstrong), `reps` (the replicates, aligned unless
#'   `align = FALSE`, one row each) and `nboot`.
#' @references Efron, B. and Tibshirani, R. J. (1993). *An Introduction to
#'   the Bootstrap*. Chapman & Hall. \doi{10.1007/978-1-4899-4541-9}
#'
#'   Jacoby, W. G. and Armstrong, D. A., II (2014). Bootstrap confidence
#'   regions for multidimensional scaling solutions. *American Journal of
#'   Political Science*, 58(1), 264-278. \doi{10.1111/ajps.12056}
#'
#'   \enc{Schönemann}{Schonemann}, P. H. and Carroll, R. M. (1970).
#'   Fitting one matrix to another under choice of a central dilation
#'   and a rigid motion.
#'   *Psychometrika*, 35(2), 245-255. \doi{10.1007/BF02291266}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' Z <- matrix(rnorm(100), 20, 5) + rep(1:5, each = 20)
#' scboot(Z, nboot = 10)$se
#' @family scaling
#' @export
scboot <- function(Z, method = "am", nboot = 200, seed = 42, align = TRUE) {
  .sv("scboot", list(Z = Z, method = method, nboot = nboot, seed = seed,
                     align = align))
}

#' Wordfish: positions from word counts
#'
#' The Poisson scaling model of Slapin and Proksch (2008),
#' \eqn{y_{ij} \sim \mathrm{Poisson}(\exp(\psi_i + \alpha_j + \beta_j
#' \omega_i))}{y_ij ~ Poisson(exp(psi_i + alpha_j + beta_j omega_i))}, for
#' documents (judgments, briefs, platforms) by their
#' word counts: alternating Newton steps on the document positions
#' \eqn{\omega}{omega} (standardised after each sweep, the word parameters
#' adjusted to keep the linear predictor) and on the word parameters,
#' from normal starts (seed 42, as [set.seed()] takes it), until the
#' positions change by a relative `tol`. The sign of the scale is
#' arbitrary.
#'
#' @details
#' \strong{Notation.} Documents \eqn{i}, words \eqn{j}, counts
#' \eqn{y_{ij}}; document effects \eqn{\psi_i}{psi_i} and positions
#' \eqn{\omega_i}{omega_i}, word effects \eqn{\alpha_j}{alpha_j} and
#' weights \eqn{\beta_j}{beta_j}.
#'
#' \strong{Algorithm.} The alternating Newton steps above, stopping when
#' the positions change by less than the relative `tol` or after `maxit`
#' sweeps; `loglik` is the Poisson log-likelihood at the end.
#'
#' \strong{Assumptions.} Counts independent Poisson given the parameters
#' (no overdispersion); one dimension; the scale is identified by the
#' standardisation of \eqn{\omega}{omega} and its sign is arbitrary. No
#' standard errors.
#'
#' @param dtm A document-by-term matrix of counts.
#' @param maxit The most sweeps (default 100).
#' @param tol The convergence tolerance (default 1e-6).
#' @return A list of class `wrdfsh`: `pos` (\eqn{\omega}{omega}), `beta`,
#'   `alpha`, `psi`, `loglik` and `iter`.
#' @references Slapin, J. B. and Proksch, S.-O. (2008). A scaling model
#'   for estimating time-series party positions from texts. *American
#'   Journal of Political Science*, 52(3), 705-722.
#'   \doi{10.1111/j.1540-5907.2008.00338.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
  # a kernel's refusal ("gastep: ...") in the name of the function called
  r <- .clas(.clwho(), .Call(C_clab_r_svk, fn, args), also = fn)
  class(r) <- c(fn, cls)
  r
}
