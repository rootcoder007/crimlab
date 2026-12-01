# Scaling, biplots: correspondence analysis, the weighted Euclidean biplot
# and the vector model of unfolding (kernels in src/scx.cpp).

#' Correspondence analysis
#'
#' Correspondence analysis of a two-way table of counts (offences by area,
#' charges by court) or other non-negative numbers: the rows and columns
#' as points whose distances are chi-square distances between profiles,
#' with the inertia of each axis and the contributions of each point
#' (Borg and Groenen 2005, section 24.2; Greenacre 1984). `plot()` draws
#' the map.
#'
#' @details
#' \strong{Notation.} \eqn{F = (f_{ij})}{F = (f_ij)} the \eqn{I \times J}{I by
#' J} table, \eqn{n = \sum f_{ij}}{n = sum f_ij}, \eqn{P = F/n}, masses
#' \eqn{r = P1}, \eqn{c = P^\top 1}{c = P'1}, \eqn{D_r}, \eqn{D_c} their
#' diagonal matrices.
#'
#' \strong{Estimator.} The SVD \deqn{D_r^{-1/2} (P - r c^\top) D_c^{-1/2} =
#' U \Phi V^\top}{Dr^-1/2 (P - r c') Dc^-1/2 = U Phi V'} (eq. 24.5), with
#' the \eqn{K \le \min(I, J) - 1}{K <= min(I, J) - 1} dimensions of
#' singular value \eqn{\phi_k > 10^{-12} \max(\phi_1, 1)}{phi_k >
#' 1e-12 max(phi_1, 1)} kept (\eqn{\phi_1 \le 1}{phi_1 <= 1}, so a
#' table independent up to rounding has none). Row standard
#' coordinates \eqn{D_r^{-1/2} U}{Dr^-1/2 U} (`rows`), principal
#' \eqn{D_r^{-1/2} U \Phi}{Dr^-1/2 U Phi} (`rowp`); columns likewise with
#' \eqn{D_c} and \eqn{V} (`cols`, `colp`). Borg and Groenen's row
#' principal map (eq. 24.6) is `rowp` with `cols`. Principal inertias
#' \eqn{\phi_k^2}{phi_k^2} sum to the total inertia \eqn{\chi^2/n}{chisq /
#' n}, \eqn{\chi^2}{chisq} Pearson's statistic of independence on \eqn{(I -
#' 1)(J - 1)} degrees of freedom (`chisq`, `df`; the statistic is a test
#' only for counts).
#'
#' \strong{Contributions.} Row \eqn{i}: inertia `rin` \eqn{= r_i
#' d_i^2}{= r_i d_i^2}, \eqn{d_i^2 = \sum_k f_{ik}^2}{d_i^2 = sum_k
#' f_ik^2} its squared chi-square distance to the centroid (\eqn{f} the
#' principal coordinates); contribution to axis \eqn{k} `rctr` \eqn{= r_i
#' f_{ik}^2 / \phi_k^2}{= r_i f_ik^2 / phi_k^2}; share of its inertia on
#' axis \eqn{k} `rcor` \eqn{= f_{ik}^2 / d_i^2}{= f_ik^2 / d_i^2}. Columns
#' likewise (`cin`, `cctr`, `ccor`).
#'
#' \strong{Conventions.} The sign of each axis is arbitrary. Rows
#' and columns with equal profiles get equal coordinates (distributional
#' equivalence). A row or column of zeros is refused, and so is a table
#' of fewer than two rows or columns or one whose rows and columns are
#' exactly independent (no dimension). Supplementary
#' points, multiple and joint correspondence analysis are not done.
#'
#' \strong{Algorithm.} One singular value decomposition of the matrix
#' above.
#'
#' \strong{Assumptions.} The map is descriptive and assumes no model; the
#' chi-square statistic tests independence only for counts of
#' independent units.
#'
#' Reproduces Borg and Groenen (2005) Tables 24.6 and 24.7 (crime rates of
#' 10 U.S. states): singular values .195, .143, .123, .086, .014, .002.
#'
#' @param tbl A non-negative numeric matrix (a two-way table).
#' @return A list of class `corran`: `sv`, `inertia`, `share`, `total`,
#'   `chisq`, `df`, `rmass`, `cmass`, `rowp`, `rows`, `colp`, `cols`,
#'   `rin`, `cin`, `rctr`, `rcor`, `cctr` and `ccor`.
#' @references Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling: Theory and Applications*, 2nd ed. Springer,
#'   section 24.2, pp. 526-537. \doi{10.1007/0-387-28981-X}
#'
#'   Greenacre, M. J. (1984). *Theory and Applications of Correspondence
#'   Analysis*. Academic Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Borg and Groenen (2005), Table 24.3: seats by country and faction
#' tbl <- matrix(c(8, 39, 25, 3, 13, 9, 30, 11, 2, 10, 7, 6, 39, 1, 2), 5,
#'               dimnames = list(c("BE", "DE", "IT", "LU", "NL"),
#'                               c("CD", "Soc", "Other")))
#' ca <- corran(tbl)
#' ca$share
#' plot(ca)
#' @seealso [ctabx()] for the table and its residuals.
#' @family scaling
#' @export
corran <- function(tbl) {
  r <- .sv("corran", list(tbl = tbl))
  .svnames(r, tbl)
}

#' Weighted Euclidean biplot
#'
#' Approximates any dissimilarity between the rows (cases) of a data
#' matrix by a weighted Euclidean distance, estimating one weight per
#' variable, and then draws the biplot of the weighted data with the
#' decomposition of its inertia into axes, cases and variables (Greenacre
#' and Groenen 2016). The weights show how much each variable counts in
#' the dissimilarity chosen.
#'
#' @details
#' \strong{Notation.} \eqn{X} the \eqn{n \times m}{n by m} data,
#' \eqn{\delta_{ij}}{delta_ij} the given dissimilarities, masses \eqn{r_i
#' \ge 0}{r_i >= 0} scaled to sum to 1 (equal by default), \eqn{d_{ij}(w)
#' = (\sum_k w_k^2 (x_{ik} - x_{jk})^2)^{1/2}}{d_ij(w) = sqrt(sum_k w_k^2
#' (x_ik - x_jk)^2)}.
#'
#' \strong{Weights.} Minimise \deqn{\sigma^2(w) = \frac{\sum_{i<j} r_i r_j
#' (\delta_{ij} - d_{ij}(w))^2}{\sum_{i<j} r_i r_j \delta_{ij}^2}}{sigma^2(w)
#' = sum_(i<j) r_i r_j (delta_ij - d_ij(w))^2 / sum_(i<j) r_i r_j
#' delta_ij^2} (eq. 10) by majorisation (Appendix 1): from \eqn{w = 1},
#' \eqn{w_k \leftarrow b_k(w) / a_k}{w_k <- b_k(w) / a_k} with \eqn{a_k =
#' \sum_{i<j} r_i r_j (x_{ik} - x_{jk})^2}{a_k = sum_(i<j) r_i r_j (x_ik -
#' x_jk)^2} and \eqn{b_k(w) = w_k \sum_{i<j} r_i r_j \delta_{ij} (x_{ik} -
#' x_{jk})^2 / d_{ij}(w)}{b_k(w) = w_k sum_(i<j) r_i r_j delta_ij (x_ik -
#' x_jk)^2 / d_ij(w)} (terms with \eqn{d_{ij} = 0} dropped), until
#' \eqn{\sigma^2}{sigma^2} changes by a relative `tol`; it never increases.
#' `tucker` is the squared congruence \eqn{(\sum r_i r_j \delta_{ij}
#' d_{ij})^2 / (\sum r_i r_j \delta_{ij}^2 \sum r_i r_j d_{ij}^2)}{(sum r r
#' delta d)^2 / (sum r r delta^2 sum r r d^2)} (eq. 11). The weights are in
#' the units of \eqn{\delta / x}{delta / x}.
#'
#' \strong{Biplot.} \eqn{Y = (I - 1 r^\top) X}{Y = (I - 1r')X}, \eqn{D_w =
#' \mathrm{diag}(w^2)}{Dw = diag(w^2)}, the SVD \eqn{D_r^{1/2} Y D_w^{1/2} =
#' U D_\alpha V^\top}{Dr^1/2 Y Dw^1/2 = U Dalpha V'} (eqs. 4-5); row
#' principal coordinates \eqn{F = D_r^{-1/2} U D_\alpha}{F = Dr^-1/2 U
#' Dalpha} (`rowp`), principal axes \eqn{D_w^{-1/2} V}{Dw^-1/2 V} (`axes`),
#' column standard coordinates \eqn{D_w^{1/2} V}{Dw^1/2 V} (`cols`) and
#' contribution coordinates \eqn{V} (`colc`) (eqs. 6-9). Inertias
#' \eqn{\alpha_k^2}{alpha_k^2}; `rctr` \eqn{= r_i f_{ik}^2 /
#' \alpha_k^2}{= r_i f_ik^2 / alpha_k^2}, `rcor` \eqn{= r_i f_{ik}^2 /
#' \sum_l r_i f_{il}^2}{= r_i f_ik^2 / sum_l r_i f_il^2}, `cctr` \eqn{=
#' v_{jk}^2}{= v_jk^2}, `ccor` \eqn{= \alpha_k^2 v_{jk}^2 / \sum_l
#' \alpha_l^2 v_{jl}^2}{= alpha_k^2 v_jk^2 / sum_l alpha_l^2 v_jl^2}. At the
#' optimum the weighted sum of squared dissimilarities splits into the
#' inertia and the error (Greenacre and Groenen 2016, section 4).
#'
#' \strong{The paper's printed shares.} For the 41 Catalan counties of
#' their section 5 (arc cos distances of the proportions, equal masses)
#' `webip()` gives the printed weights (1.61, 2.10, 2.23, 1.52, 1.47,
#' 1.31, 0.90, 5.37) and the printed congruence 0.989, but the inertia
#' shares 58.6% and 29.6%, not the printed 54.2% and 37.1%. The printed
#' shares are those of the SVD with \eqn{D_w = \mathrm{diag}(w)}{Dw =
#' diag(w)} (54.23% and 37.06% with the estimated weights): the paper's
#' biplot puts the weights themselves, not their squares, on the
#' diagonal of \eqn{D_w}{Dw}, which does not reproduce the fitted
#' distances of its eq. 2. Masses (equal) and centring (columns, by the
#' masses) are not the cause: double centring gives the same split. This
#' function keeps \eqn{D_w = \mathrm{diag}(w^2)}{Dw = diag(w^2)}, so that
#' distances between rows of `rowp` (all dimensions) are the fitted
#' \eqn{d_{ij}(w)}{d_ij(w)}.
#'
#' \strong{Assumptions.} A constant column is refused (it gets no weight).
#' For Euclidean distances of standardised data the weights are the
#' inverse standard deviations and the biplot is that of principal
#' components; for chi-square distances it is correspondence analysis.
#' Calibrated biplot axes are not drawn.
#'
#' @param X A numeric matrix, cases by variables.
#' @param D The dissimilarities between the rows of `X` (a square matrix).
#' @param mass `NULL` for equal masses, or one non-negative mass per row.
#' @param maxit The most majorisation steps. Default `1000`.
#' @param tol The convergence tolerance on the relative change of
#'   \eqn{\sigma^2}{sigma^2}. Default `1e-10`.
#' @return A list of class `webip`: `w`, `stress` (\eqn{\sigma^2}{sigma^2}),
#'   `tucker`, `iter`, `conv`, `dw` (the weighted distances), `mass`, `sv`,
#'   `inertia`, `share`, `rowp`, `axes`, `cols`, `colc`, `rctr`, `rcor`,
#'   `cctr` and `ccor`.
#' @references Greenacre, M. J. and Groenen, P. J. F. (2016). Weighted
#'   Euclidean biplots. *Journal of Classification*, 33(3), 442-459.
#'   \doi{10.1007/s00357-016-9213-7}
#'
#'   Gabriel, K. R. (1971). The biplot graphic display of matrices with
#'   application to principal component analysis. *Biometrika*, 58(3),
#'   453-467. \doi{10.1093/biomet/58.3.453}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' P <- prop.table(matrix(rpois(60, 20), 12), 1)
#' D <- acos(pmin(sqrt(P) %*% t(sqrt(P)), 1))  # Bhattacharyya distance
#' b <- webip(P, D)
#' b$w
#' plot(b)
#' @seealso [corran()]; [smacf()] with `cons` for constrained MDS.
#' @family scaling
#' @export
webip <- function(X, D, mass = NULL, maxit = 1000, tol = 1e-10) {
  r <- .sv("webip", list(X = X, D = D, mass = mass, maxit = maxit,
                         tol = tol))
  .svnames(r, X)
}

#' Vector model of unfolding
#'
#' Tucker's vector model for preferences or ratings of objects by
#' individuals: the objects are points and each individual a direction,
#' so that the projections of the points on an individual's direction
#' reproduce that individual's preferences (Borg and Groenen 2005, section
#' 16.2). With `xs` the object configuration is given and only the
#' directions are fitted (external analysis).
#'
#' @details
#' \strong{Estimator.} With \eqn{P} the \eqn{n \times N}{n by N}
#' preferences (objects by individuals; larger = more preferred) minimise
#' \deqn{L(X; Y) = \lVert X Y^\top - P \rVert^2}{L(X; Y) = ||X Y' - P||^2}
#' (eq. 16.1). Internal: \eqn{P = K \Lambda L^\top}{P = K Lambda L'}, \eqn{X}
#' the first `ndim` columns of \eqn{K \Lambda}{K Lambda} (`coords`),
#' \eqn{Y} those of \eqn{L} (`vectors`, orthonormal columns), the
#' Eckart-Young solution; any \eqn{X M}, \eqn{Y M^{-\top}}{Y M^-T} fits as
#' well (Borg and Groenen 2005, p. 340), so the scaling chosen here is a
#' convention, not an estimate. External: \eqn{Y =
#' P^\top X (X^\top X)^{-1}}{Y = P'X (X'X)^-1}. `fit` \eqn{= 1 - L /
#' \lVert P \rVert^2}{= 1 - L / ||P||^2}. With `ctr = TRUE` each
#' individual's column is centred first (the usual MDPREF practice; the
#' book's loss is on \eqn{P} as given).
#'
#' \strong{Unit-length vectors} (`unit = TRUE`, eq. 16.2): minimise
#' \eqn{L(X; Y)} subject to \eqn{\operatorname{diag}(Y Y^\top) =
#' \operatorname{diag}(I)}{diag(Y Y') = diag(I)}, every individual a unit
#' vector \eqn{y_j}; the indeterminacy is then a rotation only.
#' Internal: the start is the sequential Mdpref solution (Chang and
#' Carroll 1969) as the book describes it, the SVD fit above with each
#' row of \eqn{Y} divided by its length; its loss is `rss0`. From there
#' alternating least squares, each step lowering \eqn{L}: \eqn{X = P Y
#' (Y^\top Y)^{-1}}{X = P Y (Y'Y)^-1}, then for every \eqn{j}
#' \deqn{y_j = \arg\min_{\lVert y \rVert = 1} \lVert X y - p_j
#' \rVert^2 = (X^\top X - \mu_j I)^{-1} X^\top p_j,}{y_j = argmin_(||y||
#' = 1) ||X y - p_j||^2 = (X'X - mu_j I)^-1 X'p_j,} \eqn{\mu_j}{mu_j} below or
#' at the smallest eigenvalue \eqn{\lambda_{\min}}{lambda_min} of
#' \eqn{X^\top X}{X'X}, the root of \eqn{\sum_k g_k^2 / (\lambda_k -
#' \mu)^2 = 1}{sum_k g_k^2 / (lambda_k - mu)^2 = 1}, \eqn{g = V^\top
#' X^\top p_j}{g = V'X'p_j} in the eigenvectors \eqn{V} (bisection; when
#' \eqn{g} has no weight on the eigenvectors of
#' \eqn{\lambda_{\min}}{lambda_min} and the sum is at most 1 at
#' \eqn{\mu = \lambda_{\min}}{mu = lambda_min}, those take the rest of
#' the unit length), the global minimum on the sphere. Stop when
#' \eqn{L} falls by at most `tol` times its value, or after `maxit`
#' steps (`conv`, `iter`). The result is a local minimum; Schonemann and
#' Borg (1983, cited by the book) show that the model is testable and
#' that the sequential Mdpref solution can mislead: compare `rss0` and
#' `rss`. External (`xs` given): only the \eqn{y_j} step, `rss0` being
#' the unrestricted external loss. A column of \eqn{P} with no part in
#' the first `ndim` dimensions has no direction and is refused.
#' Ordinal preferences are not done.
#'
#' \strong{Notation.} \eqn{n} objects and \eqn{N} individuals;
#' \eqn{P} the \eqn{n \times N}{n by N} preferences and \eqn{p_j} its
#' column for individual \eqn{j}; \eqn{X} the \eqn{n \times}{n by}
#' `ndim` object coordinates (`coords`); \eqn{Y} the \eqn{N \times}{N by}
#' `ndim` directions (`vectors`) with rows \eqn{y_j}.
#'
#' \strong{Assumptions.} The preferences are numbers on an interval scale
#' for each individual (the fit is to their values, not their ranks), and
#' each individual's preference rises linearly along one direction of the
#' object space, with no ideal point at which it peaks (for that, see the
#' ideal-point models of unfolding).
#'
#' @param P A numeric matrix of preferences, objects by individuals.
#' @param ndim The dimensions. Default `2`.
#' @param ctr `TRUE` to centre each individual's preferences. Default `FALSE`.
#' @param xs `NULL` (internal analysis: the configuration is fitted), or
#'   a given object configuration (objects by dimensions).
#' @param unit `TRUE` for unit-length individual vectors (eq. 16.2).
#'   Default `FALSE`.
#' @param maxit,tol With `unit = TRUE`, the step limit and the relative
#'   tolerance on the loss. Defaults `maxit = 500`, `tol = 1e-10`.
#' @return A list of class `vecunf`: `coords`, `vectors`, `sv` (the
#'   singular values, internal analysis), `rss` and `fit`; with
#'   `unit = TRUE` also `rss0`, `iter` and `conv`.
#' @references Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling: Theory and Applications*, 2nd ed. Springer,
#'   section 16.2, pp. 336-342. \doi{10.1007/0-387-28981-X}
#'
#'   Tucker, L. R. (1960). Intra-individual and inter-individual
#'   multidimensionality. In H. Gulliksen and S. Messick (eds.),
#'   *Psychological Scaling: Theory and Applications*, 155-167. Wiley.
#'
#'   Chang, J. J. and Carroll, J. D. (1969). *How to use MDPREF, a
#'   computer program for multidimensional analysis of preference data*.
#'   Computer manual. Bell Labs, Murray Hill, NJ.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' P <- matrix(rnorm(40), 8)
#' v <- vecunf(P, ctr = TRUE)
#' v$fit
#' plot(v)
#' u <- vecunf(P, ctr = TRUE, unit = TRUE)
#' c(u$rss0, u$rss)
#' @seealso [smunf()] for the ideal-point model.
#' @family scaling
#' @export
vecunf <- function(P, ndim = 2, ctr = FALSE, xs = NULL, unit = FALSE,
                   maxit = 500, tol = 1e-10) {
  r <- .sv("vecunf", list(P = P, ndim = ndim, ctr = ctr, xs = xs,
                          unit = unit, maxit = maxit, tol = tol))
  .svnames(r, P)
}

#' Row and column names from the input onto the parts of a result.
#' @noRd
.svnames <- function(r, M) {
  rn <- rownames(M)
  cn <- colnames(M)
  rk <- c("rowp", "rows", "rctr", "rcor", "coords")
  ck <- c("colp", "cols", "colc", "cctr", "ccor", "axes", "vectors")
  for (k in intersect(rk, names(r))) {
    if (!is.null(rn) && is.matrix(r[[k]])) rownames(r[[k]]) <- rn
  }
  for (k in intersect(ck, names(r))) {
    if (!is.null(cn) && is.matrix(r[[k]])) rownames(r[[k]]) <- cn
  }
  for (k in intersect(c("rmass", "rin", "mass"), names(r))) {
    names(r[[k]]) <- rn
  }
  for (k in intersect(c("cmass", "cin", "w"), names(r))) {
    names(r[[k]]) <- cn
  }
  r
}
