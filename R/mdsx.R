# Scaling, special solutions: unidimensional scaling, asymmetric
# proximities and the additive constant (kernels in src/smx.cpp and
# src/scx.cpp, through the table of src/svla.cpp).

#' Unidimensional scaling
#'
#' Metric scaling in one dimension (Borg and Groenen 2005, section 13.5):
#' with \eqn{m = 1} stress depends on the order of the points, so the
#' problem is combinatorial, and SMACOF stops at one of many local minima.
#' The order is searched by local pairwise interchange from the order of
#' the first classical-scaling dimension and from `nstart` random orders;
#' `exact = TRUE` tries every order (at most 10 objects).
#'
#' @details
#' \strong{Notation.} \eqn{\delta_{ij}}{delta_ij} the dissimilarities of
#' \eqn{n} objects, \eqn{w_{ij} \ge 0}{w_ij >= 0} weights (both made
#' symmetric by averaging \eqn{(i, j)} and \eqn{(j, i)}), \eqn{x} the
#' coordinates, \eqn{V} the weighted Laplacian (\eqn{v_{ij} = -w_{ij}},
#' \eqn{v_{ii} = \sum_{j \ne i} w_{ij}}{v_ii = sum_(j != i) w_ij}) and
#' \eqn{V^{+}} its Moore-Penrose inverse.
#'
#' \strong{Estimator.} Raw stress in one dimension is
#' \deqn{\sigma_r(x) = \sum_{i<j} w_{ij} (\delta_{ij} - |x_i - x_j|)^2 =
#' \eta_\delta^2 + x^\top V x - 2 x^\top s(\psi),}{sigma_r(x) = sum_(i<j)
#' w_ij (delta_ij - |x_i - x_j|)^2 = eta_delta^2 + x'Vx - 2 x's(psi),}
#' with \eqn{s_i(\psi) = \sum_j w_{ij} \delta_{ij} \mathrm{sign}(\psi_i -
#' \psi_j)}{s_i(psi) = sum_j w_ij delta_ij sign(psi_i - psi_j)}, \eqn{\psi}{psi}
#' the ranks of \eqn{x} (eq. 13.2-13.3). For a fixed order the minimum is
#' \eqn{x = V^{+} s(\psi)}{x = V^+ s(psi)}, and \eqn{\sigma_r = \eta_\delta^2
#' - t(\psi)}{sigma_r = eta_delta^2 - t(psi)} when \eqn{x} keeps that order,
#' \eqn{t(\psi) = s^\top V^{+} s}{t(psi) = s' V^+ s} (eq. 13.4, Defays 1978):
#' the order maximising \eqn{t} gives the global minimum.
#'
#' \strong{Algorithm.} From each start order: local pairwise interchange
#' (the first interchange of two objects that raises \eqn{t} by a relative
#' \eqn{10^{-13}} is taken, until none does), then \eqn{x = V^{+} s}{x = V^+
#' s}; when the order of \eqn{x} differs from the order searched, the search
#' restarts from it (at most 100 rounds). A pass costs \eqn{O(n^4)}. The
#' start orders are the first classical-scaling coordinate and `nstart`
#' permutations drawn as `sample.int(n)` draws them after
#' `set.seed(seed)`. The order with the largest \eqn{t} is kept; `starts`
#' holds the raw stress of each start, `nlocal` the number of distinct
#' values. `exact = TRUE` evaluates every order (an order and its reverse
#' once), the global minimum, and returns neither. Dynamic programming
#' (Hubert and Arabie 1986) and Pliner's smoothing are not done.
#'
#' \strong{Assumptions and conventions.} Ties in the order give an
#' interchange no gain and are kept. The sign (left-right) of the scale is
#' arbitrary; the coordinates sum to 0 when the weights connect all objects.
#'
#' @param D A square matrix of dissimilarities (zero diagonal).
#' @param w `NULL` for equal weights, or a matrix of weights like `D`.
#' @param nstart The number of random start orders (0 for the
#'   classical-scaling start only). Default 10.
#' @param seed The seed of the random orders, as [set.seed()] takes it.
#'   Default 42.
#' @param exact `TRUE` to try every order (at most 10 objects).
#' @return A list of class `udscl`: `coords` (one per object), `stress`
#'   (\eqn{\sigma_r}{sigma_r}), `nstress` (\eqn{\sigma_r / \sum w
#'   \delta^2}{sigma_r / sum w delta^2}), `order` (the objects from left
#'   to right), `t`, and without `exact` `starts` and `nlocal`.
#' @references Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling: Theory and Applications*, 2nd ed. Springer,
#'   section 13.5, pp. 278-281. \doi{10.1007/0-387-28981-X}
#'
#'   Defays, D. (1978). A short note on a method of seriation. *British
#'   Journal of Mathematical and Statistical Psychology*, 31(1), 49-53.
#'   \doi{10.1111/j.2044-8317.1978.tb00571.x}
#'
#'   Hubert, L. J. and Arabie, P. (1986). Unidimensional scaling and
#'   combinatorial optimization. In J. de Leeuw et al. (eds.),
#'   *Multidimensional Data Analysis*, 181-196. DSWO Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(0, 1, 3, 6, 10)
#' D <- abs(outer(x, x, "-")) + 0.1 * (1 - diag(5))
#' udscl(D)$coords
#' udscl(D, exact = TRUE)$order
#' @seealso [smacf()] for two and more dimensions.
#' @family scaling
#' @export
udscl <- function(D, w = NULL, nstart = 10, seed = 42, exact = FALSE) {
  .sv("udscl", list(D = D, w = w, nstart = nstart, seed = seed,
                    exact = exact))
}

#' Models of asymmetric proximities
#'
#' Two models of Borg and Groenen (2005, chapter 23) for a square table of
#' proximities that is not symmetric (calls from one district to another,
#' offenders moving between areas, transfers between units). `"gower"`
#' splits the table into its symmetric and skew-symmetric parts and
#' decomposes the skew-symmetric part into bimensions (Gower 1977);
#' `"slide"` fits the slide-vector model (De Leeuw and Heiser 1982,
#' Zielman and Heiser 1993): distances in one configuration plus a common shift.
#'
#' @details
#' \strong{Notation.} \eqn{P = (p_{ij})}{P = (p_ij)} the \eqn{n \times n}{n by
#' n} table, rows the first (from) and columns the second (to) object.
#'
#' \strong{Gower model.} \eqn{P = M + N} with \eqn{M = (P + P^\top)/2}{M =
#' (P + P')/2} symmetric and \eqn{N = (P - P^\top)/2}{N = (P - P')/2}
#' skew-symmetric (eqs. 23.1-23.3); off the diagonal \eqn{\sum p_{ij}^2 =
#' \sum m_{ij}^2 + \sum n_{ij}^2}{sum p_ij^2 = sum m_ij^2 + sum n_ij^2}
#' (`sstot`, `sssym`, `ssskew`). The singular values of \eqn{N} come in
#' equal pairs \eqn{\phi_k}{phi_k} (eq. 23.6). For bimension \eqn{k},
#' \eqn{u} the left singular vector \eqn{2k - 1} and \eqn{v = -N u /
#' \phi_k}{v = -N u / phi_k}, the coordinates are \eqn{\sqrt{\phi_k}(u_i,
#' v_i)}{sqrt(phi_k) (u_i, v_i)} (columns \eqn{2k - 1}, \eqn{2k} of
#' `coords`), so that the bimension alone gives \deqn{n_{ij} \approx x_{i1}
#' x_{j2} - x_{i2} x_{j1},}{n_ij ~ x_i1 x_j2 - x_i2 x_j1,} twice the signed
#' area of the triangle of the origin, \eqn{i} and \eqn{j}: positive when
#' \eqn{j} lies anticlockwise from \eqn{i}. `share` is each bimension's
#' part \eqn{2\phi_k^2 / \sum n_{ij}^2}{2 phi_k^2 / sum n_ij^2} of the
#' skew-symmetric sum of squares. A bimension can be rotated freely; its
#' axes have no meaning. With \eqn{n} odd one singular value is 0.
#'
#' \strong{Slide-vector model.} \deqn{d_{ij} = \lVert x_i + z - x_j
#' \rVert}{d_ij = ||x_i + z - x_j||} (eq. 23.9), fitted by SMACOF unfolding
#' of the \eqn{2n} points \eqn{x_i} (rows) and \eqn{y_j = x_j - z}
#' (columns) under the external constraint \eqn{[X; Y] = E [X; z^\top]}{[X;
#' Y] = E [X; z']}, \eqn{E = [I, 0; I, -1]} (Borg and Groenen 2005, section
#' 23.7), with the constrained majorisation of [smacf()] (weights 1 between
#' the sets on cells observed, the diagonal \eqn{p_{ii}}, when given, fitted
#' by \eqn{\lVert z \rVert}{||z||}). The start is classical scaling of
#' \eqn{M} with \eqn{z = 0}; `stress` is the raw stress. Here \eqn{P} must
#' be dissimilarities (non-negative); a similarity table (counts) is
#' turned into dissimilarities first, for example by the gravity model the
#' book uses (not done here).
#'
#' @param P A square matrix of asymmetric proximities, `NA` allowed on the
#'   diagonal.
#' @param model `"gower"` (the default) or `"slide"`.
#' @param ndim The dimensions of the slide-vector model. Default 2.
#' @inheritParams smacf
#' @return A list of class `asymds`. `"gower"`: `M`, `N`, `sstot`,
#'   `sssym`, `ssskew`, `sv` (one \eqn{\phi_k}{phi_k} per bimension),
#'   `share` and `coords` (objects by two columns per bimension).
#'   `"slide"`: `coords` (\eqn{x}), `cols` (\eqn{y = x - z}), `slide`
#'   (\eqn{z}), `stress`, `iter` and `conv`.
#' @references Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling: Theory and Applications*, 2nd ed. Springer,
#'   chapter 23, pp. 495-518. \doi{10.1007/0-387-28981-X}
#'
#'   Gower, J. C. (1977). The analysis of asymmetry and orthogonality. In
#'   J. R. Barra et al. (eds.), *Recent Developments in Statistics*,
#'   109-123. North-Holland.
#'
#'   Zielman, B. and Heiser, W. J. (1993). Analysis of asymmetry by a
#'   slide-vector. *Psychometrika*, 58(1), 101-114.
#'   \doi{10.1007/BF02294474}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Borg and Groenen (2005), eq. 23.4: four Morse codes
#' P <- matrix(c(92, 5, 4, 8, 4, 84, 38, 62, 6, 37, 87, 17, 13, 31, 17, 88),
#'             4)
#' asymds(P)$sv
#' set.seed(1)
#' x <- matrix(rnorm(12), 6)
#' P2 <- as.matrix(dist(rbind(x + rep(c(0.5, 0), each = 6), x)))[1:6, 7:12]
#' asymds(P2, model = "slide")$slide
#' @seealso [smunf()] for unfolding of the full table.
#' @family scaling
#' @export
asymds <- function(P, model = "gower", ndim = 2, maxit = 300, tol = 1e-6) {
  .sv("asymds", list(P = P, model = model, ndim = ndim, maxit = maxit,
                     tol = tol))
}

#' Additive constant for Euclidean dissimilarities
#'
#' The smallest constant \eqn{c} that, added to every dissimilarity off
#' the diagonal, makes the matrix Euclidean: the distances of points in at
#' most \eqn{n - 2} dimensions (Cailliez 1983; Borg and Groenen 2005,
#' section 19.3); or, with `type = "ma"`, the statistical constant of
#' Messick and Abelson (1956) for fallible data in `ndim` dimensions
#' (Borg and Groenen 2005, section 19.4).
#'
#' @details
#' \strong{Notation.} \eqn{\Delta}{Delta} the dissimilarities,
#' \eqn{\delta^*_{ij} = \delta_{ij} + c}{delta*_ij = delta_ij + c} off the
#' diagonal and 0 on it, \eqn{J = I - 11^\top/n}{J = I - 11'/n} and
#' \deqn{B^*(c) = -\tfrac{1}{2} J (\Delta^*)^{(2)} J = B + 2 c B_r +
#' \tfrac{c^2}{2} J,}{B*(c) = -(1/2) J (Delta*)^(2) J = B + 2 c B_r + (c^2/2)
#' J,} \eqn{B} and \eqn{B_r} the doubly centred \eqn{-\frac{1}{2}\delta^2}{-
#' delta^2 / 2} and \eqn{-\frac{1}{2}\delta}{- delta / 2} (eq. 19.2).
#' \eqn{\Delta^*}{Delta*} is Euclidean exactly when \eqn{B^*(c)}{B*(c)} is
#' positive semidefinite, and Cailliez (1983) shows that this holds for
#' every \eqn{c \ge c^*}{c >= c*}, \eqn{c^*}{c*} the largest real eigenvalue
#' of \eqn{\begin{pmatrix} 0 & 2B \\ -I & -4B_r \end{pmatrix}}{[0, 2B; -I,
#' -4B_r]} (eq. 19.4).
#'
#' \strong{Algorithm.} \eqn{c^*}{c*} is found as the boundary of positive
#' semidefiniteness: bisection on \eqn{c} between \eqn{-\min_{i \ne j}
#' \delta_{ij}}{-min_(i != j) delta_ij} (below it a dissimilarity turns
#' negative) and an upper value doubled from \eqn{\max(1, \max \delta)}{max(1,
#' max delta)} until \eqn{B^*}{B*} is positive semidefinite, the test being
#' the smallest eigenvalue (cyclic Jacobi) at least \eqn{-10^{-12}} times
#' the largest absolute one; bisection stops at a relative width
#' \eqn{10^{-13}}. When the matrix is already Euclidean at the lower end,
#' that \eqn{c} is returned with `floor = TRUE` (no smaller constant keeps
#' the dissimilarities non-negative). The \eqn{2n \times 2n}{2n by 2n}
#' non-symmetric eigenproblem is not solved; the two agree at the
#' tolerance of the test.
#'
#' \strong{Assumptions.} \eqn{\Delta}{Delta} symmetric (to \eqn{10^{-10}}),
#' its diagonal ignored. The constant is algebraic (error-free data): with
#' fallible data it is too large for the true dimensionality: see
#' `type = "ma"`.
#'
#' \strong{Messick-Abelson constant} (`type = "ma"`). With error the
#' \eqn{n - r}{n - r} small eigenvalues of \eqn{B^*(c)}{B*(c)}, \eqn{r}
#' = `ndim`, are assumed to scatter around zero, so their sum is zero and
#' the trace equals the sum of the \eqn{r} largest (eq. 19.5-19.6):
#' \deqn{\operatorname{tr} B^*(c) = \sum_{k=1}^{r} q_k^\top B^*(c)\, q_k,}{tr
#' B*(c) = sum_(k=1..r) q_k' B*(c) q_k,} \eqn{q_k} the unit eigenvectors of
#' the \eqn{r} largest eigenvalues (eq. 19.7). With the \eqn{q_k} held
#' fixed this is the quadratic \eqn{a c^2 + b c + d = 0}{a c^2 + b c + d =
#' 0}, \deqn{a = \tfrac{1}{2}\bigl(n - 1 - \textstyle\sum_k q_k^\top J q_k
#' \bigr),\; b = 2\bigl(\operatorname{tr} B_r - \textstyle\sum_k q_k^\top
#' B_r q_k\bigr),\; d = \operatorname{tr} B - \textstyle\sum_k q_k^\top B
#' q_k.}{a = (n - 1 - sum_k q_k' J q_k) / 2, b = 2 (tr B_r - sum_k q_k' B_r
#' q_k), d = tr B - sum_k q_k' B q_k.}
#' \strong{Algorithm} (as the book describes it): start at \eqn{c^{[0]}}{c[0]}
#' = `c0`, by default the constant that removes every violation of the
#' triangle inequality, \eqn{\max(0, \max_{i,j,k} \delta_{ij} - \delta_{ik}
#' - \delta_{kj})}{max(0, max_(i,j,k) delta_ij - delta_ik - delta_kj)}
#' (p. 424; the book advises a start too large rather than too small);
#' take the eigenvectors of \eqn{B^*(c^{[k]})}{B*(c[k])} (cyclic Jacobi),
#' solve the quadratic and keep its larger real root as
#' \eqn{c^{[k+1]}}{c[k+1]} (the book discards the smaller root because it
#' leaves triangle inequalities violated); stop when
#' \eqn{|c^{[k+1]} - c^{[k]}| \le}{|c[k+1] - c[k]| <=} `tol`
#' \eqn{\max(1, |c^{[k]}|)}{max(1, |c[k]|)} or after `maxit` steps
#' (`conv`); `maxit = 1` is the single step of the book's example. No real
#' root is refused with a request for a larger `c0`. The result is an
#' estimate: \eqn{B^*(c)}{B*(c)} need not be positive semidefinite (see
#' `ev`), and a start that is too small can pick the wrong eigenvectors.
#' When the \eqn{r}-th and \eqn{(r+1)}-th eigenvalues tie, the
#' \eqn{q_k} are not unique and the step depends on the Jacobi order.
#'
#' Reproduces Borg and Groenen (2005) section 19.3: for the distances on a
#' circle of Table 19.1, \eqn{c = 1.291}; and section 19.4: for the grid of
#' Figure 19.3 with \eqn{\delta = d - 1}{delta = d - 1}, \eqn{c^{[0]} = 4}{c[0]
#' = 4} and \eqn{r = 2} one step gives the roots \eqn{-0.55} and
#' \eqn{0.997}, and the iteration reaches the true \eqn{c = 1}.
#'
#' @param D A symmetric matrix of dissimilarities, for `addcst()`.
#' @param type `"cailliez"` (the smallest Euclidean constant, the default)
#'   or `"ma"` (Messick-Abelson).
#' @param ndim With `type = "ma"`, the dimensionality \eqn{r}, from 1 to
#'   \eqn{n - 2}. Default 2.
#' @param c0 With `type = "ma"`, the start \eqn{c^{[0]}}{c[0]}; `NULL`
#'   for the triangle-inequality constant.
#' @param maxit,tol With `type = "ma"`, the step limit and relative
#'   tolerance of the iteration: 100 and `1e-10` by default.
#' @return A list of class `addcst`: `c`, `D` (the dissimilarities plus
#'   \eqn{c} off the diagonal), `ev` (the eigenvalues of
#'   \eqn{B^*(c)}{B*(c)}, decreasing), `ev0` (those of \eqn{B^*(0)}{B*(0)})
#'   and `floor`; with `type = "ma"` also `type`, `ndim`, `c0`, `cs` (the
#'   path \eqn{c^{[0]}, c^{[1]}, \dots}{c[0], c[1], ...}), `roots` (both
#'   roots of the last quadratic), `iter` and `conv` (`floor` is `FALSE`).
#' @references Cailliez, F. (1983). The analytical solution of the
#'   additive constant problem. *Psychometrika*, 48(2), 305-308.
#'   \doi{10.1007/BF02294026}
#'
#'   Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
#'   Scaling: Theory and Applications*, 2nd ed. Springer, section 19.3,
#'   pp. 418-419, and section 19.4, pp. 420-424.
#'   \doi{10.1007/0-387-28981-X}
#'
#'   Messick, S. J. and Abelson, R. P. (1956). The additive constant
#'   problem in multidimensional scaling. *Psychometrika*, 21(1), 1-15.
#'   \doi{10.1007/bf02289083}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Borg and Groenen (2005), Table 19.1: arcs on a unit circle
#' D <- matrix(c(0, pi, pi / 4, pi / 2, pi, 0, 3 * pi / 4, pi / 2,
#'               pi / 4, 3 * pi / 4, 0, 3 * pi / 4,
#'               pi / 2, pi / 2, 3 * pi / 4, 0), 4)
#' addcst(D)$c
#' # section 19.4: a grid of nine points, distances minus 1
#' X <- expand.grid(1:3, 1:3)
#' G <- as.matrix(dist(X)) - 1
#' diag(G) <- 0
#' addcst(G, type = "ma", c0 = 4, maxit = 1)$roots
#' @seealso [cmdsf()] (its `ev` shows negative eigenvalues).
#' @family scaling
#' @export
addcst <- function(D, type = "cailliez", ndim = 2, c0 = NULL, maxit = 100,
                   tol = 1e-10) {
  .sv("addcst", list(D = D, type = type, ndim = ndim, c0 = c0,
                     maxit = maxit, tol = tol))
}
