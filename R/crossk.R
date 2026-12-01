#' Cross-type K function and the segregation test
#'
#' Whether incidents of one type (`i`) have incidents of another (`j`)
#' near them more than independence gives: the cross-type K function
#' \deqn{\hat K_{ij}(r) = \frac{A}{n_i n_j} \sum_{a \in i} \sum_{b \in j,
#'   b \ne a} e_{ab} \, 1\{d_{ab} \le r\}, \qquad \hat L(r) =
#'   \sqrt{\hat K(r) / \pi},}{K_ij(r) = A / (n_i n_j) sum_(a in i) sum_(b in
#'   j, b != a) e_ab 1{d_ab <= r}, L(r) = sqrt(K(r) / pi),}
#' with \eqn{n_i} and \eqn{n_j} the numbers of points of the two types
#' (\eqn{n_i (n_i - 1)} in place of \eqn{n_i n_j} when `i` equals `j`),
#' \eqn{A} the area of the rectangle `win`, \eqn{d_{ab}} the distance
#' between points \eqn{a} and \eqn{b}, and \eqn{e_{ab}} Ripley's (1977)
#' isotropic correction, the length of the circle about \eqn{a} through
#' \eqn{b} over its length inside `win` (1 for \eqn{d_{ab} = 0}). The
#' cross-type function is that of Lotwick and Silverman (1982); \eqn{L} is
#' the square-root transform Besag proposed in the discussion of Ripley
#' (1977). Under independence
#' \eqn{K(r) = \pi r^2}{K(r) = pi r^2} and \eqn{L(r) = r}: \eqn{K} above
#' `theo` says that points of type `j` lie closer to points of type `i`
#' than chance gives, below says they keep apart. With `i` equal to `j` it
#' is Ripley's K of that type. These are the values of
#' `spatstat.explore::Kcross()` with `correction = "isotropic"`. The
#' function makes no envelope (see [ripenv()] for one type): use the
#' relabelling test below before reading a gap as attraction.
#'
#' With `sigma`, the segregation test of Diggle, Zheng and Durr (2005)
#' across all the types: at each point the share of each type among the
#' other points, weighted by a normal kernel of standard deviation
#' `sigma`, against the type's overall share,
#' \deqn{T = \sum_{a=1}^{n} \sum_{m} \big(\hat p_m(a) - \bar p_m\big)^2,
#'   \qquad \hat p_m(a) = \frac{\sum_{b \ne a} k_{ab} 1\{b \in m\}}{\sum_{b
#'   \ne a} k_{ab}}, \quad k_{ab} = \exp\Big(-\frac{d_{ab}^2}{2
#'   \sigma^2}\Big),}{T = sum_a sum_m (p_m(a) - pbar_m)^2, p_m(a) =
#'   sum_(b != a) k_ab 1{b in m} / sum_(b != a) k_ab, k_ab = exp(-d_ab^2 /
#'   (2 sigma^2)),}
#' \eqn{\bar p_m}{pbar_m} the share of type \eqn{m} among all \eqn{n}
#' points, with the p-value \eqn{(1 + \#\{T^* \ge T\}) / (n_{sim} +
#' 1)}{(1 + #{T* >= T}) / (nsim + 1)} from `nsim` random relabellings of
#' the types, the statistic of `spatstat.explore::segregation.test()`. A
#' small p-value says the mix of types varies over the area more than
#' random labels would make it.
#'
#' @section Setting and notation:
#' Points \eqn{a = 1, \dots, n}{a = 1, ..., n} in the rectangle
#' \eqn{D}{D} of area \eqn{A}{A}, marks \eqn{m(a)}{m(a)}; types
#' \eqn{i}{i} and \eqn{j}{j} with \eqn{n_i, n_j}{n_i, n_j} points;
#' \eqn{d_{ab}}{d_ab}, \eqn{e_{ab}}{e_ab} and \eqn{k_{ab}}{k_ab} as above;
#' \eqn{T^*}{T*} the statistic of a relabelling (the marks permuted over
#' the points).
#'
#' @section Algorithm:
#' All pairs \eqn{(a, b)}{(a, b)} of types \eqn{(i, j)}{(i, j)}, their
#' distances and corrections (the arcs of the circle cut by each edge of
#' the rectangle, exact), accumulated into the radii by sorting;
#' \eqn{O(n_i n_j)}{O(n_i n_j)}. The test: the \eqn{n \times n}{n x n}
#' kernel once, then for each relabelling (drawn at `seed`) the shares and
#' \eqn{T^*}{T*}, \eqn{O(n^2)}{O(n^2)} each.
#'
#' @section Assumptions:
#' The pattern is stationary and isotropic in the rectangle (the K
#' function's premise), and the window is the region where points could
#' have occurred: points missing near the edges, or a window that includes
#' areas where none could fall (water, parks), bias \eqn{K}{K} upwards. The
#' relabelling test conditions on the locations: it tests random labelling,
#' not independence of two processes.
#'
#' @inheritParams kdsurf
#' @param marks The type of each point: labels with no missing values.
#' @param i,j The two types, by label or number (of the sorted labels, or
#'   a factor's levels).
#' @param win The study rectangle `c(xmin, xmax, ymin, ymax)`, holding
#'   every point.
#' @param r The distances: increasing, from 0.
#' @param sigma `NULL` for no segregation test, or the kernel's standard
#'   deviation, positive.
#' @param nsim The number of relabellings: a whole number from 0. Default `99`.
#' @inheritParams nnidx
#' @return A list of class `crossk`: `k`, a data frame of `r`, `k`, `l` and
#'   `theo` (`pi r^2`); `seg`, `NULL` without `sigma`, or a named vector
#'   of `t`, `p` (`NaN` without relabellings) and `nsim`; `i` and `j`,
#'   the types' labels.
#' @references Ripley, B. D. (1977). Modelling spatial patterns. *Journal of
#'   the Royal Statistical Society, Series B*, 39(2), 172-192.
#'   \doi{10.1111/j.2517-6161.1977.tb01615.x}
#'
#'   Lotwick, H. W. and Silverman, B. W. (1982). Methods for analysing
#'   spatial processes of several types of points. *Journal of the Royal
#'   Statistical Society, Series B*, 44(3), 406-413.
#'   \doi{10.1111/j.2517-6161.1982.tb01221.x}
#'
#'   Diggle, P. J., Zheng, P. and Durr, P. (2005). Nonparametric estimation
#'   of spatial segregation in a multivariate point process: bovine
#'   tuberculosis in Cornwall, UK. *Journal of the Royal Statistical
#'   Society, Series C*, 54(3), 645-658.
#'   \doi{10.1111/j.1467-9876.2005.05373.x}
#' @seealso [ripk()] and [ripenv()] for one type, [nnidx()], [qdrtst()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(120), y = runif(120))
#' m <- ifelse(p[, 1] < 0.5, "burglary", "robbery")
#' crossk(p, marks = m, i = "burglary", j = "robbery",
#'        win = c(0, 1, 0, 1), r = c(0.05, 0.1, 0.2), sigma = 0.1,
#'        nsim = 19, seed = 1)
#' @export
crossk <- function(x, y = NULL, marks, i, j, win, r, sigma = NULL, nsim = 99,
                   seed = NULL) {
  .Call(C_clab_r_crossk, x, y, marks, i, j, win, r, sigma, nsim, seed)
}

#' @export
print.crossk <- function(x, ...) {
  cat("crossk: K of ", x[["j"]], " about ", x[["i"]], "\n", sep = "")
  print(x[["k"]], row.names = FALSE)
  s <- x[["seg"]]
  if (!is.null(s)) {
    cat("segregation T ", format(signif(s[["t"]], 5)), ", p ",
        format(signif(s[["p"]], 3)), " (", s[["nsim"]], " relabellings)\n",
        sep = "")
  }
  invisible(x)
}

#' Quadrat count test
#'
#' Counts the points in an `nx` by `ny` grid of equal tiles of the
#' rectangle `win` and tests complete spatial randomness by Pearson's
#' chi-square,
#' \deqn{X^2 = \sum_{k=1}^{K} \frac{(n_k - e)^2}{e}, \qquad e = n / K,}{X2 =
#'   sum_k (n_k - e)^2 / e, e = n / K,}
#' \eqn{n_k} the count of tile \eqn{k}, \eqn{n} the points and \eqn{K =
#' n_x n_y}{K = nx ny} the tiles, on \eqn{K - 1} degrees of freedom: the
#' upper tail against clustering and the
#' two-sided p-value (twice the smaller tail, `quadrat.test()`'s default),
#' which also flags regular patterns. A point on an inner tile boundary
#' goes to the tile above or to its right, one on the outer edge to the
#' tile inside. These are the values of `spatstat.explore::quadrat.test()`.
#' The counts feed [morsta()].
#'
#' @section Setting and notation:
#' Tiles \eqn{k = 1, \dots, K}{k = 1, ..., K} of equal area, counts
#' \eqn{n_k}{n_k}, \eqn{n = \sum_k n_k}{n = sum_k n_k}, \eqn{e = n / K}{e =
#' n / K}; \eqn{H_0}{H0}: complete spatial randomness (the points
#' independent and uniform in the rectangle, given \eqn{n}{n}).
#'
#' @section Algorithm:
#' Each point's tile by its coordinates (the boundary rule above), the
#' counts, \eqn{X^2}{X2} and the two p-values from the chi-square on
#' \eqn{K - 1}{K - 1} degrees of freedom: the upper tail, and twice the
#' smaller tail (at most 1). \eqn{O(n + K)}{O(n + K)}.
#'
#' @section Assumptions:
#' The chi-square reference is asymptotic: it needs expected counts of
#' about 5 or more per tile; with fewer use a simulated reference. The
#' result depends on the tile size, and inhomogeneity (a varying intensity)
#' and clustering are not told apart.
#'
#' @inheritParams crossk
#' @param nx,ny The tiles across and up: whole numbers from 1, at least 2 tiles.
#' @return A list of class `qdrtst`: `counts`, a matrix with one row per row
#'   of tiles from the top and one column per column from the left; `stat`,
#'   a named vector: `x2`, `df`, `p` (upper tail), `ptwo` and `lambda` (the
#'   points per unit area).
#' @references Greig-Smith, P. (1952). The use of random and contiguous
#'   quadrats in the study of the structure of plant communities. *Annals
#'   of Botany*, 16(2), 293-316.
#'   \doi{10.1093/oxfordjournals.aob.a083317}
#' @seealso [morsta()] on the counts, [ripk()], [crossk()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(100, 0, 2), y = runif(100))
#' q <- qdrtst(p, win = c(0, 2, 0, 1), nx = 4, ny = 2)
#' q
#' morsta(q$counts)
#' @export
qdrtst <- function(x, y = NULL, win, nx, ny = nx) {
  .Call(C_clab_r_qdrtst, x, y, win, nx, ny)
}

#' @export
print.qdrtst <- function(x, ...) {
  s <- x[["stat"]]
  cat("qdrtst: X2 ", format(signif(s[["x2"]], 5)), " on ", s[["df"]],
      " df, p ", format(signif(s[["p"]], 3)), " (two-sided ",
      format(signif(s[["ptwo"]], 3)), ")\n", sep = "")
  print(x[["counts"]])
  invisible(x)
}

#' Morisita's index of dispersion
#'
#' Morisita's (1959) index of the counts \eqn{x_1, \dots, x_n}{x_1, ..., x_n} in
#' \eqn{n}
#' equal quadrats,
#' \deqn{I = n \, \frac{\sum_i x_i^2 - S}{S^2 - S}, \qquad S = \sum_i
#'   x_i,}{I = n (sum x_i^2 - S) / (S^2 - S), S = sum x_i,}
#' is 1 for a random pattern, above for clumping (\eqn{n} when all fall in
#' one quadrat), below for an even spread. With \eqn{\chi^2_{u}}{chi2_u}
#' and \eqn{\chi^2_{c}}{chi2_c} the quantiles of chi-square on \eqn{n -
#' 1} degrees of freedom with \eqn{1 - crit/2} and \eqn{crit/2} of the
#' distribution above them, the uniform and clumped indices are
#' \deqn{M_u = \frac{\chi^2_u - n + S}{S - 1}, \qquad M_c = \frac{\chi^2_c
#'   - n + S}{S - 1},}{Mu = (chi2_u - n + S) / (S - 1), Mc = (chi2_c - n +
#'   S) / (S - 1),}
#' and the standardised index of Smith-Gill (1975) maps \eqn{I} onto
#' \eqn{[-1, 1]} with \eqn{M_u} at \eqn{-0.5} and \eqn{M_c} at
#' \eqn{0.5}: \eqn{0.5 + 0.5 (I - M_c) / (n - M_c)} when \eqn{I \ge M_c >
#' 1}{I >= M_c > 1}, \eqn{0.5 (I - 1) / (M_c - 1)} when \eqn{M_c > I \ge 1}{M_c
#' > I >= 1}, \eqn{-0.5
#' (I - 1) / (M_u - 1)} when \eqn{1 > I > M_u}, and \eqn{-0.5 + 0.5 (I -
#' M_u) / M_u} when \eqn{1 > M_u > I}. \eqn{\chi^2 = I (S - 1) + n -
#' S}{chi = I (S - 1) + n - S} has the chi-square distribution on \eqn{n -
#' 1} degrees of freedom under randomness; `p` is its upper tail. A
#' standardised index beyond \eqn{\pm 0.5}{+-0.5} marks clumping (above)
#' or an even spread (below) at level `crit`. These are the values of
#' `vegan::dispindmorisita()`.
#'
#' @section Setting and notation:
#' Quadrats \eqn{i = 1, \dots, n}{i = 1, ..., n} with counts
#' \eqn{x_i}{x_i}, \eqn{S = \sum_i x_i}{S = sum_i x_i}; the symbols above.
#'
#' @section Algorithm:
#' Closed forms with the two chi-square quantiles (`qchisq()`), the
#' standardised index by the four cases above, and \eqn{p = P(\chi^2_{n-1}
#' \ge \chi^2)}{p = P(chi2_(n-1) >= chi)}.
#'
#' @section Assumptions:
#' Equal quadrats, counts of individuals (not measurements), and under
#' randomness a multinomial allocation of the \eqn{S}{S} points; the
#' chi-square reference is asymptotic and poor for small \eqn{S}{S}.
#'
#' @param counts The counts: numbers from 0, at least two, adding up to
#'   more than 1 (a [qdrtst()] count matrix will do).
#' @param crit The level of the critical indices, above 0 and below 1.
#'   Default `0.05`.
#' @return A named vector: `imor`, `mclu`, `muni`, `imst`, `chi` and `p`
#'   (its upper chi-square tail).
#' @references Morisita, M. (1959). Measuring of the dispersion of
#'   individuals and analysis of the distributional patterns. *Memoirs of
#'   the Faculty of Science, Kyushu University, Series E (Biology)*, 2, 215-235.
#'
#'   Smith-Gill, S. J. (1975). Cytophysiological basis of disruptive
#'   pigmentary patterns in the leopard frog *Rana pipiens*. II. Wild type
#'   and mutant cell-specific patterns. *Journal of Morphology*, 146(1),
#'   35-54. \doi{10.1002/jmor.1051460103}
#' @seealso [qdrtst()] for the counts
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' morsta(c(3, 0, 7, 12, 1, 4, 0, 9))
#' @export
morsta <- function(counts, crit = 0.05) {
  .Call(C_clab_r_morsta, counts, crit)
}

#' Indices of residential segregation
#'
#' The evenness of groups across areal units (Massey and Denton 1988),
#' from a table of counts with one row per unit and one column per group:
#' Duncan's dissimilarity between each pair of groups \eqn{k} and \eqn{l},
#' \deqn{D_{kl} = \frac{1}{2} \sum_i \Big| \frac{x_{ik}}{X_k} -
#'   \frac{x_{il}}{X_l} \Big|,}{D_kl = (1/2) sum_i |x_ik / X_k - x_il /
#'   X_l|,}
#' \eqn{x_{ik}} the count of group \eqn{k} in unit \eqn{i} and \eqn{X_k}
#' its total (the share of either group that would have to move for the
#' two to be spread alike), and for each group \eqn{k} against the rest,
#' with \eqn{t_i} the unit's total, \eqn{T} the grand total, \eqn{p_i =
#' x_{ik} / t_i}, \eqn{P = X_k / T} and \eqn{E(p) = -p \log p - (1 - p)
#' \log(1 - p)}{E(p) = -p log p - (1 - p) log(1 - p)} (Massey and Denton
#' 1988),
#' \deqn{IS = \frac{1}{2} \sum_i \Big| \frac{x_{ik}}{X_k} - \frac{t_i -
#'   x_{ik}}{T - X_k} \Big|, \qquad H = \sum_i \frac{t_i (E(P) -
#'   E(p_i))}{T \, E(P)},}{IS = (1/2) sum_i |x_ik / X_k - (t_i - x_ik) / (T -
#'   X_k)|, H = sum_i t_i (E(P) - E(p_i)) / (T E(P)),}
#' \deqn{A = 1 - \frac{P}{1 - P} \Big( \sum_i \frac{(1 - p_i)^{1-\delta}
#'   p_i^{\delta} t_i}{P T} \Big)^{1/(1-\delta)}, \qquad G = \frac{\sum_i
#'   \sum_j t_i t_j |p_i - p_j|}{2 T^2 P (1 - P)},}{A = 1 - P / (1 - P)
#'   (sum_i (1 - p_i)^(1 - delta) p_i^delta t_i / (P T))^(1 / (1 - delta)),
#'   G = sum_i sum_j t_i t_j |p_i - p_j| / (2 T^2 P (1 - P)),}
#' the segregation index, Theil's entropy index, Atkinson's index with
#' shape \eqn{\delta}{delta} (`delta`) and the Gini index; all four are 0 when
#' every unit has the group's overall share and 1 at complete separation
#' (`NA` when the group is everyone). With weights \eqn{w_{ij}} between
#' the units, Morrill's (1991) adjusted
#' \deqn{D^{adj}_{kl} = D_{kl} - \frac{\sum_i \sum_j w_{ij} |z_i -
#'   z_j|}{\sum_i \sum_j w_{ij}}, \qquad z_i = \frac{x_{ik}}{x_{ik} +
#'   x_{il}}}{Dadj_kl = D_kl - sum_ij w_ij |z_i - z_j| / sum_ij w_ij, z_i =
#'   x_ik / (x_ik + x_il)}
#' (\eqn{z_i = 0} when the unit has neither group) subtracts the weighted
#' mean absolute difference of the pair's shares between neighbouring
#' units, so that segregation across a boundary counts less than
#' segregation within. Units with no one in them are left out. The indices
#' describe how groups are spread over the units; they say nothing about
#' why, and they change with the size and the boundaries of the units. That `D`
#' lies between 0 and 1 is
#' proved in Lean: see `proof("dissix")`.
#'
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n} (rows of `x`), groups
#' \eqn{k}{k} (columns), \eqn{x_{ik}}{x_ik}, \eqn{X_k}{X_k}, \eqn{t_i}{t_i},
#' \eqn{T}{T}, \eqn{p_i}{p_i}, \eqn{P}{P} and \eqn{w_{ij}}{w_ij} as above.
#'
#' @section Algorithm:
#' Closed forms over the units with a positive total: \eqn{O(n K^2)}{O(n
#' K^2)} for the pairwise indices, \eqn{O(n^2)}{O(n^2)} for the Gini index
#' and for Morrill's adjustment.
#'
#' @section Assumptions:
#' The indices are descriptive; computed from samples (not full counts)
#' they are biased upwards, most in small units, and no correction or
#' standard error is given. They depend on the unit boundaries (the
#' modifiable areal unit problem).
#'
#' @param x The counts: a matrix or data frame of numbers from 0, units by
#'   groups (named columns), every group with a positive total.
#' @param delta Atkinson's shape, above 0 and below 1. Default `0.5`.
#' @param w `NULL` (no adjusted index: `dm` is `NULL`), or weights between
#'   the units (as [gmoran()] takes them), with a positive total.
#' @return A list of class `dissix`: `d`, the matrix of `D`; `grp`, a data
#'   frame of `group`, `is`, `h`, `atk` and `gini`; `dm`, `NULL` or the
#'   matrix of Morrill's `D`; and `delta`.
#' @references Duncan, O. D. and Duncan, B. (1955). A methodological
#'   analysis of segregation indexes. *American Sociological Review*,
#'   20(2), 210-217. \doi{10.2307/2088328}
#'
#'   Massey, D. S. and Denton, N. A. (1988). The dimensions of residential
#'   segregation. *Social Forces*, 67(2), 281-315. \doi{10.2307/2579183}
#'
#'   Morrill, R. L. (1991). On the measure of geographic segregation.
#'   *Geography Research Forum*, 11, 25-36.
#'   \doi{10.64166/p1b4ca43}
#' @seealso [spwt()] for the weights, [gmoran()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- cbind(a = c(90, 80, 10, 5, 50), b = c(10, 20, 85, 95, 50))
#' dissix(x)
#' dissix(x, w = spwt(nb = list(2, c(1, 3), c(2, 4), c(3, 5), 4),
#'                    type = "contig"))$dm
#' @export
dissix <- function(x, delta = 0.5, w = NULL) {
  if (is.data.frame(x)) x <- as.matrix(x)
  .Call(C_clab_r_dissix, x, delta, w)
}

#' @export
print.dissix <- function(x, ...) {
  cat("dissix: dissimilarity between groups\n")
  print(x[["d"]])
  print(x[["grp"]], row.names = FALSE)
  if (!is.null(x[["dm"]])) {
    cat("Morrill's adjusted D\n")
    print(x[["dm"]])
  }
  invisible(x)
}
