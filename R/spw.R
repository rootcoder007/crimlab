#' Spatial weights
#'
#' Builds the neighbours and weights the autocorrelation statistics
#' ([gearc()], [gorg()], [lmorn()], [locgi()]) use: the `k` nearest
#' neighbours of each point (`type = "knn"`, ties broken by the lower row
#' number), the points within distance `d` (`"band"`, the distance itself
#' included), or a contiguity list `nb` (`"contig"`, one element per unit
#' giving its neighbours' numbers, as spdep's `poly2nb()` returns). Weights
#' are 1, or the inverse distance to the power `idw`; `style = "row"`
#' divides each unit's weights by their sum (a unit without neighbours keeps
#' none), `"raw"` leaves them.
#'
#' @details
#' For units \eqn{i = 1, \dots, n}{i = 1, ..., n} at points \eqn{s_i} with
#' distance \eqn{d_{ij}} (`metric = "euclid"`: \eqn{\lVert s_i - s_j
#' \rVert_2}{sqrt(dx^2 + dy^2)}; `"manhattan"`: \eqn{|\Delta x| + |\Delta
#' y|}{|dx| + |dy|}; with `lonlat = TRUE` both are taken on the Lambert
#' azimuthal equal-area projection of [eqproj()] about the centre of the
#' points, in metres), the neighbour set \eqn{N(i)} is
#' \deqn{N(i) = \begin{cases} \text{the } k \text{ units } j \ne i
#' \text{ of smallest } d_{ij} & \text{knn} \\ \{j \ne i : d_{ij} \le d\}
#' & \text{band} \\ \{j : j \in nb_i\} & \text{contig} \end{cases}}{N(i)
#' = the k nearest j != i (knn); {j != i : d_ij <= d} (band); nb[[i]]
#' (contig)}
#' (for knn, ties at the \eqn{k}-th distance go to the lower row
#' number, so \eqn{|N(i)| = k} exactly and the relation need not be
#' symmetric). The raw and row-standardised weights are
#' \deqn{w^{0}_{ij} = \begin{cases} 1 & \alpha = 0 \\ d_{ij}^{-\alpha} &
#' \alpha > 0 \end{cases}, \qquad w_{ij} = \frac{w^0_{ij}}{\sum_{k \in
#' N(i)} w^0_{ik}}\ (\text{row}), \quad w_{ij} = w^0_{ij}\
#' (\text{raw}),}{w0_ij = 1 (alpha = 0) or d_ij^(-alpha) (alpha > 0); w_ij
#' = w0_ij / sum_(k in N(i)) w0_ik (row), w_ij = w0_ij (raw),}
#' for \eqn{j \in N(i)}{j in N(i)} and 0 otherwise, \eqn{\alpha}{alpha} =
#' `idw`. With row standardisation each unit with neighbours has weights
#' summing to 1, so \eqn{S_0 = \sum_{ij} w_{ij}}{S0 = sum w_ij} is the
#' number of such units. Inverse-distance weights need every neighbour
#' distance positive: two neighbours at the same place are refused. Only
#' the pairs with \eqn{j \in N(i)}{j in N(i)} are returned (sparse form).
#' The k nearest neighbours are found on a grid of cells holding about
#' \eqn{k + 1} points each, searched ring by ring until no closer point
#' can remain; the result is exact.
#'
#' \strong{Notation, algorithm and assumptions.} The symbols are those of
#' the display above. The band set holds every pair within `d`; the
#' contiguity set is `nb` as given. The weights encode an assumption the
#' statistics that use them inherit: that interaction falls off as the
#' chosen neighbourhood says; results can change with `k`, `d` or the
#' style, so a choice made after seeing the results is not neutral.
#'
#' @inheritParams cgstat
#' @param type `"knn"`, `"band"` or `"contig"` (default `"knn"`).
#' @param k For `"knn"`: the number of neighbours, from 1 to the number of
#'   points less 1 (default 4).
#' @param d For `"band"`: the distance, positive, in the unit of the
#'   coordinates (metres when `lonlat = TRUE`).
#' @param nb For `"contig"`: a list with one element per unit, each a vector
#'   of neighbour numbers (from 1; `0` alone for none).
#' @param idw The power of the inverse distance: 0 (binary weights) or more;
#'   above 0 it needs the points (default 0).
#' @param style `"row"` or `"raw"` (default `"row"`).
#' @param metric `"euclid"` or `"manhattan"` (`|dx| + |dy|`).
#'   Default `"euclid"`.
#' @return A list: `n` (the number of units), and one element per
#'   neighbour pair, in order of unit then neighbour: `i`, `j` (integer unit
#'   numbers), `d` (their distance, `NA` for contiguity without points) and
#'   `w` (the weight). `x` may be `NULL` for contiguity with binary weights.
#' @references Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes:
#'   Models and Applications*. Pion, London.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(20), y = runif(20))
#' w <- spwt(p, k = 3)
#' str(w)
#' spwt(nb = list(2, c(1, 3), 2), type = "contig")$w
#' @export
spwt <- function(x = NULL, y = NULL, type = "knn", k = 4, d = NULL,
                 nb = NULL, idw = 0, style = "row", metric = "euclid",
                 lonlat = FALSE) {
  .Call(C_clab_r_spwt, x, y, type, k, d, nb, idw, style, metric, lonlat)
}

#' Geary's C
#'
#' Geary's (1954) contiguity ratio of values on units with spatial weights
#' `w`,
#' \deqn{C = \frac{(n - 1) \sum_{i,j} w_{ij} (x_i - x_j)^2}{2 S_0 \sum_i
#'   (x_i - \bar x)^2}, \qquad S_0 = \sum_{i,j} w_{ij},}{C = (n - 1) sum
#'   w_ij (x_i - x_j)^2 / (2 S0 sum (x_i - xbar)^2), S0 = sum w_ij,}
#' 1 under no autocorrelation, below 1 when neighbours are alike. Its variance
#' is given under normality and under randomisation (Cliff and Ord 1981),
#' with z statistics `(1 - C) / sd` and their upper normal tails, and, with
#' `nsim > 0`, a permutation p-value against positive autocorrelation.
#' That C has expectation 1 under randomisation is proved in Lean: see
#' `proof("gearc")`.
#'
#' @details
#' \strong{Notation.} Units \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n},
#' values \eqn{x_i}, weights \eqn{w_{ij}} (\eqn{w_{ii} = 0}{w_ii = 0}) as
#' [spwt()] returns them, \eqn{\bar x}{xbar} the mean;
#' \eqn{S_0 = \sum_{ij} w_{ij}}{S0 = sum_ij w_ij}, \eqn{S_1 = \tfrac12
#' \sum_{ij} (w_{ij} + w_{ji})^2}{S1 = (1/2) sum_ij (w_ij + w_ji)^2},
#' \eqn{S_2 = \sum_i (w_{i\cdot} + w_{\cdot i})^2}{S2 = sum_i (w_i. +
#' w_.i)^2} with row and column sums \eqn{w_{i\cdot}}{w_i.},
#' \eqn{w_{\cdot i}}{w_.i}.
#'
#' \strong{Variances.} With \eqn{m_2 = \sum_i (x_i - \bar x)^2}{m2 = sum
#' (x_i - xbar)^2} and the kurtosis \eqn{b_2 = n \sum_i (x_i - \bar x)^4 /
#' m_2^2}{b2 = n sum (x_i - xbar)^4 / m2^2},
#' \deqn{V_N = \frac{(2 S_1 + S_2)(n - 1) - 4 S_0^2}{2 (n + 1) S_0^2},}{vn
#' = ((2 S1 + S2)(n - 1) - 4 S0^2) / (2 (n + 1) S0^2),}
#' \deqn{\begin{aligned} V_R = \frac{1}{n (n - 2)(n - 3) S_0^2} \Big[ &(n -
#' 1) S_1 (n^2 - 3n + 3 - (n - 1) b_2) \\ &- \tfrac14 (n - 1) S_2 (n^2 + 3n
#' - 6 - (n^2 - n + 2) b_2) \\ &+ S_0^2 (n^2 - 3 - (n - 1)^2 b_2) \Big],
#' \end{aligned}}{vr = ((n - 1) S1 (n^2 - 3 n + 3 -
#' (n - 1) b2) - (1/4)(n - 1) S2 (n^2 + 3 n - 6 - (n^2 - n + 2) b2) + S0^2
#' (n^2 - 3 - (n - 1)^2 b2)) / (n (n - 2)(n - 3) S0^2),}
#' `zn` \eqn{= (1 - C) / \sqrt{V_N}}{= (1 - C) / sqrt(vn)}, `zr` likewise
#' with \eqn{V_R}{vr}, and `pn`, `pr` their upper normal tails (a
#' one-sided test against positive autocorrelation, asymptotic).
#'
#' \strong{Algorithm.} Closed form over the sparse weights. The
#' permutation p-value shuffles \eqn{x} over the units `nsim` times
#' (Fisher-Yates, the package's generator from `seed`) and counts
#' \eqn{C^* \le C}{C* <= C} with a tolerance of \eqn{10^{-12}}{1e-12}
#' times the numerator.
#'
#' \strong{Assumptions.} Normality: \eqn{x} independent normal with a
#' common mean; randomisation: every permutation of the observed values
#' equally likely. Neither covers a trend in the mean, which shows as
#' autocorrelation. At least 4 units, a non-constant `x` and \eqn{S_0 >
#' 0}{S0 > 0} are needed.
#'
#' @param x The values: finite numbers, one per unit.
#' @param w The weights: [spwt()]'s list, or an spdep `listw` object, for as
#'   many units as `x`.
#' @inheritParams gstr
#' @inheritParams nnidx
#' @return A named numeric vector: `c`, `vn` and `vr` (its variance under
#'   normality and randomisation), `zn`, `zr`, `pn`, `pr`, `pperm`
#'   (`(1 + #{C* <= C}) / (nsim + 1)`, `NaN` without permutations) and `s0`
#'   (the sum of the weights).
#' @references Geary, R. C. (1954). The contiguity ratio and statistical
#'   mapping. *The Incorporated Statistician*, 5(3), 115-145.
#'   \doi{10.2307/2986645}
#'
#'   Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
#'   Applications*. Pion, London.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(50), y = runif(50))
#' gearc(p[, 1] + p[, 2] + rnorm(50, sd = 0.1), spwt(p, k = 4))
#' @export
gearc <- function(x, w, nsim = 0, seed = NULL) {
  .Call(C_clab_r_gearc, x, w, nsim, seed)
}

#' The general G of Getis and Ord
#'
#' The global concentration statistic of Getis and Ord (1992) for
#' non-negative values,
#' \deqn{G = \frac{\sum_{i \ne j} w_{ij} x_i x_j}{\sum_{i \ne j} x_i x_j},
#'   \qquad E(G) = \frac{S_0}{n (n - 1)},}{G = sum_(i != j) w_ij x_i x_j /
#'   sum_(i != j) x_i x_j, E(G) = S0 / (n (n - 1)),}
#' its expectation and variance under randomisation, the
#' z statistic, its upper normal tail (high values near high values) and,
#' with `nsim > 0`, a permutation p-value. Unlike Moran's I and Geary's C it
#' tells high-value clusters from low-value ones.
#' Its expectation under randomisation is proved in Lean: see
#' `proof("gorg")`.
#'
#' @inheritParams gearc
#' @details
#' \strong{Notation.} Units \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n},
#' values \eqn{x_i}, weights \eqn{w_{ij}} (\eqn{w_{ii} = 0}{w_ii = 0}) as
#' [spwt()] returns them, \eqn{\bar x}{xbar} the mean;
#' \eqn{S_0 = \sum_{ij} w_{ij}}{S0 = sum_ij w_ij}, \eqn{S_1 = \tfrac12
#' \sum_{ij} (w_{ij} + w_{ji})^2}{S1 = (1/2) sum_ij (w_ij + w_ji)^2},
#' \eqn{S_2 = \sum_i (w_{i\cdot} + w_{\cdot i})^2}{S2 = sum_i (w_i. +
#' w_.i)^2} with row and column sums \eqn{w_{i\cdot}}{w_i.},
#' \eqn{w_{\cdot i}}{w_.i}.
#'
#' \strong{Variance.} With \eqn{m_k = \sum_i x_i^k}{m_k = sum x_i^k}
#' and \eqn{n^{(4)} = n(n - 1)(n - 2)(n - 3)}{n4 = n (n - 1)(n - 2)(n -
#' 3)}, Getis and Ord's (1992) second moment under randomisation is
#' \deqn{E(G^2) = \frac{B_0 m_2^2 + B_1 m_4 + B_2 m_1^2 m_2 + B_3 m_1 m_3
#' + B_4 m_1^4}{(m_1^2 - m_2)^2\, n^{(4)}},}{E(G^2) = (B0 m2^2 + B1 m4 +
#' B2 m1^2 m2 + B3 m1 m3 + B4 m1^4) / ((m1^2 - m2)^2 n4),}
#' \eqn{B_0 = (n^2 - 3n + 3) S_1 - n S_2 + 3 S_0^2}{B0 = (n^2 - 3 n + 3)
#' S1 - n S2 + 3 S0^2}, \eqn{B_1 = -[(n^2 - n) S_1 - 2n S_2 + 6
#' S_0^2]}{B1 = -((n^2 - n) S1 - 2 n S2 + 6 S0^2)}, \eqn{B_2 = -[2n S_1 -
#' (n + 3) S_2 + 6 S_0^2]}{B2 = -(2 n S1 - (n + 3) S2 + 6 S0^2)},
#' \eqn{B_3 = 4(n - 1) S_1 - 2(n + 1) S_2 + 8 S_0^2}{B3 = 4 (n - 1) S1 -
#' 2 (n + 1) S2 + 8 S0^2}, \eqn{B_4 = S_1 - S_2 + S_0^2}{B4 = S1 - S2 +
#' S0^2}; `v` \eqn{= E(G^2) - E(G)^2}{= E(G^2) - E(G)^2}, `z` \eqn{= (G -
#' E(G)) / \sqrt v}{= (G - E(G)) / sqrt(v)} and `p` its upper normal
#' tail (asymptotic).
#'
#' \strong{Algorithm.} Closed form; the permutation p-value shuffles
#' \eqn{x} `nsim` times and counts \eqn{G^* \ge G}{G* >= G} (tolerance
#' \eqn{10^{-12}}{1e-12} relative).
#'
#' \strong{Assumptions.} Randomisation of the observed values over the
#' units; non-negative values on a ratio scale (G changes with a shift
#' of \eqn{x}); the normal reference is poor for skewed values and few
#' units.
#'
#' @param x The values: finite numbers from 0, at least two positive.
#' @return A named numeric vector: `g`, `e`, `v`, `z`, `p` and `pperm`
#'   (`(1 + #{G* >= G}) / (nsim + 1)`).
#' @references Getis, A. and Ord, J. K. (1992). The analysis of spatial
#'   association by use of distance statistics. *Geographical Analysis*,
#'   24(3), 189-206. \doi{10.1111/j.1538-4632.1992.tb00261.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(50), y = runif(50))
#' gorg(exp(3 * p[, 1]), spwt(p, type = "band", d = 0.2, style = "raw"))
#' @export
gorg <- function(x, w, nsim = 0, seed = NULL) {
  .Call(C_clab_r_gorg, x, w, nsim, seed)
}

#' Local Moran (LISA)
#'
#' Anselin's (1995) local indicator of spatial association for each unit:
#' with \eqn{z_i = x_i - \bar x}{z_i = x_i - xbar} and \eqn{m_2 = \sum_i
#' z_i^2 / n}{m2 = mean(z^2)},
#' \deqn{I_i = \frac{z_i}{m_2} \sum_j w_{ij} z_j,}{I_i = z_i / m2 sum_j
#'   w_ij z_j,}
#' its expectation and variance under total randomisation, the
#' two-sided normal p-value, and a conditional permutation p-value: unit `i`
#' keeps its value and its neighbours' values are drawn without replacement
#' from the others, `nsim` times from `seed`. The quadrant tells
#' high-high and low-low clusters from high-low and low-high outliers. The
#' p-values are per unit and not adjusted for the many tests made (use
#' [stats::p.adjust()]); with row-standardised weights the sum of the `I_i`
#' is `S0` times global Moran's I. That identity is proved in Lean: see
#' `proof("lmorn")`.
#'
#' @inheritParams gearc
#' @details
#' \strong{Notation.} Units \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n},
#' values \eqn{x_i}, weights \eqn{w_{ij}} (\eqn{w_{ii} = 0}{w_ii = 0}) as
#' [spwt()] returns them, \eqn{\bar x}{xbar} the mean;
#' \eqn{S_0 = \sum_{ij} w_{ij}}{S0 = sum_ij w_ij}, \eqn{S_1 = \tfrac12
#' \sum_{ij} (w_{ij} + w_{ji})^2}{S1 = (1/2) sum_ij (w_ij + w_ji)^2},
#' \eqn{S_2 = \sum_i (w_{i\cdot} + w_{\cdot i})^2}{S2 = sum_i (w_i. +
#' w_.i)^2} with row and column sums \eqn{w_{i\cdot}}{w_i.},
#' \eqn{w_{\cdot i}}{w_.i}.
#'
#' \strong{Moments.} With \eqn{w_{i\cdot} = \sum_j w_{ij}}{w_i. = sum_j
#' w_ij}, \eqn{w_{i(2)} = \sum_j w_{ij}^2}{w_i(2) = sum_j w_ij^2} and
#' \eqn{b_2 = n^{-1} \sum_i z_i^4 / m_2^2}{b2 = mean(z^4) / m2^2},
#' \deqn{E(I_i) = -\frac{w_{i\cdot}}{n - 1}, \quad \mathrm{Var}(I_i) =
#' w_{i(2)} \frac{n - b_2}{n - 1} + (w_{i\cdot}^2 - w_{i(2)}) \frac{2 b_2
#' - n}{(n - 1)(n - 2)} - E(I_i)^2}{E(I_i) = -w_i. / (n - 1), Var(I_i) =
#' w_i(2) (n - b2) / (n - 1) + (w_i.^2 - w_i(2)) (2 b2 - n) / ((n - 1)(n -
#' 2)) - E(I_i)^2}
#' (Anselin 1995, under total randomisation), `z` \eqn{= (I_i - E) /
#' \sqrt V}{= (I_i - E) / sqrt(V)} and `p` \eqn{= 2(1 - \Phi(|z|))}{= 2
#' (1 - Phi(|z|))}, asymptotic.
#'
#' \strong{Algorithm.} Closed form per unit. For `pperm`, unit
#' \eqn{i}'s \eqn{|N(i)|} neighbour values are drawn without replacement
#' from the other \eqn{n - 1} values by a partial Fisher-Yates shuffle,
#' `nsim` times per unit from one stream of the package's generator;
#' ties within \eqn{10^{-12}(1 + |I_i|)}{1e-12 (1 + |I_i|)} count on both
#' sides. The quadrant compares the signs of \eqn{z_i} and of its lag
#' \eqn{\sum_j w_{ij} z_j}{sum_j w_ij z_j}.
#'
#' \strong{Assumptions.} Randomisation; the normal reference is often
#' poor for local statistics (skewed, few neighbours), so `pperm` is
#' preferred; the tests of neighbouring units are dependent.
#'
#' @return A data frame with one row per unit: `ii` (I_i), `e`, `v`, `z`,
#'   `p`, `pperm` (`(1 + min(#{I* >= I}, #{I* <=` `I})) / (nsim + 1)`, `NaN`
#'   without permutations) and `quad` (1 high-high, 2 low-low, 3 low-high,
#'   4 high-low, 0 neither).
#' @references Anselin, L. (1995). Local indicators of spatial association:
#'   LISA. *Geographical Analysis*, 27(2), 93-115.
#'   \doi{10.1111/j.1538-4632.1995.tb00338.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(60), y = runif(60))
#' v <- ifelse(p[, 1] > 0.7 & p[, 2] > 0.7, 5, 1) + rnorm(60, sd = 0.3)
#' l <- lmorn(v, spwt(p, k = 5), nsim = 199, seed = 1)
#' head(l)
#' @export
lmorn <- function(x, w, nsim = 0, seed = NULL) {
  .Call(C_clab_r_lmorn, x, w, nsim, seed)
}

#' Local G and G* of Getis and Ord
#'
#' The local statistics of Getis and Ord (1992) as z values (Ord and Getis
#' 1995): `G_i` compares the weighted sum of the neighbours' values with its
#' expectation from the other `n - 1` values; `G*_i` (`star = TRUE`)
#' includes the unit itself with weight 1 and uses all `n`. Large positive
#' values mark concentrations of high values, large negative ones of low
#' values. With \eqn{W_i = \sum_j w_{ij}}{W_i = sum_j w_ij} and \eqn{S_{1i}
#' = \sum_j w_{ij}^2}{S1_i = sum_j w_ij^2},
#' \deqn{G_i = \frac{\sum_{j} w_{ij} x_j - W_i \bar x_{(i)}}{s_{(i)}
#'   \sqrt{\{(n - 1) S_{1i} - W_i^2\} / (n - 2)}}, \qquad G^*_i =
#'   \frac{\sum_{j} w^*_{ij} x_j - W^*_i \bar x}{s \sqrt{(n S^*_{1i} -
#'   W_i^{*2}) / (n - 1)}},}{G_i = (sum_j w_ij x_j - W_i xbar_(i)) /
#'   (s_(i) sqrt(((n - 1) S1_i - W_i^2) / (n - 2))), G*_i = (sum_j w*_ij
#'   x_j - W*_i xbar) / (s sqrt((n S1*_i - W*_i^2) / (n - 1))),}
#' with \eqn{\bar x_{(i)}}{xbar_(i)} and \eqn{s_{(i)}}{s_(i)} the mean and
#' standard deviation (divisor \eqn{n - 1}, their number) of the values
#' other than \eqn{x_i}, \eqn{\bar x}{xbar} and \eqn{s} (divisor \eqn{n})
#' those of all, and \eqn{w^*}{w*} the weights with \eqn{w^*_{ii} = 1}{w*_ii
#' = 1} added. With `star = TRUE` the weights are best binary (`style =
#' "raw"`). The z values are screens over many overlapping neighbourhoods,
#' not independent tests: adjust them before calling a place a hot spot.
#'
#' @inheritParams gearc
#' @details
#' \strong{Notation.} Units \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n},
#' values \eqn{x_i}, weights \eqn{w_{ij}} (\eqn{w_{ii} = 0}{w_ii = 0}) as
#' [spwt()] returns them, \eqn{\bar x}{xbar} the mean;
#' \eqn{S_0 = \sum_{ij} w_{ij}}{S0 = sum_ij w_ij}, \eqn{S_1 = \tfrac12
#' \sum_{ij} (w_{ij} + w_{ji})^2}{S1 = (1/2) sum_ij (w_ij + w_ji)^2},
#' \eqn{S_2 = \sum_i (w_{i\cdot} + w_{\cdot i})^2}{S2 = sum_i (w_i. +
#' w_.i)^2} with row and column sums \eqn{w_{i\cdot}}{w_i.},
#' \eqn{w_{\cdot i}}{w_.i}.
#'
#' \strong{Algorithm.} Closed form per unit from the sparse rows: the
#' leave-one-out mean and standard deviation for \eqn{G_i}, the full ones
#' for \eqn{G^*_i}{G*_i}; no permutation.
#'
#' \strong{Assumptions.} Ord and Getis (1995): the z values are
#' approximately normal when the neighbourhood holds enough units and
#' the values are not strongly skewed; G of a unit whose neighbours are
#' all its reference values is undefined (`NaN`).
#'
#' @param star `TRUE` for G*, `FALSE` for G (default `TRUE`).
#' @return A numeric vector of z values, one per unit; `NaN` for a unit
#'   without neighbours and, for G, for a unit whose value is the only one
#'   unlike the rest (the others, its reference, then do not vary). A
#'   constant `x` is refused: no z is defined.
#' @references Ord, J. K. and Getis, A. (1995). Local spatial
#'   autocorrelation statistics: distributional issues and an application.
#'   *Geographical Analysis*, 27(4), 286-306.
#'   \doi{10.1111/j.1538-4632.1995.tb00912.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(60), y = runif(60))
#' v <- rpois(60, ifelse(p[, 1] > 0.7, 6, 2))
#' locgi(v, spwt(p, type = "band", d = 0.2, style = "raw"))
#' @export
locgi <- function(x, w, star = TRUE) {
  .Call(C_clab_r_locgi, x, w, star)
}

#' Directional mean and circular variance
#'
#' The mean direction of a set of directions, the mean resultant length
#' `R` (from 0, directions spread evenly, to 1, all the same), the circular
#' variance `1 - R` and the circular standard deviation (Mardia and Jupp
#' 2000): with weights \eqn{w_i} and angles \eqn{\theta_i}{theta_i},
#' \deqn{\begin{aligned} \bar C &= \frac{\sum w_i \cos\theta_i}{\sum w_i}, \\
#'   \bar S &= \frac{\sum w_i \sin\theta_i}{\sum w_i}, \\ \bar\theta &=
#'   \operatorname{atan2}(\bar S, \bar C), \\ R &= \sqrt{\bar C^2 + \bar S^2},
#'   \\
#'   \mathrm{sd} &= \sqrt{-2 \log R}. \end{aligned}}{C = sum w cos(theta) / sum
#'   w, S = sum w sin(theta) / sum w, theta = atan2(S, C), R = sqrt(C^2 +
#'   S^2), sd = sqrt(-2 log R).} Directions are given as angles,
#' or as points seen from an origin (the directions of incidents from an
#' offender's base, say). The mean direction of points depends on the
#' origin chosen. That `R` lies in `[0, 1]` is proved in Lean: see
#' `proof("dirmn")`.
#'
#' @details
#' \strong{Notation.} Directions \eqn{\theta_i}{theta_i}, \eqn{i = 1,
#' \dots, n}{i = 1, ..., n}, in radians anticlockwise from east; for
#' points, \eqn{\theta_i = \operatorname{atan2}(y_i - o_y, x_i -
#' o_x)}{theta_i = atan2(y_i - oy, x_i - ox)} from the origin \eqn{o}
#' (planar; with `lonlat = TRUE` from the degrees as for [cgstat()]);
#' weights \eqn{w_i \ge 0}{w_i >= 0}, 1 each by default.
#'
#' \strong{Algorithm.} Closed form; `theta` is reduced to \eqn{[0, 2\pi)}{[0,
#' 2 pi)} and `bearing` \eqn{= (90 - 180 \bar\theta / \pi) \bmod
#' 360}{= (90 - 180 theta / pi) mod 360}. `sd` is `Inf` at \eqn{R = 0}.
#'
#' \strong{Assumptions.} A descriptive summary: no test of uniformity
#' (such as Rayleigh's) is made, and a bimodal set of directions (two
#' opposite routes) gives a small `R` and a mean direction that
#' describes neither.
#'
#' @inheritParams cgstat
#' @param origin For points: the origin `c(x, y)` (in degrees when
#'   `lonlat = TRUE`); no point may lie on it (default `c(0, 0)`).
#' @param w `NULL` (the default: weight 1 each), or one weight from 0 per
#'   direction, positive sum.
#' @param angle Instead of points: angles in radians, anticlockwise from
#'   east (the x axis); `NULL` (the default) to take the points.
#' @return A named numeric vector: `theta` (the mean direction in radians
#'   anticlockwise from east, in `[0, 2 pi)`; `NaN` when `R` is 0),
#'   `bearing` (the same as a compass bearing, degrees clockwise from
#'   north), `r`, `var`, `sd`, `w` (the total weight) and `n`.
#' @references Mardia, K. V. and Jupp, P. E. (2000). *Directional
#'   Statistics*. Wiley. \doi{10.1002/9780470316979}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' dirmn(c(1, 2, 0), c(1, 1, 3), origin = c(0, 0))
#' dirmn(angle = c(0.1, 0.2, 6.2))
#' @export
dirmn <- function(x = NULL, y = NULL, origin = c(0, 0), w = NULL,
                  angle = NULL, lonlat = FALSE) {
  .Call(C_clab_r_dirmn, x, y, origin, w, angle, lonlat)
}
