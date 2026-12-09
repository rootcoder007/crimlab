#' Moran, Geary and Getis-Ord correlograms by distance band
#'
#' Spatial autocorrelation of values at points computed separately for
#' each band of inter-point distance (a correlogram), with a permutation
#' envelope, as in the Moran, Geary and Getis-Ord correlograms of
#' CrimeStat IV.
#'
#' @section Setting and notation:
#' Points \eqn{i = 1, \dots, n}{i = 1, ..., n} at coordinates
#' \eqn{(x_i, y_i)}{(x_i, y_i)} carry values \eqn{v_i}{v_i} (a count or
#' rate per zone centroid, an intensity); \eqn{d_{ij}}{d_ij} is the
#' Euclidean distance. The bands are given by breaks \eqn{0 \le b_0 < b_1
#' < \dots < b_K}{0 <= b_0 < b_1 < ... < b_K}; band \eqn{k}{k} holds the
#' pairs with \eqn{b_{k-1} < d_{ij} \le b_k}{b_(k-1) < d_ij <= b_k} (the
#' first band closed at \eqn{b_0}{b_0}), or with \eqn{b_0 \le d_{ij} \le
#' b_k}{b_0 <= d_ij <= b_k} when `cum = TRUE` (the concentric circles of
#' CrimeStat). Without `breaks`, \eqn{b_k = k\, d_{\max} / K}{b_k = k dmax
#' / K} with \eqn{K}{K} = `nb` (the CrimeStat default is 10 intervals of
#' the largest distance). The band weights are \eqn{w^{(k)}_{ij} = 1}{w_ij
#' = 1} (`wt = "binary"`) or \eqn{1 / \max(d_{ij}, d_{\min})}{1 / max(d_ij,
#' dmin)} (`wt = "inverse"`; `dmin = 1` in the map unit is the CrimeStat
#' small-distance adjustment, which caps each weight at 1) for pairs in
#' the band and 0 otherwise, \eqn{S_0^{(k)} = \sum_{i \ne j}
#' w^{(k)}_{ij}}{S0_k = sum_(i != j) w_ij}. With \eqn{\bar v}{vbar} the
#' mean and \eqn{z_i = v_i - \bar v}{z_i = v_i - vbar}:
#' \deqn{I_k = \frac{n}{S_0^{(k)}} \frac{\sum_{i \ne j} w^{(k)}_{ij} z_i
#'   z_j}{\sum_i z_i^2}, \qquad C_k = \frac{(n - 1) \sum_{i \ne j}
#'   w^{(k)}_{ij} (v_i - v_j)^2}{2 S_0^{(k)} \sum_i z_i^2}, \qquad G_k =
#'   \frac{\sum_{i \ne j} w^{(k)}_{ij} v_i v_j}{\sum_{i \ne j} v_i
#'   v_j}.}{I_k = n / S0_k sum_(i != j) w_ij z_i z_j / sum z_i^2;  C_k =
#'   (n - 1) sum_(i != j) w_ij (v_i - v_j)^2 / (2 S0_k sum z_i^2);  G_k =
#'   sum_(i != j) w_ij v_i v_j / sum_(i != j) v_i v_j.}
#' Under random assignment of the values to the points, \eqn{E(I_k) =
#' -1/(n-1)}{E(I_k) = -1/(n - 1)}, \eqn{E(C_k) = 1}{E(C_k) = 1} and
#' \eqn{E(G_k) = S_0^{(k)} / (n(n-1))}{E(G_k) = S0_k / (n (n - 1))}.
#'
#' @section Inference:
#' `z` is the statistic standardised by its mean and variance under
#' randomisation (Cliff and Ord 1981), taken from [gmoran()] (`zr`),
#' [gearc()] (`zr`, which is \eqn{(1 - C_k)/\mathrm{sd}}{(1 - C_k) / sd},
#' positive for positive autocorrelation) and [gorg()] (`z`) run on the
#' band weights; it is asymptotically standard normal, and a poor guide
#' for bands with few pairs. The envelope comes from `nsim` random
#' permutations of the values over the points (the same permutation for
#' every band, drawn from `seed` as R draws `sample.int(n)` after
#' `set.seed(seed)`): `envlo` and `envhi` are the \eqn{(1 - \ell)/2}{(1 -
#' level) / 2} and \eqn{(1 + \ell)/2}{(1 + level) / 2} quantiles of the
#' permuted statistics (`stats::quantile()` type 7; `level = 0.95` gives
#' the 2.5th and 97.5th percentiles that CrimeStat prints), `min` and `max`
#' their range, and
#' \deqn{p_k = \frac{1 + \min(\#\{S^*_k \ge S_k\}, \#\{S^*_k \le
#'   S_k\})}{n_{sim} + 1}}{p_k = (1 + min(#{S* >= S}, #{S* <= S})) / (nsim
#'   + 1)}
#' the permutation p-value of the more extreme tail (double it for a
#' two-sided test). The bands are tested one by one: nothing corrects for
#' the number of bands, and the envelope is pointwise, not simultaneous.
#'
#' @section Algorithm:
#' All \eqn{n(n-1)/2}{n (n - 1) / 2} distances are computed once and each
#' pair is given its band; each statistic is a band sum over pairs, so a
#' permutation costs \eqn{O(n^2)}{O(n^2)} for all bands together, and the
#' whole call \eqn{O(n^2 (n_{sim} + K))}{O(n^2 (nsim + K))}. The number of
#' pairs is capped at 2^26.
#'
#' @section Assumptions and failure cases:
#' The permutation envelope assumes the values are exchangeable over the
#' points under the null; it is not valid for regression residuals. A
#' band with no pair has `NA` statistics. Constant `v` is refused for
#' Moran and Geary; Getis-Ord needs `v` from 0 with two positive values.
#' Coincident points with inverse weights need `dmin > 0`. Missing values
#' are refused (drop them first). Distances are planar: project longitude
#' and latitude first.
#'
#' @section Relation to other software:
#' With binary weights and `cum = FALSE`, the band Moran's I equals
#' `spdep::moran()` with style `"B"` weights of the
#' `spdep::dnearneigh()` band (`spdep::sp.correlogram()` uses lag orders
#' of a neighbour graph, not distance bands; `pgirmess::correlog()` uses
#' distance classes like these). The adjusted Geary of CrimeStat is
#' \eqn{1 - C}{1 - C}.
#'
#' @param x,y Coordinates: `x` and `y` vectors, or a two-column matrix or
#'   data frame in `x` with `y = NULL`; planar, finite.
#' @inheritParams vgemp
#' @param breaks `NULL` (the default: `nb` equal bands) or increasing band
#'   limits from 0 (at least two).
#' @param nb The number of equal bands up to the largest distance when
#'   `breaks` is `NULL` (default 10).
#' @param stat `"moran"`, `"geary"` or `"getis"` (default `"moran"`).
#' @param wt `"binary"` or `"inverse"` (distance) weights within a band
#'   (default `"binary"`).
#' @param dmin Distances below `dmin` count as `dmin` in inverse weights
#'   (default 0).
#' @param cum `TRUE` for cumulative bands (all pairs up to each limit).
#'   Default `FALSE`.
#' @param nsim The number of permutations for the envelope (0 for none).
#'   Default 99.
#' @param seed The seed of the permutations (default 42).
#' @param level The coverage of the pointwise envelope (default 0.95).
#' @return A list of class `spcorr`: `tab`, a data frame with one row per
#'   band: `lo`, `hi` (its limits), `npair` (unordered pairs in it),
#'   `stat`, `e` (its expectation), `z`, `envlo`, `envhi`, `min`, `max`,
#'   `pperm` (`NA` without permutations); and `stat`, `n`, `nsim`,
#'   `level`.
#' @references Levine, N. (2013). *CrimeStat IV: A Spatial Statistics
#'   Program for the Analysis of Crime Incident Locations*, NCJ 242960
#'   (program version 4.02), ch. 5, pp. 5.26-5.39. Ned Levine & Associates,
#'   Houston, and the National Institute of Justice, Washington, DC.
#'
#'   Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
#'   Applications*. Pion, London.
#'
#'   Getis, A. and Ord, J. K. (1992). The analysis of spatial association
#'   by use of distance statistics. *Geographical Analysis*, 24(3),
#'   189-206. \doi{10.1111/j.1538-4632.1992.tb00261.x}
#'
#'   Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied
#'   Spatial Data Analysis with R*, 2nd ed., sec. 9.3. Springer.
#'   \doi{10.1007/978-1-4614-7618-4}
#' @seealso [gmoran()], [gearc()], [gorg()], [spwt()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(runif(80), runif(80))
#' v <- p[, 1] + p[, 2] + rnorm(80, sd = 0.3)
#' r <- spcorr(p, v = v, nb = 6, nsim = 99, seed = 1)
#' r$tab[, c("hi", "stat", "envlo", "envhi")]
#' plot(r)
#' @export
spcorr <- function(x, y = NULL, v, breaks = NULL, nb = 10, stat = "moran",
                   wt = "binary", dmin = 0, cum = FALSE, nsim = 99,
                   seed = 42, level = 0.95) {
  p <- .p4xy(x, y, "spcorr")
  r <- .sv("spcorr", list(x = p$x, y = p$y, v = v, breaks = breaks, nb = nb,
                          stat = stat, wt = wt, dmin = dmin, cum = cum,
                          nsim = nsim, seed = seed, level = level), "spfit")
  r$tab <- as.data.frame(r$tab)
  r
}

#' @rdname spcorr
#' @param ... Passed to the plotting layer (`xlim`, `ylim`, ...).
#' @inheritParams plot.lnnidx
#' @return `plot()`: the drawn data, invisibly.
#' @export
plot.spcorr <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "spcorr", "tab")
  t <- x$tab
  mid <- (t$lo + t$hi) / 2
  nm <- c(moran = "Moran's I", geary = "Geary's C", getis = "Getis-Ord G")
  s <- nm[[x$stat]]
  ys <- list(observed = t$stat, `under randomisation` = t$e)
  na <- rep(NA_real_, nrow(t))
  lo <- if (x$nsim > 0) list(t$envlo, na)
  hi <- if (x$nsim > 0) list(t$envhi, na)
  ttl <- if (x$nsim > 0) {
    sprintf("%s correlogram, %g%% envelope of %d permutations", s,
            100 * x$level, x$nsim)
  } else {
    sprintf("%s correlogram", s)
  }
  invisible(.plines(mid, ys, .pmain(main, ttl), "Distance (band middle)", s,
                    col, pal, lo = lo, hi = hi, ...))
}

#' Coordinates for the spatial kernels: x and y vectors, or a two-column
#' matrix or data frame in x.
#' @noRd
.p4xy <- function(x, y, fn, xn = "x", yn = "y") {
  if (is.null(y)) {
    if (is.null(dim(x)) || ncol(x) != 2L) {
      if (is.null(yn)) .ckstop(fn, "`%s` must be a two-column matrix", xn)
      .ckstop(fn, "`%s` must be a two-column matrix when `%s` is NULL", xn,
              yn)
    }
    y <- x[, 2]
    x <- x[, 1]
  }
  if (!is.numeric(x) || !is.numeric(y)) {
    .ckstop(fn, "`%s` and `%s` must be numeric coordinates", xn,
            if (is.null(yn)) "y" else yn)
  }
  list(x = as.numeric(x), y = as.numeric(y))
}
