#' Space-time scan statistic of incidents
#'
#' Kulldorff's space-time permutation scan (Kulldorff, Heffernan, Hartman,
#' Assuncao and Mostashari 2005), which needs the incidents alone, no
#' population: cylinders are circles of radius `r` about each distinct
#' incident location times windows `[s, s + tw)` that start at each
#' distinct incident time. A cylinder holding \eqn{c} incidents, of
#' \eqn{n_C} in its circle (at any time) and \eqn{n_W} in its window
#' (anywhere), of \eqn{n} in all, expects \eqn{e = n_C n_W / n} when
#' place and time are independent, and scores the Poisson log-likelihood ratio
#' \deqn{\mathrm{LLR} = c \log\frac{c}{e} + (n - c) \log\frac{n - c}{n -
#' e} \quad (c > e), \qquad 0 \text{ otherwise}}{LLR = c log(c / e) + (n
#' - c) log((n - c) / (n - e)) for c > e, 0 otherwise}
#' (Kulldorff 1997). The most likely cluster has the largest ratio;
#' secondary clusters follow in order of their ratio, each the best of its
#' circle among those whose circles overlap none chosen before. Each p-value
#' compares the cluster's ratio with the largest ratio of the whole scan with
#' the times shuffled among the locations `nsim` times from `seed`, so a
#' secondary cluster's p-value is conservative. The shuffles run over the
#' incidents in the order of their coordinates and times, so the clusters and
#' the p-values do not depend on the order of the rows; a tie in the ratio goes
#' to the centre first in that order. That the ratio is never negative is proved
#' in Lean: see `proof("kscan")`. The work grows as the number of locations
#' times `length(r)` times the distinct times times `length(tw)`, for the scan
#' and for each permutation. A cluster is a place and time to look at
#' more closely, not a finding about anyone in it.
#'
#' @param nsim The number of permutations: a whole number from 0.
#'   Default `999`.
#' @inheritParams gstr
#' @inheritParams knxnr
#' @section Setting and notation:
#' Incidents \eqn{i = 1, \dots, n}{i = 1, ..., n} at \eqn{s_i} and times
#' \eqn{t_i}; a cylinder \eqn{Z} (a circle of radius `r` about an incident
#' location, a window of length `tw` from an incident time); \eqn{c},
#' \eqn{n_C}, \eqn{n_W}, \eqn{e} and LLR as above; `rr` is \eqn{(c / e) /
#' ((n - c) / (n - e))}{(c / e) / ((n - c) / (n - e))}.
#'
#' @section Algorithm:
#' Every cylinder enumerated (the cost above); the clusters chosen greedily
#' by ratio under the non-overlap rule; `nsim` permutations of the times
#' among the locations, each rescanned for its largest ratio.
#'
#' @section Assumptions:
#' Under the null, place and time are independent (the space-time
#' interaction is what is tested); the circles and windows are the only
#' shapes searched; the test conditions on the observed margins, so a
#' change of the population at risk in both space and time can mimic a cluster.
#'
#' @param r The radii of the circles: positive and increasing, in the unit
#'   of the coordinates (metres when `lonlat = TRUE`).
#' @param tw The lengths of the windows: positive, in the unit of `t`.
#' @param minc The fewest incidents a cluster holds: a whole number from 1.
#'   Default `2`.
#' @param top The most clusters reported: a whole number from 1. Default `1`.
#' @return A list of class `kscan`: `cl`, a data frame with one row per
#'   cluster, most likely first: its centre `x`, `y` (in degrees when
#'   `lonlat = TRUE`), `r`, `start` and `end` (the window `[start, end)`),
#'   `n` (incidents in the cylinder), `exp`, `ncirc` and `nwin` (incidents
#'   in its circle and in its window), `rr` (the relative risk inside
#'   against outside), `llr` and `p` (`(1 + #{max* >= llr}) / (nsim + 1)`,
#'   `NaN` without permutations); `memb`, each incident's cluster or `NA`;
#'   `n` and `nsim`.
#' @references Kulldorff, M. (1997). A spatial scan statistic.
#'   *Communications in Statistics - Theory and Methods*, 26(6), 1481-1496.
#'   \doi{10.1080/03610929708831995}
#'
#'   Kulldorff, M., Heffernan, R., Hartman, J., Assuncao, R. and
#'   Mostashari, F. (2005). A space-time permutation scan statistic for
#'   disease outbreak detection. *PLoS Medicine*, 2(3), e59.
#'   \doi{10.1371/journal.pmed.0020059}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = c(runif(150, 0, 20), rnorm(20, 5, 0.3)),
#'            y = c(runif(150, 0, 20), rnorm(20, 15, 0.3)))
#' t <- c(sample(0:99, 150, TRUE), sample(40:44, 20, TRUE))
#' s <- kscan(p, t = t, r = c(1, 3), tw = c(5, 20), top = 2, nsim = 99,
#'            seed = 1)
#' s
#' @export
kscan <- function(x, y = NULL, t, r, tw, minc = 2, top = 1, nsim = 999,
                  seed = NULL, lonlat = FALSE) {
  if (inherits(t, "POSIXt")) {
    t <- as.numeric(as.POSIXct(t)) / 86400
  } else if (inherits(t, "Date")) {
    t <- as.numeric(t)
  }
  .Call(C_clab_r_kscan, x, y, t, r, tw, minc, top, nsim, seed, lonlat)
}

#' @export
print.kscan <- function(x, ...) {
  cat("kscan: ", nrow(x[["cl"]]), " clusters of ", x[["n"]],
      " incidents, ", x[["nsim"]], " permutations\n", sep = "")
  print(x[["cl"]], row.names = FALSE)
  invisible(x)
}
