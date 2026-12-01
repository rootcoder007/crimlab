#' Points in polygons, and the population the units cover
#'
#' Says which region (a ward, a patrol zone, a census tract) each point
#' lies in. Finds the region holding each point (a facility, a station,
#' an incident) by the even-odd rule (a ray from the point crosses the
#' region's edges an odd number of times; Shimrat 1962), a point on a
#' boundary counting as inside; a region given as several rings (parts and
#' holes) is one
#' region, and a hole is any ring inside another of the same region. A
#' point outside every region gets `NA`; one inside overlapping regions
#' takes the first by label and `nreg` says how many hold it. Coordinates
#' are taken as planar (longitude and latitude work for regions small
#' enough that their edges are straight in degrees).
#'
#' With the regions' populations \eqn{P_r}, the coverage: the population
#' of the regions holding a unit, and its share of the total,
#' \deqn{\mathrm{covshr} = \frac{\sum_{r \in U} P_r}{\sum_r P_r},}{covshr
#' = sum_(r in U) P_r / sum_r P_r,} with \eqn{U} the regions holding at
#' least one point (`covpop` the numerator, `totpop` the denominator,
#' `uncpop` their difference; `popshr` is each region's \eqn{P_r / \sum
#' P}{P_r / sum P}). That share is not a
#' rate denominator. A region without a unit is not unserved: units serve
#' catchments, which a location does not state, and a rate built on the
#' regions that hold units pairs a partial denominator with a whole
#' numerator, inflating it unevenly.
#'
#' \strong{Setting and notation.} Points \eqn{s_i = (x_i, y_i)}, \eqn{i
#' = 1, \dots, n}{i = 1, ..., n}; regions \eqn{r = 1, \dots, R}{r = 1,
#' ..., R} in the sorted order of their labels, each a set of rings of
#' vertices \eqn{(v_1, \dots, v_m)}{(v_1, ..., v_m)} closed from
#' \eqn{v_m} to \eqn{v_1}; \eqn{P_r} = `pop`. Point \eqn{i} is in region
#' \eqn{r} when it lies on an edge of \eqn{r} or when the number of edges
#' \eqn{(v_k, v_{k+1})}{(v_k, v_k+1)} of all rings of \eqn{r} with
#' \eqn{1\{y_k > y_i\} \ne 1\{y_{k+1} > y_i\}}{1{y_k > y_i} != 1{y_k+1 >
#' y_i}} and \eqn{x_i < x_k + (y_i - y_k)(x_{k+1} - x_k) / (y_{k+1} -
#' y_k)}{x_i < x_k + (y_i - y_k)(x_k+1 - x_k) / (y_k+1 - y_k)} is odd.
#'
#' \strong{Algorithm.} For each point and region, a bounding-box test,
#' then one pass over the region's edges: \eqn{O(n V)}{O(n V)} for
#' \eqn{V} vertices in all. "On an edge" is a cross product of at most
#' \eqn{10^{-12}}{1e-12} relative to the edge's length (and the point
#' within the edge's box), so boundary points are inside up to rounding.
#' Exact, no iteration.
#'
#' \strong{Assumptions.} Planar coordinates; rings that do not cross
#' themselves; regions that tile without overlap if each point is to have
#' one region.
#'
#' Polygons from a spatial file convert with, for instance,
#' `sf::st_coordinates()`, whose columns `X`, `Y`, `L1` (ring) and `L2` or
#' `L3` (feature) become `x`, `y`, `ring` and `id`.
#'
#' Errors: `poly` not a data frame of `x`, `y` (or `lon`, `lat`) and
#' `id`, fewer than three vertices in `poly`, non-finite coordinates,
#' `pop` not one number from 0 per region.
#'
#' @inheritParams kdsurf
#' @param poly The regions: a data frame with columns `x` and `y` (or `lon`
#'   and `lat`), the vertices in order around each ring, `id` (the region's
#'   label) and, for regions of several rings, `ring`.
#' @param pop `NULL`, or the population of each region (from 0), in the
#'   sorted order of the labels.
#' @return A list of class `pinpl`: `reg` (each point's region label, `NA`
#'   outside), `nreg` (the regions holding it), `regs` (a data frame of
#'   `region`, `units`, `pop`, `hasunit` and `popshr`), and `cov`, a named
#'   vector: `regions`, `withunit`, `units`, `totpop`, `covpop`, `uncpop` and
#'   `covshr` (`NA` without populations).
#' @references Shimrat, M. (1962). Algorithm 112: position of point
#'   relative to polygon. *Communications of the ACM*, 5(8), 434.
#'   \doi{10.1145/368637.368653}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' sq <- function(x0, id) {
#'   data.frame(x = x0 + c(0, 1, 1, 0), y = c(0, 0, 1, 1), id = id)
#' }
#' poly <- rbind(sq(0, "A"), sq(1, "B"), sq(2, "C"))
#' u <- pinpl(cbind(x = c(0.5, 0.2, 2.5, 9), y = c(0.5, 0.7, 0.5, 9)),
#'            poly = poly, pop = c(1200, 800, 450))
#' u
#' u$reg
#' @export
pinpl <- function(x, y = NULL, poly, pop = NULL) {
  .Call(C_clab_r_pinpl, x, y, poly, pop)
}

#' @export
print.pinpl <- function(x, ...) {
  v <- x[["cov"]]
  cat("pinpl: ", v[["units"]], " of ", length(x[["reg"]]),
      " points in ", v[["withunit"]], " of ", v[["regions"]], " regions",
      sep = "")
  if (!is.na(v[["covshr"]])) {
    cat("; they cover ", format(signif(100 * v[["covshr"]], 3)),
        "% of the population, which is not a rate denominator", sep = "")
  }
  cat("\n")
  print(x[["regs"]], row.names = FALSE)
  invisible(x)
}

#' Crosswalk of counts between two sets of areal units
#'
#' Moves values (counts, populations) kept on one set of units (an old
#' boundary version, say) onto another, through the pairs of a source and
#' a target unit that overlap: each source's value is split among its
#' targets in proportion to `area`, the size of the overlap (its area, or
#' its population for a population-weighted crosswalk), which assumes the
#' value spread uniformly over the source (areal weighting; Lam 1983):
#' \deqn{\hat y_t = \sum_s x_s \frac{a_{st}}{\sum_{t'} a_{st'}},}{y_t =
#' sum_s x_s a_st / sum_t' a_st',} with \eqn{x_s} the value of source
#' \eqn{s}, \eqn{a_{st}}{a_st} the size of its overlap with target
#' \eqn{t}, and the inner sum over the targets paired with \eqn{s} (an
#' even split, \eqn{1 / k_s}{1 / k_s} over its \eqn{k_s} pairs, when
#' `area` is `NULL` or all its overlaps are 0). Where each source lies in one
#' target (a boundary version that only merges units) the result is exact
#' aggregation and `exact` is `TRUE`; splitting a source is an
#' approximation. A source with no pair is lost (`lost`), and each source's
#' main target (its largest share) maps an old identifier onto the new
#' scheme. The concentration of the result across the targets is reported
#' as the Gini coefficient and the share of the largest `top` targets,
#' \deqn{G = \frac{1}{n}\Big(n + 1 - 2 \frac{\sum_{i=1}^n C_i}{C_n}\Big),
#' \quad \mathrm{top}_k = \frac{\sum_{i > n - k} y_{(i)}}{C_n},}{
#' G = (n + 1 - 2 sum_i C_i / C_n) / n,
#' top_k = (sum of the k largest) / C_n,} with
#' \eqn{y_{(1)} \le \dots \le y_{(n)}}{y_(1) <= ... <= y_(n)} the \eqn{n}
#' targets' values sorted and \eqn{C_i} their running sums; \eqn{G} is 0
#' when the values are equal and near 1 when one target holds nearly all
#' (meaningful for non-negative values; 0 when the total is 0).
#'
#' \strong{Setting and notation.} Sources \eqn{s} with values
#' \eqn{x_s}, pairs \eqn{(s, t)} with overlap sizes \eqn{a_{st} \ge
#' 0}{a_st >= 0}, \eqn{k_s} the pairs of source \eqn{s}; the share of a
#' pair is \eqn{\pi_{st} = a_{st} / \sum_{t'} a_{st'}}{pi_st = a_st /
#' sum_t' a_st'} (or \eqn{1 / k_s}), the main target of \eqn{s} the
#' \eqn{t} of largest \eqn{\pi_{st}}{pi_st} (the first pair given at a
#' tie), `lost` \eqn{= \sum_{s: k_s = 0} x_s}{= sum of x_s over the
#' sources with no pair} and `exact` true when every \eqn{k_s \le 1}{k_s
#' <= 1}.
#'
#' \strong{Algorithm.} Two passes over the pairs, compensated sums for
#' the Gini coefficient after one sort of the targets' values: \eqn{O(P +
#' n \log n)}{O(P + n log n)} for \eqn{P} pairs and \eqn{n} targets.
#' Nothing is estimated, so there is no variance.
#'
#' \strong{Assumptions.} Areal weighting assumes each source's value is
#' spread over it in proportion to `area`.
#'
#' The split is a model, not a measurement: crime and people cluster
#' within units, so a source split by area puts counts where nobody lives.
#' A population-weighted `area` is usually closer.
#'
#' Errors: a non-finite value, no pairs, a pair naming a source not in
#' `id`, an overlap below 0, `id` missing or with a label twice, `top`
#' below 1.
#'
#' @param x The values of the source units: finite numbers.
#' @param from,to The overlapping pairs: the source unit (a label in `id`)
#'   and the target unit of each, as many as there are pairs.
#' @param area `NULL` to split each source evenly among its targets, or the
#'   size of each overlap, from 0.
#' @param id The labels of the source units, one per value of `x`, each
#'   once; by default `names(x)`.
#' @param top The numbers of largest targets whose share is reported:
#'   whole numbers from 1. Default `c(10, 20)`.
#' @return A list of class `arwt`: `out`, a data frame of `to` and `value`
#'   (every target in a pair, in sorted order); `map`, a data frame of
#'   `from`, `to` (its main target) and `share`; `exact`; `lost`; and
#'   `conc`, a named vector: `gini` and `top<k>`.
#' @references Lam, N. S.-N. (1983). Spatial interpolation methods: a
#'   review. *The American Cartographer*, 10(2), 129-150.
#'   \doi{10.1559/152304083783914958}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # four old units onto three new ones; unit d is split 70/30 by area
#' arwt(c(a = 120, b = 40, c = 60, d = 100),
#'      from = c("a", "b", "c", "d", "d"), to = c("N1", "N1", "N2", "N2", "N3"),
#'      area = c(1, 1, 1, 7, 3), top = 1)
#' @export
arwt <- function(x, from, to, area = NULL, id = names(x), top = c(10, 20)) {
  if (is.null(id)) {
    stop("arwt: `id` must name each source unit (or `x` have names).",
         call. = FALSE)
  }
  .Call(C_clab_r_arwt, x, id, from, to, area, top)
}

#' @export
print.arwt <- function(x, ...) {
  cat("arwt: ", nrow(x[["map"]]), " sources onto ", nrow(x[["out"]]),
      " targets, ", if (x[["exact"]]) "exact (no source split)" else
        "sources split by overlap", if (x[["lost"]] != 0)
          paste0(", ", format(x[["lost"]]), " lost"), "\n", sep = "")
  print(x[["out"]], row.names = FALSE)
  print(signif(x[["conc"]], 4))
  invisible(x)
}
