#' Treated, comparison and excluded places around sites
#'
#' The buffer design of place-based evaluations: a place (a block, an
#' address) within distance `r` of a site (a new facility, a treated
#' corner) is treated; one within `r` of a comparison point and farther
#' than `buf` from every site is a comparison; the rest are excluded, so
#' that spillover from the sites (displacement or a diffusion of benefits,
#' Bowers and Johnson 2003) does not reach the comparison. `buf` should be
#' several times `r`.
#'
#' With \eqn{d_s(i)} the distance from place \eqn{i} to the nearest site
#' and \eqn{d_c(i)} to the nearest comparison point, place \eqn{i} is
#' treated when \eqn{d_s(i) \le r}{d_s(i) <= r}, a comparison when
#' \eqn{d_s(i) > r}, \eqn{d_c(i) \le r}{d_c(i) <= r} and \eqn{d_s(i) >}
#' `buf`, and excluded otherwise. A place within `r` of both a site and a
#' comparison point is treated. Distances are straight lines in the plane
#' of the coordinates (projected to metres when `lonlat = TRUE`). The
#' assignment is a design, not a finding: whether the buffer is wide
#' enough is a judgement about how far an effect can travel, and the
#' counts in `n` show how many places each choice leaves.
#'
#' Errors: `x`, `y`, `site` or `comp` not coordinates of the forms
#' [cgstat()] accepts, or not finite; `r` not one number above 0; `buf`
#' below 0.
#'
#' @section Setting and notation:
#' Places \eqn{i = 1, \dots, n}{i = 1, ..., n} at \eqn{s_i}{s_i}, sites
#' \eqn{t_1, \dots, t_S}{t_1, ..., t_S}, comparison points \eqn{c_1,
#' \dots, c_C}{c_1, ..., c_C}; \eqn{d_s(i) = \min_k \lVert s_i - t_k
#' \rVert}{d_s(i) = min_k ||s_i - t_k||} and \eqn{d_c(i) = \min_k \lVert
#' s_i - c_k \rVert}{d_c(i) = min_k ||s_i - c_k||}; \eqn{r}{r} the radius
#' and \eqn{B}{B} = `buf`.
#'
#' @section Algorithm:
#' For each place the two nearest distances by a scan of all sites and
#' comparison points, \eqn{O(n (S + C))}{O(n (S + C))}, then the rule
#' above in order: treated first, then comparison, else excluded. Ties at
#' a boundary go to the side that includes it (\eqn{\le r}{<= r}; a
#' distance equal to `buf` is excluded).
#'
#' @section Assumptions:
#' Effects of a site reach no farther than \eqn{r}{r} for the treated and
#' spill over no farther than \eqn{B}{B}: a comparison place within the
#' true reach of a site understates the effect (or, with displacement,
#' overstates it). Straight-line distance stands for exposure; along a
#' street network it can be much longer.
#'
#' @inheritParams cgstat
#' @param site,comp The sites and the comparison points, as coordinates in
#'   the form of `x` (longitude and latitude when `lonlat = TRUE`).
#' @param r The treatment radius: positive, in the unit of the coordinates
#'   (metres when `lonlat = TRUE`).
#' @param buf The distance from every site a comparison place keeps, from
#'   0. Default `3 * r`.
#' @return A list of class `bufas`: `pts`, a data frame with one row per
#'   place: `grp` (a factor: treated, comparison, excluded), `dsite` and
#'   `dcomp` (the distances to the nearest site and comparison point); `n`,
#'   the counts of the groups; `par`, `r` and `buf`.
#' @references Bowers, K. J. and Johnson, S. D. (2003). Measuring the
#'   geographical displacement and diffusion of benefit effects of crime
#'   prevention activity. *Journal of Quantitative Criminology*, 19(3),
#'   275-301. \doi{10.1023/A:1024909009240}
#' @seealso [cgstat()] for the forms of the coordinates.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' p <- cbind(x = runif(200, 0, 5000), y = runif(200, 0, 5000))
#' b <- bufas(p, site = cbind(c(1000, 3500), c(1200, 3000)),
#'            comp = cbind(c(2500, 4500), c(500, 4000)), r = 330)
#' b
#' @export
bufas <- function(x, y = NULL, site, comp, r, buf = 3 * r, lonlat = FALSE) {
  # the default buf multiplies r: r is checked first, so that a factor or
  # text there is refused rather than multiplied
  if (!is.numeric(r) || is.object(r)) {
    stop("bufas: `r` must be one number strictly between 0 and Inf.",
         call. = FALSE)
  }
  .Call(C_clab_r_bufas, x, y, site, comp, r, buf, lonlat)
}

#' @export
print.bufas <- function(x, ...) {
  cat("bufas: radius ", format(x[["par"]][["r"]]), ", buffer ",
      format(x[["par"]][["buf"]]), "\n", sep = "")
  print(x[["n"]])
  invisible(x)
}
