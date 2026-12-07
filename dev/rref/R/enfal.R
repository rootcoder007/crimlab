# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Enforcement hours allocated in proportion to risk or exposure
#'
#' Shares a total of enforcement hours (or shifts, or officers) among
#' sites, roads or districts in proportion to weights the analyst chooses:
#' expected collisions from [ebsafe()], their excess over prediction,
#' fatal and injury collisions, vehicle-kilometres from [trfx()]; exact
#' shares and whole units by largest remainders, with an optional floor
#' for every site.
#'
#' @section Method:
#' Weights \eqn{w_i \ge 0}{w_i >= 0}, total \eqn{H}, floors \eqn{f_i} (`min`).
#' The
#' exact allocation is \eqn{q_i = f_i + (H - \sum f)\, w_i / \sum w}{q_i =
#' f_i + (H - sum f) w_i / sum w}. Whole units: each site gets \eqn{f_i +
#' \lfloor (H - \sum f) w_i / \sum w \rfloor}{f_i + floor(quota)} and the
#' units left are given one each to the sites with the largest
#' remainders, ties to the earlier site (Hamilton's method of largest
#' remainders). \eqn{H} and the floors must be whole for `int`.
#'
#' @section Algorithm:
#' The quotas \eqn{(H - \sum f)\, w_i / \sum w}{(H - sum f) w_i / sum w},
#' their whole parts, then the units left given in order of decreasing
#' remainder (ties by position). Closed form, one sort.
#'
#' @section Assumptions: choosing weights:
#' The weights are a policy choice, not an estimate. Raw collision counts
#' carry regression to the mean (a site with a bad year gets hours it will
#' not need), so expected counts or excesses from [ebsafe()] are the
#' better weights (Hauer et al. 2002); weights by exposure spread
#' presence evenly over traffic. Negative excesses are set to 0 by the
#' caller, not here. The defaults (no floor) are plain choices.
#'
#' Errors: `w` not numbers from 0 with a positive total; `total` not one
#' number from 0; `min` not one number or one per site from 0, summing to
#' more than `total`; `total` or `min` not whole.
#'
#' @param w The weight of each site: numbers from 0 (named or not).
#' @param total The hours (or units) to share: one whole number from 0.
#' @param min The floor of each site: whole numbers from 0. Default `0`.
#' @return A data frame with a row per site: `site` (the names of `w`, or
#'   numbers), `w`, `share`, `exact`, `int`.
#' @references
#'   Hauer, E., Harwood, D. W., Council, F. M. and Griffith, M. S. (2002).
#'   Estimating safety by the empirical Bayes method: a tutorial.
#'   *Transportation Research Record*, 1784(1), 126-131.
#'   \doi{10.3141/1784-16}
#' @seealso [ebsafe()], [crtrt()], [trfx()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' enfal(c(a = 10.2, b = 9.6, c = 6.1, d = 4.5), total = 100, min = 5)
#' @export
enfal <- function(w, total, min = 0) {
  fn <- "enfal"
  nm <- names(w)
  w <- as.vector(.cknum(w, "w", fn, scalar = FALSE, min = 0))
  if (sum(w) == 0) .ckstop(fn, "`w` must have a positive total")
  total <- .cknum(total, "total", fn, min = 0, whole = TRUE)
  f <- as.vector(.cknum(min, "min", fn, scalar = FALSE, min = 0,
                        whole = TRUE))
  if (!length(f) %in% c(1L, length(w))) {
    .ckstop(fn, "`min` must be one number or one per site, %d", length(w))
  }
  f <- rep_len(f, length(w))
  if (sum(f) > total) .ckstop(fn, "the floors sum to more than `total`")
  h <- total - sum(f)
  q <- h * w / sum(w)
  b <- floor(q + 1e-9)
  left <- h - sum(b)
  rem <- q - b
  o <- order(-rem, seq_along(rem))
  add <- numeric(length(w))
  if (left > 0) add[o[seq_len(left)]] <- 1
  data.frame(site = if (!is.null(nm)) nm else as.character(seq_along(w)),
             w = w, share = w / sum(w), exact = f + q, int = f + b + add,
             stringsAsFactors = FALSE)
}
