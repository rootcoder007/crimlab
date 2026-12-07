# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Fewest shifts that cover an hourly staffing curve
#'
#' The least number of shifts of one length, and when each starts, so that
#' every hour of a daily or weekly cycle has at least the officers (or
#' call-takers) it needs on duty, e.g. the numbers [erlstf()] or
#' [ptstaf()] give by hour. The cycle wraps: a shift that starts at 22:00
#' covers the first hours of the next day. The answer is an exact optimum
#' for this class of problems.
#'
#' @section Setting and problem:
#' Hours \eqn{h = 0, \dots, T-1}{h = 0, ..., T-1} of a cycle (\eqn{T =
#' 24} for a day, 168 for a week, the length of `dem`), demand \eqn{d_h}
#' (fractional demands are rounded up), shifts of \eqn{L} whole hours that
#' may start at the hours of a set \eqn{J} (`start`; all hours by
#' default), \eqn{x_j} shifts starting at hour \eqn{j}:
#' \deqn{\min \sum_{j} x_j \quad \text{s.t.} \quad \sum_{k=0}^{L-1}
#'   x_{(h-k) \bmod T} \ge d_h \;\; \forall h, \qquad x_j \in
#'   \{0, 1, \dots\}, \; x_j = 0 \text{ for } j \notin J.}{min sum x_j
#'   subject to sum_{k<L} x_{(h-k) mod T} >= d_h for all h, x_j whole
#'   numbers from 0, x_j = 0 outside J.}
#'
#' @section Algorithm:
#' With partial sums \eqn{y_t = \sum_{j \le t} x_j}{y_t = sum_{j<=t} x_j}
#' (\eqn{y_{-1} = 0}, \eqn{y_{T-1} = S} the total) the cover of hour
#' \eqn{h} is \eqn{y_h - y_{h-L}} for \eqn{h \ge L - 1}{h >= L - 1} and
#' \eqn{y_h + S -
#' y_{h-L+T}}{y_h + S - y_{h-L+T}} for \eqn{h < L - 1}, so for a fixed
#' \eqn{S} the constraints, with \eqn{y_t - y_{t-1} \ge 0}{y_t - y_t-1 >= 0},
#' \eqn{y_j -
#' y_{j-1} \le 0}{y_j - y_j-1 <= 0} for \eqn{j \notin J}{j not in J} and
#' \eqn{y_{T-1} - y_{-1} = S}, are
#' all of the form \eqn{y_a - y_b \ge w}{y_a - y_b >= w}: a system of
#' difference constraints, feasible exactly when its constraint graph has
#' no negative cycle, and then the shortest-path distances from a source
#' joined to every node by 0 are a solution, whole numbers because the
#' bounds are (Bellman-Ford, at most \eqn{T + 1} rounds of relaxation; the
#' distances are unique, so the solution returned does not depend on the
#' order of relaxation). Feasibility is monotone in \eqn{S} (one more shift
#' at an allowed start keeps every hour covered), so the least \eqn{S} is
#' found by bisection between \eqn{\max(\max_h d_h, \lceil \sum_h d_h / L
#' \rceil)}{max(max d, ceiling(sum d / L))} and \eqn{\sum_h d_h}{sum d},
#' which is always feasible when every hour with demand can be covered.
#' This is the circular-ones structure that Bartholdi, Orlin and Ratliff
#' (1980) solve by a sequence of such problems. Work: \eqn{O(T^2 \log
#' \sum d)}{O(T^2 log(sum d))}.
#'
#' @section Assumptions and scope:
#' One shift length at a time and shifts that are worked every day of the
#' cycle. Days off, several lengths at once, breaks and the officers who
#' rotate through the shifts (the two-dimensional rostering problem) are
#' not solved here: [rotcov()] gives the cover a rotation produces, and
#' [srfac()] the officers to assign per shift on duty (`srf` multiplies
#' the result). Among several optimal start patterns one is returned.
#'
#' Errors: `dem` not numeric, not finite or below 0, or empty; `len` not a
#' whole number from 1 to the cycle; `start` not hours of the cycle (whole
#' numbers from 0 to \eqn{T - 1}) or a logical vector of length \eqn{T};
#' an hour with demand that no allowed start covers (named); `srf` not positive.
#'
#' @param dem The staff needed in each hour of the cycle, starting at hour
#'   0: numbers from 0 (24 for a day, 168 for a week).
#' @param len The shift length in hours: one whole number from 1 to the
#'   length of `dem` (default 8).
#' @param start `NULL` (the default: a shift may start at any hour), or the
#'   hours at
#'   which shifts may start (whole numbers from 0), or a logical vector, one
#'   value per hour.
#' @param srf `NULL` (the default: no `ros`), or a shift-relief factor: the
#'   officers to assign are then the total times `srf`.
#' @return A list of class `shmin`: `x`, the shifts starting at each hour
#'   (named by hour from 0); `cov` and `dem`, the cover and the demand (as
#'   rounded up) of each hour; `surp`, the cover above demand; `tot`
#'   (\eqn{S}); `lb`, the lower bound \eqn{\max(\max d, \lceil \sum d / L
#'   \rceil)}{max(max d, ceiling( sum d / L ))}; `len`; with `srf` also `ros`,
#'   \eqn{S} times `srf`.
#' @references
#'   Bartholdi, J. J., Orlin, J. B. and Ratliff, H. D. (1980). Cyclic
#'   scheduling via integer programs with circular ones. *Operations
#'   Research*, 28(5), 1074-1085. \doi{10.1287/opre.28.5.1074}
#' @seealso [erlstf()] and [ptstaf()] for the demand curve, [rotcov()] for
#'   the cover of a rotation, [srfac()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10,
#'        11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
#' s <- shmin(d, len = 8)
#' s$tot
#' s$x[s$x > 0]
#' # starts only at 06:00, 14:00 and 22:00 (three fixed shifts)
#' shmin(d, 8, start = c(6, 14, 22))$x[c("6", "14", "22")]
#' @export
shmin <- function(dem, len = 8, start = NULL, srf = NULL) {
  fn <- "shmin"
  d <- .cknum(dem, "dem", fn, scalar = FALSE, min = 0)
  d <- ceiling(as.vector(d) - 1e-9)
  tt <- length(d)
  len <- .cknum(len, "len", fn, min = 1, max = tt, whole = TRUE)
  ok <- .shstart(start, tt, fn)
  if (!is.null(srf)) srf <- .cknum(srf, "srf", fn, positive = TRUE)
  # an hour h is covered by the starts h - len + 1 .. h (mod T)
  cv <- vapply(0:(tt - 1L), function(h) any(ok[(h - 0:(len - 1L)) %% tt + 1L]),
               NA)
  bad <- which(d > 0 & !cv)
  if (length(bad)) {
    .ckstop(fn, "hour %d has demand but no allowed start covers it",
            bad[1L] - 1L)
  }
  lb <- max(max(d), ceiling(sum(d) / len))
  lo <- lb
  hi <- sum(d)
  y <- .shfeas(d, len, ok, hi)
  while (lo < hi) {
    m <- floor((lo + hi) / 2)
    ym <- .shfeas(d, len, ok, m)
    if (is.null(ym)) {
      lo <- m + 1
    } else {
      hi <- m
      y <- ym
    }
  }
  x <- diff(y)
  names(x) <- 0:(tt - 1L)
  cov <- vapply(0:(tt - 1L), function(h) sum(x[(h - 0:(len - 1L)) %% tt + 1L]),
                0)
  r <- list(x = x, cov = cov, dem = d, surp = cov - d, tot = sum(x),
            lb = lb, len = len)
  if (!is.null(srf)) r$ros <- r$tot * srf
  structure(r, class = "shmin")
}

#' @export
print.shmin <- function(x, ...) {
  cat("shmin: ", format(x[["tot"]]), " shifts of ", x[["len"]],
      " hours cover ", length(x[["dem"]]), " hours (lower bound ",
      format(x[["lb"]]), "); surplus ", format(sum(x[["surp"]])),
      " staff-hours\n", sep = "")
  s <- x[["x"]][x[["x"]] > 0]
  cat("starts (hour: shifts):", paste0(names(s), ": ", s, collapse = ", "),
      "\n")
  if (!is.null(x[["ros"]])) {
    cat("officers to assign:", format(x[["ros"]]), "\n")
  }
  invisible(x)
}

#' The allowed starts as a logical vector of length tt.
#' @noRd
.shstart <- function(start, tt, fn) {
  if (is.null(start)) return(rep(TRUE, tt))
  if (is.logical(start)) {
    if (length(start) != tt || anyNA(start)) {
      .ckstop(fn, paste("`start` as a logical vector must have one value",
                        "per hour, %d, and no missing values"), tt)
    }
    return(start)
  }
  s <- .cknum(start, "start", fn, scalar = FALSE, min = 0, max = tt - 1,
              whole = TRUE)
  ok <- rep(FALSE, tt)
  ok[s + 1] <- TRUE
  ok
}

#' The edges (from, to, weight) of the constraint graph for total S:
#' nodes 1..T+1 stand for y_{-1}..y_{T-1}; a constraint y_a - y_b >= w is
#' the edge a -> b of weight -w (y_b <= y_a - w).
#' @noRd
.shedges <- function(d, len, ok, s) {
  tt <- length(d)
  h <- 0:(tt - 1L)
  a <- h + 2L
  b <- ifelse(h >= len - 1L, h - len + 2L, h - len + tt + 2L)
  w <- ifelse(h >= len - 1L, d, d - s)
  # monotone partial sums, and no shift at a start that is not allowed
  e1 <- cbind(seq_len(tt) + 1L, seq_len(tt), 0)
  j <- which(!ok)
  e2 <- cbind(j, j + 1L, rep(0, length(j)))
  # y_{T-1} - y_{-1} = S
  e3 <- rbind(c(tt + 1L, 1L, -s), c(1L, tt + 1L, s))
  rbind(cbind(a, b, -w), e1, e2, e3)
}

#' A feasible y (y_{-1} = 0 first) for total S, or NULL: Bellman-Ford from
#' a source joined to all nodes by 0, rounds of simultaneous relaxation.
#' @noRd
.shfeas <- function(d, len, ok, s) {
  e <- .shedges(d, len, ok, s)
  nv <- length(d) + 1L
  dist <- rep(0, nv)
  for (k in seq_len(nv + 1L)) {
    cand <- dist[e[, 1L]] + e[, 3L]
    m <- vapply(split(cand, factor(e[, 2L], levels = seq_len(nv))),
                function(v) if (length(v)) min(v) else Inf, 0)
    nd <- pmin(dist, m)
    if (all(nd == dist)) return(dist - dist[1L])
    dist <- nd
  }
  NULL
}
