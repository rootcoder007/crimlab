# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Economic appraisal and priority of safety projects
#'
#' Present value of the benefits of safety projects (collisions avoided
#' valued in money), net present value, benefit-cost ratio,
#' cost-effectiveness, and the priority order given by incremental
#' benefit-cost analysis, as in chapters 7 and 8 of the Highway Safety
#' Manual. Useful for ranking enforcement or engineering projects that
#' compete for one budget.
#'
#' @section Notation and estimator:
#' Projects \eqn{j}, benefit \eqn{B_j} and present cost \eqn{K_j}. With a
#' discount rate \eqn{i} and service life \eqn{y} years, `ben` is a
#' uniform annual benefit converted by (HSM eq. 7-1, 7-2)
#' \deqn{\mathrm{PV}_j = B_j \frac{(1+i)^y - 1}{i(1+i)^y}}{PV = B ((1 + i)^y
#'   - 1) / (i (1 + i)^y)}
#' (\eqn{y B_j} when \eqn{i = 0}); without `i`, `ben` is already a present
#' value. Then \eqn{\mathrm{NPV}_j = \mathrm{PV}_j - K_j}{NPV_j = PV_j - K_j}
#' (eq. 7-3, 8-2),
#' \eqn{\mathrm{BCR}_j = \mathrm{PV}_j / K_j}{BCR_j = PV_j / K_j} (eq. 7-4)
#' and, with the
#' collisions avoided \eqn{\Delta N_j}{Delta N_j} (`red`), the
#' cost-effectiveness
#' \eqn{K_j / \Delta N_j}{K_j / Delta N_j} (eq. 8-1).
#'
#' @section Incremental benefit-cost ranking:
#' The projects with \eqn{\mathrm{BCR} > 1}{BCR > 1} are ordered by cost (ties
#' by
#' their order in the input). Starting from the cheapest, the current
#' choice \eqn{c} is compared with each next project \eqn{h} in turn by
#' \eqn{(\mathrm{PV}_h - \mathrm{PV}_c)/(K_h - K_c)}{(PV_h - PV_c)/(K_h - K_c)}
#' (eq. 8-3): above 1 the
#' dearer project becomes the choice; at equal cost the one with the
#' larger benefit does (HSM section 8.4.3). The last choice gets the
#' highest priority; the procedure is repeated without it until every
#' project is ranked (HSM chapter 8). Projects with \eqn{\mathrm{BCR}
#' \le 1}{BCR <= 1} are not ranked (`NA`). No budget constraint is imposed; for
#' one,
#' choose by integer programming (not done here).
#'
#' @section Assumptions:
#' Benefits are the monetised collisions avoided (expected collisions
#' times a cost per collision by severity, e.g. from [ebsafe()] and a
#' crash modification factor); constant annual benefits over the service
#' life when `i` is given; costs already in present value.
#'
#' Reproduces Highway Safety Manual (2010) section 8.4 sample problem
#' (tables 8-8 to 8-11: net present values and the incremental ranking of
#' nine projects, Intersection 2 first and Intersection 7 last).
#'
#' @param ben Benefit of each project: annual (with `i`) or present value.
#' @param cost Present cost of each project: positive numbers.
#' @param i `NULL` (the default: `ben` is already a present value), or the
#'   discount rate (0.04 for 4 per cent).
#' @param y The service life in years: one positive number, needed with
#'   `i` and not read without it (default `NULL`).
#' @param red `NULL` (the default; `ceff` is then `NA`), or the collisions
#'   each project avoids: positive numbers.
#' @param proj `NULL` (the default: the projects are numbered `"1"`,
#'   `"2"`, ...), or project names.
#' @return A data frame of class `safbc` with one row per project:
#'   `proj`, `pvb`, `cost`, `npv`, `bcr`, `ceff` (`NA` without `red`),
#'   `rnpv` (rank by NPV), `rinc` (incremental benefit-cost rank).
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 7
#'   (economic appraisal, equations 7-1 to 7-4) and chapter 8 (prioritize
#'   projects, equations 8-1 to 8-3, sample problem tables 8-8 to 8-11).
#'   AASHTO, Washington, DC. ISBN 978-1-56051-477-0.
#' @seealso [ebsafe()], [cgba()], [enfal()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' safbc(ben = c(1.8e6, 1.2e6, 2.9e6), cost = c(1e5, 2e5, 2.25e5),
#'       proj = c("a", "b", "c"))
#' safbc(ben = c(20000, 50000), cost = c(1e5, 3e5), i = 0.04, y = 20)
#' @export
safbc <- function(ben, cost, i = NULL, y = NULL, red = NULL, proj = NULL) {
  fn <- "safbc"
  b <- as.vector(.cknum(ben, "ben", fn, scalar = FALSE, min = 0))
  m <- length(b)
  k <- as.vector(.cknum(cost, "cost", fn, scalar = FALSE, positive = TRUE))
  if (length(k) != m) {
    .ckstop(fn, "`cost` must have one value per value of `ben`, %d", m)
  }
  if (!is.null(i)) {
    .cknum(i, "i", fn, min = 0)
    if (is.null(y)) .ckstop(fn, "`y` is needed with `i`")
    .cknum(y, "y", fn, positive = TRUE)
    b <- if (i == 0) b * y else b * ((1 + i)^y - 1) / (i * (1 + i)^y)
  }
  ce <- rep(NA_real_, m)
  if (!is.null(red)) {
    r <- as.vector(.cknum(red, "red", fn, scalar = FALSE, positive = TRUE))
    if (length(r) != m) {
      .ckstop(fn, "`red` must have one value per project, %d", m)
    }
    ce <- k / r
  }
  p <- if (is.null(proj)) {
    as.character(seq_len(m))
  } else {
    if (length(proj) != m) .ckstop(fn, "`proj` must name each project, %d", m)
    as.character(proj)
  }
  npv <- b - k
  bcr <- b / k
  rn <- rank(-npv, ties.method = "first")
  ri <- rep(NA_integer_, m)
  .safbc2(b, k, ce, r, p, npv, bcr, rn, ri)
}

#' @export
plot.safbc <- function(x, ...) {
  .pck(x, "safbc", "cost")
  o <- order(x$cost)
  graphics::plot(x$cost[o], x$pvb[o], type = "b", log = "xy",
                 xlab = "present cost", ylab = "present value of benefits",
                 pch = ifelse(is.na(x$rinc[o]), 1, 16), ...)
  graphics::abline(0, 1, lty = 2, untf = TRUE)
  graphics::text(x$cost[o], x$pvb[o], x$proj[o], pos = 4, cex = 0.8)
  invisible(x)
}

#' safbc() from here on, split off to keep it short.
#' @noRd
.safbc2 <- function(b, k, ce, r, p, npv, bcr, rn, ri) {
  left <- which(bcr > 1)
  left <- left[order(k[left], left)]
  r <- 1L
  while (length(left)) {
    cur <- left[1L]
    for (h in left[-1L]) {
      dc <- k[h] - k[cur]
      if (dc == 0) {
        if (b[h] > b[cur]) cur <- h
      } else if ((b[h] - b[cur]) / dc > 1) {
        cur <- h
      }
    }
    ri[cur] <- r
    r <- r + 1L
    left <- setdiff(left, cur)
  }
  structure(data.frame(proj = p, pvb = b, cost = k, npv = npv, bcr = bcr,
                       ceff = ce, rnpv = rn, rinc = ri,
                       stringsAsFactors = FALSE),
            class = c("safbc", "data.frame"))
}
