#' The predicted decision-maker and a decomposition of the gap
#'
#' A model of the decisions themselves, \eqn{\hat J(x)}{J(x)}: the
#' predicted probability of release from the characteristics, fitted to
#' the decisions only (never the outcomes), averages away the
#' decision-makers' inconsistency. `jdgdm()` compares four release rules
#' at the decision-makers' release rate, each scored by [rernkr()]'s
#' imputation: the decision-makers themselves, the predicted
#' decision-maker (release the highest \eqn{\hat J}{J}), the predicted
#' decision-maker's groups of cases ranked by mean predicted risk, and
#' the rule that ranks by predicted risk; and splits the gap between the
#' first and the last into three shares (Kleinberg et al. 2018, VI.C.3).
#'
#' @section Setting and notation:
#' Cases \eqn{i} with weights \eqn{w_i}, \eqn{W = \sum_i w_i}{W = sum_i
#' w_i}, decisions \eqn{r_i}, outcomes \eqn{y_i} (seen when \eqn{r_i =
#' 1}), predicted risk \eqn{m_i} (`risk`), imputed risk \eqn{v_i}
#' (`imp`) and \eqn{\hat J_i}{J_i} (`jhat`), all three from models
#' fitted on other cases (cross-fitted, say). The decision-makers'
#' release rate is \eqn{R_j}. For a score \eqn{u}, \eqn{C[u]} is the
#' outcome rate per case heard of the rule that releases by \eqn{u} from
#' the lowest up to \eqn{R_j}, scored as in [rernkr()] at the factor
#' `alpha` (1: selection on observables).
#'
#' @section Estimator:
#' \deqn{\begin{aligned} C_j &= W^{-1} \textstyle\sum_i w_i r_i y_i, &
#'   C_J &= C[-\hat J], \\ C_G &= C[\bar m_{k(i)}], & C_d &= C[m],
#'   \end{aligned}}{C_j = sum_i w_i r_i y_i / W, C_J = C[-J], C_G =
#'   C[mbar_k(i)], C_d = C[m],}
#' where \eqn{k(i)} is the cell of case \eqn{i} among `cells` bins of
#' equal weight of \eqn{\hat J}{J} and \eqn{\bar m_k}{mbar_k} the
#' weighted mean of \eqn{m} in cell \eqn{k} (Kleinberg et al.'s
#' \eqn{E[m(x) \mid \hat J(x)]}{E[m(x) | J(x)]}): \eqn{C_G} keeps the
#' predicted decision-maker's grouping of cases and orders the groups by
#' risk. The shares are
#' \deqn{\mathrm{incon} = \frac{C_j - C_J}{C_j - C_d}, \quad
#'   \mathrm{order} = \frac{C_J - C_G}{C_j - C_d}, \quad \mathrm{struct} =
#'   \frac{C_G - C_d}{C_j - C_d},}{incon = (C_j - C_J) / (C_j - C_d),
#'   order = (C_J - C_G) / (C_j - C_d), struct = (C_G - C_d) / (C_j -
#'   C_d),}
#' which sum to 1: the part of the gap removed by acting consistently,
#' the further part removed by ordering the decision-makers' own groups
#' by risk, and the rest, which needs a different grouping of cases.
#' Kleinberg et al. report 25.9%, 10.5% and 63.6%. `spread` gives, in
#' `nq` bins of equal weight of \eqn{m}, the weighted mean and standard
#' deviation \eqn{\sqrt{\sum w (\hat J - \bar J)^2 / \sum w}}{sqrt(sum w
#' (J - Jbar)^2 / sum w)} of \eqn{\hat J}{J} (their Figure A.7).
#'
#' @section Variance:
#' None is computed; [rernkr()] gives intervals for each \eqn{C} by
#' resampling decision-makers. A share is a ratio of differences and is
#' unstable when \eqn{C_j - C_d} is small.
#'
#' @section Algorithm:
#' Four sorts and the imputation of [rernkr()], \eqn{O(n \log n)}{O(n
#' log n)}.
#'
#' @section Assumptions:
#' Those of [rernkr()]; and \eqn{\hat J}{J} only approximates the
#' decision-makers' rule, so the decomposition is approximate (as the
#' paper says). The shares are descriptive, not causal.
#'
#' @section Edge cases and conventions:
#' Ties in a score are released as a block, in equal proportion. With
#' \eqn{C_j = C_d} the shares are `NaN`. Missing values are refused unless
#' `narm = TRUE`.
#'
#' @param y The outcome: 0 or 1, one per case; read where `rel` is
#'   `TRUE`.
#' @param jhat The predicted probability of release: numbers, one per
#'   case.
#' @param imp `NULL` (`risk`), or the imputed risk: numbers from 0 to 1.
#' @param cells The cells of `jhat`: a whole number from 1. Default `100`.
#' @param alpha The bound's factor of [rernkr()]: one number from 1.
#'   Default `1`.
#' @param nq The bins of risk of `spread`: a whole number from 1. Default `5`.
#' @inheritParams rernkr
#' @return A list of class `jdgdm`: `c`, a named vector (`cj`, `cJ`, `cG`,
#'   `cd`); `share` (`incon`, `order`, `struct`); `spread`, a data frame
#'   (`bin`, `n`, `risk` the mean risk, `mean`, `sd`); `rj`, `alpha`, `n`,
#'   `ndrop`.
#' @references Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#' @seealso [rernkr()], [cntrct()], [suplrn()] to fit the two models.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' n <- 2000
#' x <- runif(n)
#' noise <- rnorm(n)
#' jhat <- plogis(2 - 3 * x)
#' rel <- runif(n) < plogis(2 - 3 * x + noise)
#' y <- ifelse(rel, rbinom(n, 1, x / 2), NA)
#' jdgdm(y, rel, x / 2, jhat)
#' @export
jdgdm <- function(y, rel, risk, jhat, imp = NULL, cells = 100, alpha = 1,
                  rmax = NULL, bins = 100, len = NULL, dm = NULL,
                  strata = NULL, q = 5, minj = NULL, nq = 5, w = NULL,
                  narm = FALSE) {
  fn <- "jdgdm"
  n <- length(rel)
  ex <- list(jhat = .j2v(jhat, "jhat", fn, n),
             imp = .j2imp(if (is.null(imp)) risk else imp, y, fn, n))
  z <- .j2in(fn, y, rel, risk, "risk", len, dm, strata, w, narm, q, minj, ex)
  d <- z[["d"]]
  if (ncol(d[["y"]]) != 1L || ncol(d[["ex"]][["imp"]]) != 1L) {
    .ckstop(fn, "`y` and `imp` must be one outcome")
  }
  alpha <- .cknum(alpha, "alpha", fn, min = 1)
  cells <- .cknum(cells, "cells", fn, min = 1, max = 1e6, whole = TRUE)
  bins <- .cknum(bins, "bins", fn, min = 1, max = 1e6, whole = TRUE)
  nq <- .cknum(nq, "nq", fn, min = 1, max = 1e6, whole = TRUE)
  if (!is.null(rmax)) {
    rmax <- .cknum(rmax, "rmax", fn, scalar = FALSE, min = 0, max = 1)
    if (length(rmax) != bins) .ckstop(fn, "`rmax` must give one rate per bin")
  }
  g <- z[["g"]]
  rg <- if (!is.null(g)) {
    r0 <- .j2ref(NULL, g, d[["rel"]], d[["w"]], fn)
    !is.na(g[["code"]]) & g[["code"]] == r0
  }
  w <- d[["w"]]
  jh <- d[["ex"]][["jhat"]]
  m <- d[["s"]]
  cv <- .j2dmc(d, w, d[["ex"]][["imp"]][, 1L], jh, m, cells, alpha, bins,
               rmax, rg)
  structure(list(c = cv[["c"]], share = .j2dmsh(cv[["c"]]),
                 spread = .j2spr(w, m, jh, nq), rj = cv[["rj"]],
                 alpha = alpha, n = length(w), ndrop = z[["ndrop"]]),
            class = "jdgdm")
}

#' @export
print.jdgdm <- function(x, ...) {
  cat(sprintf("jdgdm: at release rate %.4g, alpha %g\n", x[["rj"]],
              x[["alpha"]]))
  print(x[["c"]])
  print(x[["share"]])
  invisible(x)
}

#' The four outcome rates of jdgdm().
#' @noRd
.j2dmc <- function(d, w, v, jh, m, cells, alpha, bins, rmax, rg) {
  rel <- d[["rel"]]
  y <- d[["y"]][, 1L]
  tw <- sum(w)
  rj <- sum(w * rel) / tw
  bb <- .j2bud(w, rel, v, bins, rmax, rg)
  at <- function(sc) {
    con <- .j2con(w, rel, y, v, sc, alpha, bb, rep(TRUE, length(w)))
    k <- .j2rcv(w, rel, sc, con)
    .j2at(k$s, k$cr, rj)
  }
  ck <- .j2bins(jh, w, cells)
  cm <- rowsum(w * m, ck)[, 1L] / rowsum(w, ck)[, 1L]
  cm <- cm[match(ck, as.integer(names(cm)))]
  list(c = c(cj = sum(w * rel * y) / tw, cJ = at(-jh), cG = at(cm),
             cd = at(m)), rj = rj)
}

#' The three shares of the gap from the four rates.
#' @noRd
.j2dmsh <- function(cv) {
  gap <- cv[["cj"]] - cv[["cd"]]
  c(incon = (cv[["cj"]] - cv[["cJ"]]) / gap,
    order = (cv[["cJ"]] - cv[["cG"]]) / gap,
    struct = (cv[["cG"]] - cv[["cd"]]) / gap)
}

#' Weighted mean and standard deviation of jh in nq bins of m.
#' @noRd
.j2spr <- function(w, m, jh, nq) {
  b <- .j2bins(m, w, nq)
  sw <- rowsum(w, b)[, 1L]
  mj <- rowsum(w * jh, b)[, 1L] / sw
  kk <- as.integer(names(sw))
  dv <- rowsum(w * (jh - mj[match(b, kk)])^2, b)[, 1L] / sw
  data.frame(bin = kk, n = sw, risk = rowsum(w * m, b)[, 1L] / sw,
             mean = mj, sd = sqrt(dv), row.names = NULL)
}
