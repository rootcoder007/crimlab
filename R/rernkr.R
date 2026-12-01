#' A release rule that reranks everyone, with imputation and a bound
#'
#' A rule that releases by predicted risk alone releases some cases the
#' decision-makers detained, whose outcomes were never seen. `rernkr()`
#' scores such a rule as Kleinberg et al. (2018, IV.C, Table IV) do: the
#' outcomes of released cases are used as seen; a detained case the rule
#' releases gets its imputed risk up to the release rate of the most
#' lenient decision-makers in its bin of imputed risk, and \eqn{\min(1,
#' \alpha v)}{min(1, alpha v)} beyond it, for a grid of \eqn{\alpha}{alpha}
#' from 1 (selection on observables) to `Inf` (every such case fails).
#' The rule releases the cases of lowest `risk` up to the decision-makers'
#' release rate (its outcome rate is reported) and up to their outcome rate
#' (its release rate is reported), or is given as `rule`.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with weights \eqn{w_i \ge 0}{w_i
#' >= 0},
#' \eqn{W = \sum_i w_i}{W = sum_i w_i}, the decision \eqn{r_i} (1 for
#' released, `rel`), the outcome \eqn{y_i \in \{0, 1\}}{y_i = 0 or 1}
#' seen when \eqn{r_i = 1}, the rule's score \eqn{m_i} (`risk`; the rule
#' releases the lowest first) and an imputed risk \eqn{v_i \in [0,
#' 1]}{v_i in [0, 1]} (`imp`), the prediction of \eqn{E[y \mid x, r =
#' 1]}{E[y | x, r = 1]} from a model fitted on other cases (Kleinberg et
#' al. fit it on a separate imputation set; `risk` itself is used when
#' `imp` is `NULL`, which they report gives similar results). The
#' decision-makers release \eqn{R_j = W^{-1} \sum_i w_i r_i}{R_j = sum_i
#' w_i r_i / W} with outcome rate per case heard \eqn{C_j = W^{-1} \sum_i
#' w_i r_i y_i}{C_j = sum_i w_i r_i y_i / W}. The estimand is the outcome
#' rate per case heard that the rule would produce on these cases,
#' \eqn{W^{-1} \sum_{i \in M} w_i y_i(1)}{sum over M of w_i y_i(1) / W},
#' with \eqn{M} its released set.
#'
#' @section Estimator:
#' Cut the cases into `bins` bins of equal weight of \eqn{v} (bin \eqn{b}
#' holding weight \eqn{N_b}, of which \eqn{Q_b} released), let
#' \eqn{\rho_b}{rho_b} be the most lenient release rate in the bin (`rmax`:
#' given per bin, or the weighted release rate of the reference leniency
#' group (`len`, or groups formed from `dm` as in [cntrct()]) in the bin,
#' or, with neither, \eqn{Q_b / N_b}), and give each bin the budget
#' \eqn{B_b = \max(0, \rho_b N_b - Q_b)}{B_b = max(0, rho_b N_b - Q_b)}
#' of detained weight that may be proxied by \eqn{v}. The rule's detained
#' cases are taken in ascending order of \eqn{(m_i, v_i)}{(m_i, v_i)}; a
#' case receives the budget left in its bin, \eqn{t_i = \min(w_i,
#' \max(0, B_b - D_i))}{t_i = min(w_i, max(0, B_b - D_i))} with
#' \eqn{D_i} the detained weight of the bin taken before it, and
#' contributes
#' \deqn{c_i = \begin{cases} w_i y_i & r_i = 1, \\ t_i v_i + (w_i - t_i)
#'   \min(1, \alpha v_i) & r_i = 0, \end{cases}}{c_i = w_i y_i if r_i = 1,
#'   t_i v_i + (w_i - t_i) min(1, alpha v_i) if r_i = 0,}
#' with \eqn{\min(1, \infty \cdot v) = 1}{min(1, Inf v) = 1} for every
#' \eqn{v}, the worst case. The rule's outcome rate is
#' \eqn{C(M) = W^{-1} \sum_{i \in M} c_i}{C(M) = sum over M of c_i / W}.
#' Releasing by \eqn{m} from the lowest, cases with equal \eqn{m} form a
#' block released in equal proportion, so \eqn{C} as a function of the
#' release rate \eqn{s} is piecewise linear with knots at the block ends;
#' `crel` \eqn{= C(R_j)}, `unobs` the detained weight released at
#' \eqn{R_j} over \eqn{W}, and `rcrime` \eqn{= \max\{s : C(s) \le
#' C_j\}}{= max(s : C(s) <= C_j)}, the most the rule can release at the
#' decision-makers' outcome rate. With `rule`, \eqn{M} is that set:
#' `rrule` \eqn{= W^{-1} \sum_{i \in M} w_i}{= sum over M of w_i / W},
#' `crule` \eqn{= C(M)}.
#'
#' With `rmax = NULL` and no groups, \eqn{\alpha = \infty}{alpha = Inf}
#' gives the upper end of the assumption-free interval of [sellab()],
#' per case heard: `crule` equals `sellab(y, rel, rule)["upper"]` times
#' `rrule`.
#'
#' @section Variance and intervals:
#' The paper gives none. With `nboot` above 0 (an addition, not in the
#' paper) the decision-makers (`dm`) are resampled within cells as in
#' [cntrct()], bins, budgets and the rule recomputed, and `lo` and `hi`
#' are percentile limits of `crel` (or `crule`); `rlo` and `rhi` of
#' `rcrime`. The imputation model is held fixed: its own error is not counted.
#'
#' @section Algorithm:
#' One sort by \eqn{(m, v)}, \eqn{O(n \log n)}{O(n log n)} per outcome,
#' subset and replicate; the budgets are cumulative sums within bins.
#'
#' @section Assumptions:
#' At \eqn{\alpha = 1}{alpha = 1} the imputation assumes that within a
#' bin the detained cases a rule releases fail at the rate of comparable
#' released ones (selection on observables, up to the lenient rate). The
#' budget \eqn{\rho_b}{rho_b} rests on the leniency groups hearing
#' comparable cases, the evidence for which Kleinberg et al. take from
#' the calibration of a model trained on the most lenient group's
#' released within the stricter groups. Larger \eqn{\alpha}{alpha} lets
#' the unseen fail more often; nothing in the data bounds them below 1.
#' The outcome of a detained case is 0.
#'
#' @section Edge cases and conventions:
#' The result does not depend on the order of the rows. A rule that
#' releases no detained case is scored exactly (every \eqn{\alpha}{alpha}
#' gives the same). `alpha` below 1 is refused. Missing values are
#' refused unless `narm = TRUE` (`y` is read only for released cases).
#' With `by` (decision-maker, say) the computation is repeated on each
#' subset: its own \eqn{R_j}, \eqn{C_j}, bins and budgets.
#'
#' @section Relation to other functions:
#' [cntrct()] compares without imputation by only detaining more of the
#' lenient group's released; [sellab()] gives the assumption-free
#' interval; [jdgdm()] decomposes the gap between decision-makers and
#' the rule with this evaluation.
#'
#' @param y The outcome: 0 or 1, one per case, or several outcomes as
#'   named columns (a matrix or data frame); read only where `rel` is
#'   `TRUE`.
#' @param risk The rule's score: numbers, one per case; the lowest is
#'   released first.
#' @param imp `NULL` (`risk`), or the imputed risk of each case: numbers
#'   from 0 to 1, one column per outcome.
#' @param rule `NULL`, or the rule's release set: `TRUE`/`FALSE` per case.
#' @param alpha The bound's factors: numbers from 1, `Inf` allowed.
#'   Default `c(1, 1.25, 1.5, 2, 3, Inf)`.
#' @param rmax `NULL`, or the most lenient release rate in each bin:
#'   `bins` numbers from 0 to 1.
#' @param bins The bins of imputed risk: a whole number from 1. Default 100.
#' @param by `NULL`, or labels: the evaluation is repeated on each subset.
#' @inheritParams cntrct
#' @return A list of class `rernkr`: `tab`, a data frame with a row per
#'   subset, outcome and \eqn{\alpha}{alpha} (`by` with `by`, `y`,
#'   `alpha`, `rj` \eqn{R_j}, `cj` \eqn{C_j}; without `rule` `crel`,
#'   `unobs`, `rcrime`; with `rule` `rrule`, `crule`, `unobs`; with
#'   `nboot` `lo`, `hi`, and without `rule` `rlo`, `rhi`); `n`, `ndrop`,
#'   `nboot`, `level`, `seed`.
#' @references Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#' @seealso [cntrct()], [sellab()], [jdgdm()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' n <- 2000
#' risk <- runif(n)
#' rel <- runif(n) < 1 - 0.6 * risk
#' y <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
#' rernkr(y, rel, risk, imp = risk / 2, alpha = c(1, 2, Inf))$tab
#' @export
rernkr <- function(y, rel, risk, imp = NULL, rule = NULL,
                   alpha = c(1, 1.25, 1.5, 2, 3, Inf), rmax = NULL,
                   bins = 100, len = NULL, dm = NULL, strata = NULL, q = 5,
                   minj = NULL, by = NULL, w = NULL, nboot = 0, seed = NULL,
                   level = 0.95, narm = FALSE) {
  fn <- "rernkr"
  n <- length(rel)
  ex <- list(imp = .j2imp(if (is.null(imp)) risk else imp, y, fn, n),
             rule = if (!is.null(rule)) .j2b(rule, "rule", fn, n),
             by = if (!is.null(by)) .j2l(by, "by", fn, n))
  z <- .j2in(fn, y, rel, risk, "risk", len, dm, strata, w, narm, q, minj, ex)
  d <- z[["d"]]
  if (ncol(d[["ex"]][["imp"]]) != ncol(d[["y"]])) {
    .ckstop(fn, "`imp` must have one column per outcome of `y`")
  }
  a <- .j2alpha(alpha, fn)
  bins <- .cknum(bins, "bins", fn, min = 1, max = 1e6, whole = TRUE)
  if (!is.null(rmax)) {
    rmax <- .cknum(rmax, "rmax", fn, scalar = FALSE, min = 0, max = 1)
    if (length(rmax) != bins) .ckstop(fn, "`rmax` must give one rate per bin")
  }
  nboot <- .cknum(nboot, "nboot", fn, min = 0, max = 1e6, whole = TRUE)
  .eblev(level, fn)
  if (nboot > 0) seed <- .j2seed(seed, fn)
  g <- z[["g"]]
  rg <- if (!is.null(g)) {
    r0 <- .j2ref(NULL, g, d[["rel"]], d[["w"]], fn)
    !is.na(g[["code"]]) & g[["code"]] == r0
  }
  tab <- .j2rrall(d, d[["w"]], a, bins, rmax, rg)
  bw <- .j2bw(d, nboot, seed, fn)
  if (!is.null(bw)) {
    tab <- .j2rrci(d, bw, a, bins, rmax, rg, tab, level)
  }
  structure(list(tab = tab, n = length(d[["w"]]), ndrop = z[["ndrop"]],
                 nboot = nboot, level = level,
                 seed = if (nboot > 0) seed),
            class = "rernkr")
}

#' @export
print.rernkr <- function(x, ...) {
  cat("rernkr:", x[["n"]], "cases\n")
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}

#' The imputed risks as an n by K matrix from 0 to 1 (missing allowed).
#' @noRd
.j2imp <- function(imp, y, fn, n) {
  if (is.data.frame(imp)) imp <- as.matrix(imp)
  if (is.null(dim(imp))) imp <- matrix(imp, ncol = 1L)
  ok <- (is.numeric(imp) || all(is.na(imp))) && length(dim(imp)) == 2L &&
    nrow(imp) == n
  if (!ok || any(imp < 0 | imp > 1, na.rm = TRUE)) {
    .ckstop(fn, "`imp` must be numbers from 0 to 1, one row per case, %d", n)
  }
  matrix(as.numeric(imp), n)
}

#' alpha checked: numbers from 1, Inf allowed.
#' @noRd
.j2alpha <- function(alpha, fn) {
  ok <- is.numeric(alpha) && length(alpha) >= 1L && !anyNA(alpha) &&
    all(alpha >= 1)
  if (!ok) .ckstop(fn, "`alpha` must be numbers from 1 (`Inf` allowed)")
  as.numeric(alpha)
}

#' Sums of x over bins 1..nb (0 for an empty bin).
#' @noRd
.j2bsum <- function(x, b, nb) {
  rowsum(c(x, numeric(nb)), c(b, seq_len(nb)))[, 1L]
}

#' The bins of v and the budget of each: max(0, rho_b N_b - Q_b).
#' @noRd
.j2bud <- function(w, rel, v, bins, rmax, rg) {
  b <- .j2bins(v, w, bins)
  nb <- .j2bsum(w, b, bins)
  qb <- .j2bsum(w * rel, b, bins)
  cap <- if (!is.null(rmax)) {
    rmax * nb
  } else if (!is.null(rg)) {
    r <- .j2bsum(w * rel * rg, b, bins) / .j2bsum(w * rg, b, bins)
    ifelse(is.finite(r), r * nb, qb)
  } else {
    qb
  }
  list(b = b, bud = pmax(0, cap - qb))
}

#' The contribution c_i of each case (0 outside e) at factor a, the
#' detained of e taking their bin's budget in ascending order of (sc, v).
#' @noRd
.j2con <- function(w, rel, y, v, sc, a, bb, e) {
  o <- order(sc, v)
  det <- !rel & e
  wd <- ifelse(det, w, 0)[o]
  bo <- bb[["b"]][o]
  cw <- stats::ave(wd, bo, FUN = cumsum)
  tk <- pmin(wd, pmax(0, bb[["bud"]][bo] - (cw - wd)))
  hi <- if (is.infinite(a)) rep(1, length(o)) else pmin(1, a * v[o])
  con <- ifelse(rel[o], w[o] * y[o], tk * v[o] + (wd - tk) * hi)
  con[!e[o]] <- 0
  out <- numeric(length(o))
  out[o] <- con
  out
}

#' The knots of the rule that releases by sc from the lowest: release
#' rate s, outcome rate cr and unseen share un, per case heard.
#' @noRd
.j2rcv <- function(w, rel, sc, con) {
  u <- sort(unique(sc))
  k <- match(sc, u)
  tw <- sum(w)
  cs <- function(x) cumsum(c(0, rowsum(x, k)[, 1L])) / tw
  list(s = cs(w), cr = cs(con), un = cs(w * !rel))
}

#' One evaluation (one subset, one outcome, all alpha): a data frame.
#' @noRd
.j2rr1 <- function(w, rel, y, v, sc, a, bins, rmax, rg, rule) {
  tw <- sum(w)
  rj <- sum(w * rel) / tw
  cj <- sum(w * rel * y) / tw
  bb <- .j2bud(w, rel, v, bins, rmax, rg)
  e <- if (is.null(rule)) rep(TRUE, length(w)) else rule
  rows <- lapply(a, function(al) {
    con <- .j2con(w, rel, y, v, sc, al, bb, e)
    if (!is.null(rule)) {
      return(data.frame(alpha = al, rj = rj, cj = cj,
                        rrule = sum(w[rule]) / tw, crule = sum(con) / tw,
                        unobs = sum(w[rule & !rel]) / tw))
    }
    k <- .j2rcv(w, rel, sc, con)
    data.frame(alpha = al, rj = rj, cj = cj, crel = .j2at(k$s, k$cr, rj),
               unobs = .j2at(k$s, k$un, rj), rcrime = .j2last(k$s, k$cr, cj))
  })
  do.call(rbind, rows)
}

#' Every subset and outcome at the weights w.
#' @noRd
.j2rrall <- function(d, w, a, bins, rmax, rg) {
  by <- d[["ex"]][["by"]]
  ys <- colnames(d[["y"]])
  sets <- if (is.null(by)) list(all = seq_along(w)) else
    split(seq_along(w), factor(by, sort(unique(by), method = "radix")))
  out <- list()
  for (nm in names(sets)) {
    i <- sets[[nm]]
    rl <- if (!is.null(d[["ex"]][["rule"]])) d[["ex"]][["rule"]][i]
    for (k in seq_along(ys)) {
      if (sum(w[i]) > 0) {
        r <- .j2rr1(w[i], d[["rel"]][i], d[["y"]][i, k],
                    d[["ex"]][["imp"]][i, k], d[["s"]][i], a, bins, rmax,
                    if (!is.null(rg)) rg[i], rl)
      } else {
        # note: a subset of no weight (a replicate that drew none of it)
        r <- .j2rr1(1, TRUE, 0, 0, 0, a, 1, NULL, NULL,
                    if (!is.null(rl)) TRUE)
        r[, -1L] <- NA_real_
      }
      r <- cbind(y = ys[[k]], r)
      if (!is.null(by)) r <- cbind(by = nm, r)
      out[[length(out) + 1L]] <- r
    }
  }
  r <- do.call(rbind, out)
  rownames(r) <- NULL
  r
}

#' The percentile limits of the bootstrap replicates added to tab.
#' @noRd
.j2rrci <- function(d, bw, a, bins, rmax, rg, tab, level) {
  st <- if ("crel" %in% names(tab)) c("crel", "rcrime") else "crule"
  b <- vapply(seq_len(ncol(bw)), function(r) {
    v <- .j2rrall(d, bw[, r], a, bins, rmax, rg)
    as.numeric(as.matrix(v[, st, drop = FALSE]))
  }, numeric(nrow(tab) * length(st)))
  ci <- .j2ci(matrix(b, ncol = ncol(bw)), level)
  m <- nrow(tab)
  tab[["lo"]] <- ci[seq_len(m), 1L]
  tab[["hi"]] <- ci[seq_len(m), 2L]
  if (length(st) == 2L) {
    tab[["rlo"]] <- ci[m + seq_len(m), 1L]
    tab[["rhi"]] <- ci[m + seq_len(m), 2L]
  }
  tab
}
