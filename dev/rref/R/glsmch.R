#' Glass elemental comparison: match intervals, t intervals, Hotelling's T2
#' and simulated match rates
#'
#' Compares the elemental concentrations of a recovered glass fragment with
#' replicate measurements of a known source by the ASTM "mean plus or minus
#' n SD" match interval (E2330, E2927, E2926), by per-element two-sample t
#' intervals, or by Hotelling's two-sample \eqn{T^2}{T^2} test; and, from a
#' covariance matrix of the log concentrations, simulates the rate at which
#' the chosen criterion declares a match when the true means differ by
#' \eqn{\delta}{delta} on the log scale (Pan, Chen and Kafadar 2020, sec.
#' 18.3-18.4; Pan and Kafadar 2018).
#'
#' @section Setting and notation:
#' \eqn{p}{p} elements (columns). The known source gives \eqn{m}{m}
#' replicate vectors \eqn{x_1, \dots, x_m}{x_1, ..., x_m} (rows of `k`), the
#' recovered fragment \eqn{n}{n} replicates \eqn{y_1, \dots, y_n}{y_1, ...,
#' y_n} (rows of `r`) or only its mean vector. With `log = TRUE` every
#' concentration is replaced by its natural logarithm first. For element
#' \eqn{j}{j}: \eqn{\bar x_j}{xbar_j}, \eqn{s_j}{s_j} the mean and the
#' standard deviation (divisor \eqn{m - 1}{m - 1}) of the known replicates,
#' \eqn{\bar y_j}{ybar_j} the recovered mean. The estimand of the tests is
#' \eqn{\mu_X - \mu_Y}{mu_X - mu_Y}, the difference of the mean
#' concentration vectors; equal means do not establish a common source.
#'
#' @section ASTM match interval (mthd = "astm"):
#' \deqn{s_j^* = \max(c\,\bar x_j, s_j) \text{ (raw) or } \max(c, s_j)
#' \text{ (log)}, \quad L_j = \bar x_j - k s_j^*, \quad U_j = \bar x_j + k
#' s_j^*,}{s*_j = max(c xbar_j, s_j) (raw) or max(c, s_j) (log), L_j = xbar_j
#' - k s*_j, U_j = xbar_j + k s*_j,}
#' with \eqn{k}{k} = `nsd` (4 for E2330 and E2927, 3 for E2926) and
#' \eqn{c}{c} = `rsd` (0.03: the "minimum SD"; on the log scale a relative
#' SD of 3 percent is an absolute 0.03, as in Pan and Kafadar's step 3).
#' The fragments are "indistinguishable" (`match = TRUE`) when \eqn{L_j \le
#' \bar y_j \le U_j}{L_j <= ybar_j <= U_j} for every \eqn{j}{j}. The
#' interval uses the SD, not a standard error, and ignores the recovered
#' fragment's own variation and the correlation between elements; it has
#' no stated error rate.
#'
#' @section t intervals (mthd = "t"):
#' For each element the pooled two-sample interval for \eqn{\mu_{Xj} -
#' \mu_{Yj}}{mu_Xj - mu_Yj},
#' \deqn{\bar x_j - \bar y_j \pm t_{m + n - 2, (1 + \gamma)/2}\, s_{pj}
#' \sqrt{1/m + 1/n}, \quad s_{pj}^2 = \frac{(m - 1) s_{xj}^2 + (n - 1)
#' s_{yj}^2}{m + n - 2},}{xbar_j - ybar_j +/- qt((1 + level) / 2, m + n - 2)
#' s_pj sqrt(1 / m + 1 / n), s_pj^2 = ((m - 1) s_xj^2 + (n - 1) s_yj^2) / (m
#' + n - 2),}
#' \eqn{\gamma}{level} = `level` (the handbook compares 0.95, 0.998 and
#' 0.999); `match` when every interval holds 0. The handbook shows these
#' intervals (Fig. 18.9) without printing their formula; the pooled form
#' above is the textbook one and is this function's choice. No
#' multiplicity adjustment is made.
#'
#' @section Hotelling's T2 (mthd = "t2"):
#' With \eqn{S_p}{S_p} the pooled covariance matrix (divisor \eqn{m + n -
#' 2}{m + n - 2}) and \eqn{d = \bar x - \bar y}{d = xbar - ybar},
#' \deqn{T^2 = \frac{m n}{m + n} d^\top S_p^{-1} d, \quad F = \frac{m + n -
#' p - 1}{(m + n - 2) p} T^2 \sim F_{p, m + n - p - 1}}{T^2 = (m n / (m + n))
#' d' S_p^{-1} d, F = (m + n - p - 1) / ((m + n - 2) p) T^2 ~ F(p, m + n - p
#' - 1)}
#' under \eqn{H_0: \mu_X = \mu_Y}{H0: mu_X = mu_Y}, exactly for normal
#' replicates with a common covariance (Hotelling 1931); `p` is the upper
#' tail. `match` when \eqn{p > 1 - \gamma}{p > 1 - level}. Needs \eqn{m + n
#' - 2 \ge p}{m + n - 2 >= p} and \eqn{S_p}{S_p} of full rank; the
#' handbook's point is that casework rarely has them.
#'
#' @section Simulated match rates (sim):
#' `sim` gives \eqn{V}{V}, a \eqn{p \times p}{p x p} covariance of the log
#' concentrations of one replicate. For each \eqn{\delta}{delta} and each of
#' `nsim` runs (Pan, Chen and Kafadar 2020, sec. 18.4.1, steps 1-6): (2) when
#' `wdf` is given, \eqn{\hat V_1, \hat V_2}{V1^, V2^} are drawn independently
#' as \eqn{W / \nu}{W / nu}, \eqn{W \sim \mathrm{Wishart}_p(\nu, V)}{W ~
#' Wishart_p(nu, V)}, \eqn{\nu}{nu} = `wdf`, so that their mean is
#' \eqn{V}{V}; otherwise both are \eqn{V}{V}; (3) `nrep` known replicates
#' from \eqn{N_p(0, \hat V_1)}{N_p(0, V1^)}; (5) `nrep` recovered replicates
#' from \eqn{N_p(\delta \mathbf{1}, \hat V_2)}{N_p(delta 1, V2^)}; (4, 6) the
#' criterion `mthd`, on the log scale, decides match or not. The rate is
#' the share of matches; its binomial standard error is
#' \eqn{\sqrt{r(1 - r)/N}}{sqrt(r (1 - r) / N)}. With `tdf` =
#' \eqn{\nu_t}{nu_t} finite, each replicate is multivariate t instead:
#' \eqn{Z \sqrt{\nu_t / C}}{Z sqrt(nu_t / C)}, \eqn{Z \sim N_p(0, \hat V
#' (\nu_t - 2)/\nu_t)}{Z ~ N_p(0, V^ (nu_t - 2) / nu_t)}, \eqn{C \sim
#' \chi^2_{\nu_t}}{C ~ chisq(nu_t)}, so that its covariance is \eqn{\hat
#' V}{V^}. The handbook says only that t-distributed data were used; this
#' scaling (and a shared \eqn{C}{C} across the elements of one replicate)
#' is this function's choice, so rates under t need not equal the
#' published tables. The rate at \eqn{\delta = 0}{delta = 0} is one minus
#' the false exclusion rate; at \eqn{\delta > 0}{delta > 0} it is the false
#' inclusion rate for that difference. A relative difference of
#' \eqn{e^\delta - 1}{exp(delta) - 1} on the raw scale corresponds to
#' \eqn{\delta}{delta}.
#'
#' @section Edge cases and what is not done:
#' Zero SDs are floored by `rsd`; negative lower limits are kept as
#' computed. `t` and `t2` need replicates of the recovered fragment (a
#' matrix `r`); `t2` refuses \eqn{m + n - 2 < p}{m + n - 2 < p} and a
#' singular pooled covariance (naming the reason). Missing values are
#' refused. Estimating \eqn{V}{V} from a database (pooled within-sample
#' covariances) is left to the user. Likelihood ratios for glass are in
#' [tlvc()] and [tlvlr()].
#'
#' @section Algorithm:
#' Closed forms for the three criteria (\eqn{T^2}{T^2} through the
#' Cholesky factor of \eqn{S_p}{S_p}, refused when it fails). The
#' simulation
#' draws, for each \eqn{\delta}{delta} and run, the Wishart matrices (when
#' `wdf` is given, `rWishart`) and the normal or t replicates from R's
#' generator (`rnorm`, `rchisq`),
#' then applies the criterion: \eqn{O(\mathrm{nsim}\, \mathrm{nrep}\,
#' p^2)}{O(nsim nrep p^2)} per \eqn{\delta}{delta}.
#'
#' @section Assumptions:
#' Replicates independent within each source; for the t intervals and
#' \eqn{T^2}{T^2}, normal replicates with a common variance (covariance)
#' in the two sources; the simulated rates assume the given covariance
#' \eqn{V}{V} and a constant shift \eqn{\delta}{delta} on every element.
#'
#' @param k Known-source replicates: a numeric matrix or data frame, one row
#'   per replicate, one column per element (named or not), at least two rows.
#' @param r Recovered fragment: a matrix of replicates with the columns of
#'   `k`, or a vector of its mean concentrations (one per element).
#' @param nsd \eqn{k}{k}, the number of SDs of the match interval: positive.
#'   Default `4`.
#' @param rsd \eqn{c}{c}, the minimum relative SD: at least 0. Default `0.03`.
#' @param mthd `"astm"`, `"t"` or `"t2"`: the criterion. Default `"astm"`.
#' @param level Level of the `"t"` intervals and of the `"t2"` test: one
#'   number strictly between 0 and 1. Default `0.95`.
#' @param log `TRUE` to compare natural logarithms (all concentrations then
#'   positive). Default `FALSE`.
#' @param sim `NULL`, or a list with `v` (the covariance matrix of the log
#'   concentrations, \eqn{p \times p}{p x p}, positive definite) and
#'   optionally `delta` (default `seq(0, 0.3, by = 0.05)`), `nrep` (3),
#'   `nsim` (10000), `wdf` (`NULL`: no Wishart draw), `tdf` (`Inf`: normal;
#'   otherwise above 2) and `seed` (`NULL`: R's generator in its current state).
#' @return A list of class `glsmch` (plot method: the match rates of
#'   `sim` against `delta`, [plot.glsmch()]):
#'   \item{tab}{Data frame by element: `elem`, `mean`, `sd`, `lo`, `hi`,
#'     `r` (recovered mean), `out` (outside the interval). For `"astm"` the
#'     interval is the match interval; for `"t"` and `"t2"` it is the t
#'     interval for the difference of means (`r` then holds the recovered
#'     mean and `mean` the known one).}
#'   \item{match}{`TRUE` when the criterion finds no difference.}
#'   \item{t2}{For `"t2"`: named `stat` (\eqn{T^2}{T^2}), `f`, `df1`, `df2`,
#'     `p`; otherwise `NULL`.}
#'   \item{rate}{With `sim`: data frame `delta`, `rate`, `se`; otherwise
#'     `NULL`.}
#'
#'   Errors: non-numeric or missing values; `r` with other columns than `k`;
#'   fewer than two known replicates; non-positive values with `log = TRUE`;
#'   the `t2` conditions above; `sim$v` not a positive-definite p x p matrix.
#' @references
#'   Pan, K., Chen, J. and Kafadar, K. (2020). Forensic glass evidence. In
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
#'   of Forensic Statistics*, 411-442. Chapman and Hall/CRC, Boca Raton.
#'   Table 18.1 and sections 18.3-18.4. \doi{10.1201/9780367527709-18}
#'
#'   Pan, K. and Kafadar, K. (2018). Statistical modeling and analysis of
#'   trace element concentrations in forensic glass evidence. *Annals of
#'   Applied Statistics*, 12(2), 788-814. \doi{10.1214/18-AOAS1180}
#'
#'   Hotelling, H. (1931). The generalization of Student's ratio. *Annals
#'   of Mathematical Statistics*, 2(3), 360-378.
#'   \doi{10.1214/aoms/1177732979}
#' @seealso [tlvc()], [tlvlr()], [tfrp()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' k <- rbind(c(30500, 2217, 206), c(30110, 2150, 194), c(30580, 2226, 208))
#' colnames(k) <- c("Mg", "Al", "Ti")
#' glsmch(k, c(30400, 2321, 240))
#' v <- diag(0.04^2, 3)
#' glsmch(k, c(30400, 2321, 240), log = TRUE,
#'        sim = list(v = v, delta = c(0, 0.1, 0.2), nsim = 500, seed = 1))
#' @export
glsmch <- function(k, r, nsd = 4, rsd = 0.03, mthd = c("astm", "t", "t2"),
                   level = 0.95, log = FALSE, sim = NULL) {
  fn <- "glsmch"
  mthd <- .ckmarg("mthd", fn)
  nsd <- .cknum(nsd, "nsd", fn, positive = TRUE)
  rsd <- .cknum(rsd, "rsd", fn, min = 0)
  level <- .cknum(level, "level", fn)
  if (level <= 0 || level >= 1) {
    .ckstop(fn, "`level` must be one number strictly between 0 and 1")
  }
  log <- .ckflag(log, "log", fn)
  d <- .gmdat(k, r, mthd, log, fn)
  o <- .gmdec(d$k, d$r, mthd, nsd, rsd, level, log)
  o$tab <- data.frame(elem = d$nm, o$tab, row.names = NULL)
  o["rate"] <- list(if (!is.null(sim)) {
    .gmsim(sim, ncol(d$k), mthd, nsd, rsd, level, fn)
  })
  if (mthd == "t2" && is.null(o$t2)) .ckstop(fn, o$why)
  structure(o[c("tab", "match", "t2", "rate")], class = "glsmch")
}

#' The known and recovered data of glsmch() as numeric matrices (logs when
#' asked), with the element names.
#' @noRd
.gmdat <- function(k, r, mthd, log, fn) {
  mx <- function(x, what) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.numeric(x) || anyNA(x) || !all(is.finite(x))) {
      .ckstop(fn, "`%s` must be finite numbers with no missing values", what)
    }
    x
  }
  k <- mx(k, "k")
  if (!is.matrix(k) || nrow(k) < 2L) {
    .ckstop(fn, "`k` must be a matrix with at least two replicates (rows)")
  }
  r <- mx(r, "r")
  if (!is.matrix(r)) r <- matrix(r, nrow = 1L)
  if (ncol(r) != ncol(k)) {
    .ckstop(fn, "`r` must have one column per element of `k` (%d)", ncol(k))
  }
  if (mthd != "astm" && nrow(r) < 2L) {
    .ckstop(fn, "`r` must hold at least two replicates for mthd = \"%s\"",
            mthd)
  }
  if (log) {
    if (any(k <= 0) || any(r <= 0)) {
      .ckstop(fn, "concentrations must be positive with `log = TRUE`")
    }
    k <- base::log(k)
    r <- base::log(r)
  }
  nm <- colnames(k)
  if (is.null(nm)) nm <- paste0("V", seq_len(ncol(k)))
  list(k = unname(k), r = unname(r), nm = nm)
}

#' One comparison: the table, the decision and, for t2, the test; why
#' holds the reason a t2 test cannot be done.
#' @noRd
.gmdec <- function(k, r, mthd, nsd, rsd, level, log) {
  m <- nrow(k)
  n <- nrow(r)
  xb <- colMeans(k)
  yb <- colMeans(r)
  sx <- sqrt(colSums((k - rep(xb, each = m))^2) / (m - 1))
  if (mthd == "astm") {
    s <- pmax(if (log) rsd else rsd * abs(xb), sx)
    lo <- xb - nsd * s
    hi <- xb + nsd * s
    out <- yb < lo | yb > hi
    return(list(
      tab = list(mean = xb, sd = sx, lo = lo, hi = hi, r = yb, out = out),
      match = !any(out), t2 = NULL
    ))
  }
  dl <- xb - yb
  e <- rbind(k - rep(xb, each = m), r - rep(yb, each = n))
  df <- m + n - 2
  sp <- crossprod(e) / df
  h <- stats::qt((1 + level) / 2, df) * sqrt(diag(sp) * (1 / m + 1 / n))
  lo <- dl - h
  hi <- dl + h
  out <- lo > 0 | hi < 0
  tab <- list(mean = xb, sd = sx, lo = lo, hi = hi, r = yb, out = out)
  if (mthd == "t") {
    return(list(tab = tab, match = !any(out), t2 = NULL))
  }
  p <- ncol(k)
  if (df < p) {
    return(list(tab = tab, why = sprintf(paste(
      "Hotelling's T2 needs at least %d replicates in all (elements + 2),",
      "not %d"
    ), p + 2L, m + n)))
  }
  ch <- tryCatch(chol(sp), error = function(e) NULL)
  if (is.null(ch) || min(diag(ch))^2 < 1e-12 * max(diag(sp))) {
    return(list(tab = tab, why = "the pooled covariance matrix is singular"))
  }
  z <- backsolve(ch, dl, transpose = TRUE)
  t2 <- m * n / (m + n) * sum(z^2)
  d2 <- m + n - p - 1
  f <- d2 / (df * p) * t2
  pv <- stats::pf(f, p, d2, lower.tail = FALSE)
  list(
    tab = tab, match = pv > 1 - level,
    t2 = c(stat = t2, f = f, df1 = p, df2 = d2, p = pv)
  )
}

#' Simulated match rates of glsmch(): Pan and Kafadar's steps, on the log
#' scale, under the user's covariance.
#' @noRd
.gmsim <- function(sim, p, mthd, nsd, rsd, level, fn) {
  sim <- .gmsck(sim, p, fn)
  if (mthd == "t2" && 2 * sim$nrep - 2 < p) {
    .ckstop(fn, "`sim$nrep` must be at least %d for Hotelling's T2",
            ceiling(p / 2) + 1)
  }
  one <- function(v, mu) {
    z <- matrix(stats::rnorm(sim$nrep * p), sim$nrep, p) %*% chol(v)
    if (is.finite(sim$tdf)) {
      z <- z * sqrt((sim$tdf - 2) / stats::rchisq(sim$nrep, sim$tdf))
    }
    z + rep(mu, each = sim$nrep)
  }
  dr <- function() {
    if (is.null(sim$wdf)) {
      return(sim$v)
    }
    stats::rWishart(1L, sim$wdf, sim$v)[, , 1L] / sim$wdf
  }
  run <- function() {
    vapply(sim$delta, function(dl) {
      x <- 0
      for (i in seq_len(sim$nsim)) {
        v1 <- dr()
        v2 <- dr()
        o <- .gmdec(one(v1, rep(0, p)), one(v2, rep(dl, p)), mthd, nsd,
                    rsd, level, TRUE)
        x <- x + isTRUE(o$match)
      }
      x / sim$nsim
    }, 0)
  }
  rt <- if (is.null(sim$seed)) run() else .clseed(sim$seed, run())
  data.frame(delta = sim$delta, rate = rt,
             se = sqrt(rt * (1 - rt) / sim$nsim))
}

#' The checked simulation settings of glsmch().
#' @noRd
.gmsck <- function(sim, p, fn) {
  if (!is.list(sim) || is.null(sim$v)) {
    .ckstop(fn, "`sim` must be a list holding `v`, a covariance matrix")
  }
  v <- sim$v
  if (!is.matrix(v) || !is.numeric(v) || any(dim(v) != p) || anyNA(v) ||
        !isSymmetric(unname(v))) {
    .ckstop(fn, "`sim$v` must be a symmetric %d by %d numeric matrix", p, p)
  }
  ev <- eigen(v, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 1e-12 * max(abs(ev))) {
    .ckstop(fn, "`sim$v` must be positive definite")
  }
  d <- list(delta = seq(0, 0.3, by = 0.05), nrep = 3, nsim = 1e4,
            wdf = NULL, tdf = Inf, seed = NULL)
  s <- utils::modifyList(d, sim[setdiff(names(sim), "v")])
  s$v <- unname(v)
  s$delta <- .cknum(s$delta, "sim$delta", fn, scalar = FALSE)
  s$nrep <- .cknum(s$nrep, "sim$nrep", fn, min = 2, whole = TRUE)
  s$nsim <- .cknum(s$nsim, "sim$nsim", fn, min = 1, max = 1e7, whole = TRUE)
  if (!is.null(s$wdf)) s$wdf <- .cknum(s$wdf, "sim$wdf", fn, min = p)
  if (!identical(s$tdf, Inf)) {
    s$tdf <- .cknum(s$tdf, "sim$tdf", fn, min = 2)
    if (s$tdf <= 2) .ckstop(fn, "`sim$tdf` must be above 2 (or Inf)")
  }
  if (!is.null(s$seed)) s$seed <- .ckseed(s$seed, "sim$seed", fn)
  s
}
