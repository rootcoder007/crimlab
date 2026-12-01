#' Specification curve
#'
#' The estimate of a treatment effect under every reasonable specification
#' at once, and whether the specifications as a whole show an effect: the
#' specification curve of Simonsohn, Simmons and Nelson (2020). A finding
#' that holds under one specification only is fragile; one that survives
#' the choices an analyst could defensibly have made is not.
#'
#' The specifications are every outcome in `y` crossed with every subset
#' of the optional covariates `opt` (`2^length(opt)` subsets, from none to
#' all), the covariates `x` always in. Each is the least squares fit of
#' the outcome on an intercept, the covariates and `d`, giving the
#' coefficient of `d` with a classical or HC1 standard error and
#' Student's t. The curve is summarised three ways (their sec. 3): the
#' median estimate; the number of specifications significant at `1 -
#' level` in the dominant direction (the sign of the median); and the sum
#' of the specifications' t statistics over the square root of their
#' number. Each summary is compared with its values on `nsim` data sets
#' where the null holds: with `null = "perm"` the treatment is permuted
#' across rows (for a randomised treatment); with `null = "boot"` each
#' specification's estimate is removed from its outcome (`y - b d`) and
#' rows are drawn with replacement. With \eqn{K} specifications, estimates
#' \eqn{\hat b_s}{b_s}, t statistics \eqn{t_s} and two-sided p-values
#' \eqn{p_s}, and \eqn{\sigma = \mathrm{sign}(\mathrm{median}_s \hat
#' b_s)}{sg = sign(median b_s)} (+1 at a median of 0), the summaries are
#' \deqn{M = \mathrm{median}_s\, \hat b_s, \qquad N = \#\{s : p_s < 1 -
#'   \mathrm{level},\ \sigma \hat b_s > 0\}, \qquad Z = \frac{\sum_s
#'   t_s}{\sqrt K}.}{M = median b_s, N = #{s : p_s < 1 - level, sg b_s >
#'   0}, Z = sum t_s / sqrt(K).}
#' The p-value of a summary is \eqn{(1 + k) / (1 + n_{ok})}{(1 + k) / (1 +
#' nok)}, with \eqn{k} the \eqn{n_{ok}}{nok} usable null data sets whose
#' summary is at least as extreme in the dominant direction (\eqn{\sigma
#' M^* \ge \sigma M}{sg M* >= sg M}, \eqn{N^* \ge N}{N* >= N}, \eqn{\sigma
#' Z^* \ge \sigma Z}{sg Z* >= sg Z}); a bootstrap draw whose fit is
#' singular is left out. The specifications are not independent, so the
#' count of significant ones means nothing without its null distribution;
#' the curve shows how much the analyst's choices move the estimate, not
#' which choice is right.
#'
#' @details
#' \strong{Notation.} Rows \eqn{i = 1, \dots, n}{i = 1, ..., n};
#' \eqn{D_i} the treatment `d`; specification \eqn{s} pairs an outcome
#' \eqn{y^{(s)}} with the design \eqn{X_s = [1, x, \text{the optional
#' covariates of its subset}]}{X_s = [1, x, the optional covariates of its
#' subset]} of \eqn{q_s - 1}{q_s - 1} columns, \eqn{q_s} counting the
#' intercept and \eqn{D}. Specifications are listed outcome by outcome,
#' the subsets within an outcome in the order of their bit patterns (bit
#' \eqn{j} set: the \eqn{j}-th optional covariate in).
#'
#' \strong{Estimator and standard error.} With \eqn{\tilde D}{rd} and
#' \eqn{\tilde y}{ry} the residuals of \eqn{D} and \eqn{y^{(s)}} on
#' \eqn{X_s} (Frisch-Waugh-Lovell), \eqn{e = \tilde y - \hat b_s \tilde
#' D}{e = ry - b_s rd} and \eqn{\nu_s = n - q_s}{nu_s = n - q_s},
#' \deqn{\hat b_s = \frac{\sum_i \tilde D_i \tilde y_i}{\sum_i \tilde
#' D_i^2}, \quad \widehat{\mathrm{Var}}_{HC1} = \frac{n}{\nu_s}
#' \frac{\sum_i \tilde D_i^2 e_i^2}{(\sum_i \tilde D_i^2)^2}, \quad
#' \widehat{\mathrm{Var}}_{iid} = \frac{\sum_i e_i^2 / \nu_s}{\sum_i
#' \tilde D_i^2},}{b_s = sum rd ry / sum rd^2, Var_HC1 = n / nu_s sum
#' rd^2 e^2 / (sum rd^2)^2, Var_iid = sum e^2 / nu_s / sum rd^2,}
#' \eqn{t_s = \hat b_s / \mathrm{se}_s}{t_s = b_s / se_s}, \eqn{p_s = 2
#' F_{t,\nu_s}(-|t_s|)}{p_s = 2 pt(-|t_s|, nu_s)} and the interval
#' \eqn{\hat b_s \pm t_{\nu_s, (1 + \mathrm{level})/2}\, \mathrm{se}_s}{b_s
#' +/- qt((1 + level) / 2, nu_s) se_s}: Student's t with
#' \eqn{\nu_s}{nu_s} degrees of freedom for both standard errors (exact
#' only for the classical one under normal errors). A specification
#' whose treatment keeps less than \eqn{10^{-10}}{1e-10} of its centred
#' sum of squares after \eqn{X_s} is refused.
#'
#' \strong{Algorithm.} One least squares projection per subset, reused
#' for every outcome. `"perm"`: each null data set is a uniform random
#' permutation of \eqn{D} (Fisher-Yates), refitted against the stored
#' \eqn{\tilde y}{ry}. `"boot"`: each draws \eqn{n} rows with
#' replacement as frequency weights, refits every specification by
#' weighted least squares and reports \eqn{\hat b^*_s - \hat b_s}{b*_s -
#' b_s} (the estimate on \eqn{y - \hat b_s D}{y - b_s D}) with its
#' weighted standard error; a draw with a singular fit or a zero standard
#' error is left out. One stream of the package's generator from `seed`.
#' A null value of \eqn{\sigma M^*}{sg M*} or \eqn{\sigma Z^*}{sg Z*}
#' counts as at least as extreme when it is within \eqn{10^{-9}
#' |M|}{1e-9 |M|} (or \eqn{10^{-9} |Z|}{1e-9 |Z|}) below the observed
#' value, so that rounding does not decide ties. Cost \eqn{O(\mathrm{nsim}
#' \cdot K n q)}{O(nsim K n q)}.
#'
#' \strong{Assumptions.} The permutation null is exact for the sharp null
#' of no effect when \eqn{D} was randomised independently of the rows;
#' for observational data it tests exchangeability of \eqn{D}, which
#' confounding breaks. The bootstrap null is asymptotic and assumes
#' independent rows. Every specification is weighted equally: the curve
#' is only as reasonable as the set of choices listed.
#'
#' @inheritParams rndalc
#' @inheritParams plntfx
#' @param y The names of the outcome columns (numbers): each is a
#'   specification of the outcome.
#' @param x `NULL` (the default: none) or the names of the covariates in
#'   every specification (numbers); for `print()`, an object of class
#'   `specrv`.
#' @param opt `NULL` (the default: none, one specification per outcome)
#'   or the names of the optional covariates (numbers), at most ten.
#' @param level The level of the intervals and of significance: one
#'   number strictly between 0 and 1 (default 0.95).
#' @param null `"perm"` or `"boot"` (default `"perm"`).
#' @param nsim The data sets under the null: a whole number from 1 to
#'   100000 (default 500).
#' @return An object of class `specrv`, a list: `spec`, one row per
#'   specification (`outcome`, `ctrl`, the optional covariates in it or
#'   `"none"`, `est`, `se`, `stat`, `p`, `lo`, `hi`, `sig`); `test`, one
#'   row per summary (`stat`: `median`, `nsig`, `z`; `obs`; `p`); `sign`,
#'   the dominant direction; `dist`, the summaries under the null (a
#'   matrix, `NA` for a draw left out); `nok`; and `null`, `nsim`, `seed`.
#' @references
#'   Simonsohn, U., Simmons, J. P. and Nelson, L. D. (2020). Specification
#'   curve analysis. *Nature Human Behaviour*, 4(11), 1208-1214.
#'   \doi{10.1038/s41562-020-0912-z}
#'
#'   Steegen, S., Tuerlinckx, F., Gelman, A. and Vanpaemel, W. (2016).
#'   Increasing transparency through a multiverse analysis. *Perspectives
#'   on Psychological Science*, 11(5), 702-712.
#'   \doi{10.1177/1745691616658637}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' n <- 200
#' d <- data.frame(t = rbinom(n, 1, 0.5), age = runif(n, 18, 60),
#'                 prior = rpois(n, 2), male = rbinom(n, 1, 0.5))
#' d$arrest <- 0.3 * d$t + 0.1 * d$prior + rnorm(n)
#' d$charge <- 0.2 * d$t + 0.1 * d$prior + rnorm(n)
#' s <- specrv(d, c("arrest", "charge"), "t", opt = c("age", "prior",
#'             "male"), nsim = 200, seed = 1)
#' s
#' head(s$spec)
#' @export
specrv <- function(
  data,
  y,
  d,
  x = NULL,
  opt = NULL,
  se = c("hc1", "iid"),
  level = 0.95,
  null = c("perm", "boot"),
  nsim = 500,
  seed = NULL
) {
  f <- "specrv"
  dd <- .axdat(data, f)
  .sccols(dd, y, d, x, opt, f)
  se <- .ckmarg("se", f)
  null <- .ckmarg("null", f)
  ym <- .axmat(dd, y, f)
  dv <- .axmat(dd, d, f)[, 1L]
  xm <- .axmat(dd, c(x, opt), f)
  n <- nrow(dd)
  if (n <= ncol(xm) + 2L) {
    .ckstop(f, "`data` needs more rows than covariates plus two")
  }
  if (all(dv == dv[1L])) .ckstop(f, "column `%s` must vary", d)
  ns <- 2^length(opt)
  if (ns * n * (ncol(xm) + 1) + ns * length(y) * n > 2^26) {
    .ckstop(f, "too many specifications for these rows")
  }
  level <- .xpopen(level, "level", f)
  nsim <- .cknum(nsim, "nsim", f, min = 1, max = 1e5, whole = TRUE)
  seed <- .xpseed(seed, f)
  k <- .Call(C_clab_r_specrv, xm, length(x), length(opt), ym, dv,
             se == "hc1", level, null == "boot", as.integer(nsim), seed)
  spec <- .scspec(k$spec, y, opt, ns, level)
  st <- k$st
  dist <- matrix(k$dist, nsim, 3L,
                 dimnames = list(NULL, c("median", "nsig", "z")))
  dist[is.nan(dist)] <- NA_real_
  structure(
    list(spec = spec,
         test = data.frame(stat = c("median", "nsig", "z"), obs = st[1:3],
                           p = st[4:6], stringsAsFactors = FALSE),
         sign = st[7L], dist = dist, nok = st[8L], null = null, nsim = nsim,
         seed = seed),
    class = "specrv"
  )
}

#' @rdname specrv
#' @inheritParams cemtch
#' @export
print.specrv <- function(x, ...) {
  cat("specrv: ", nrow(x[["spec"]]), " specifications, ",
      sum(x[["spec"]]$sig), " significant; ", x[["null"]], " null, ",
      format(x[["nok"]], scientific = FALSE), " data sets\n", sep = "")
  print(x[["test"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' The outcome, treatment and covariate columns: present, each once, at
#' most ten optional.
#' @noRd
.sccols <- function(dd, y, d, x, opt, f) {
  .axcols(dd, y, "y", f)
  .axcols(dd, d, "d", f, n = 1L)
  .axcols(dd, x, "x", f, null = TRUE)
  .axcols(dd, opt, "opt", f, null = TRUE)
  if (anyDuplicated(c(y, d, x, opt))) {
    .ckstop(f, "`y`, `d`, `x` and `opt` must name different columns")
  }
  if (length(opt) > 10L) .ckstop(f, "`opt` may name at most ten columns")
}

#' One row per specification from the kernel's values s.
#' @noRd
.scspec <- function(s, y, opt, ns, level) {
  K <- length(y) * ns
  ctrl <- vapply(seq_len(ns) - 1L, function(b) {
    u <- opt[bitwAnd(b, as.integer(2^(seq_along(opt) - 1L))) > 0L]
    if (length(u)) paste(u, collapse = " + ") else "none"
  }, "")
  p <- s[3L * K + seq_len(K)]
  data.frame(outcome = rep(y, each = ns), ctrl = rep(ctrl, length(y)),
             est = s[seq_len(K)], se = s[K + seq_len(K)],
             stat = s[2L * K + seq_len(K)], p = p,
             lo = s[4L * K + seq_len(K)], hi = s[5L * K + seq_len(K)],
             sig = p < 1 - level, stringsAsFactors = FALSE)
}
