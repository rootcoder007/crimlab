#' Transport a trial's effect to a target population
#'
#' The average treatment effect of a randomised trial carried over to a
#' target population whose covariates differ from the trial's, by the
#' outcome model and by inverse odds weighting (Dahabreh et al. 2020;
#' Westreich et al. 2017). The data hold the trial's units (`s = 1`), with
#' outcome and treatment, and a sample of the target (`s = 0`), with the
#' covariates only; `y` and `d` are not read outside the trial and may be
#' `NA` there.
#'
#' The target \eqn{\mathcal{T}}{T} is the rows outside the trial
#' (`target = "transport"`) or all rows, trial included (`"generalize"`).
#' With \eqn{\hat\mu_a(x)}{mu_a(x)} the least-squares fit of the outcome
#' on an intercept and `x` in arm \eqn{a} of the trial, the outcome-model
#' estimate is
#' \deqn{\hat\tau_{om} = \frac{1}{|\mathcal{T}|} \sum_{i \in \mathcal{T}}
#'   \{\hat\mu_1(x_i) - \hat\mu_0(x_i)\}.}{tau_om = mean over the target of
#'   (mu_1(x_i) - mu_0(x_i)).}
#' Inverse odds weighting gives each trial unit the weight of [gensw()],
#' \eqn{w_i = (1 - p_i) / p_i}{w_i = (1 - p_i) / p_i} to transport and
#' \eqn{1 / p_i} to generalise, with \eqn{p_i} the logistic sampling
#' score (the probability of being in the trial given `x`) trimmed to
#' \eqn{[\mathrm{trim}, 1 - \mathrm{trim}]}{[trim, 1 - trim]}, and takes
#' the difference of the arms' weighted means (Tipton and Hartman 2023,
#' eq. 3.10):
#' \deqn{\hat\tau_{iow} = \frac{\sum_{s_i = 1, d_i = 1} w_i y_i}{\sum_{s_i =
#'   1, d_i = 1} w_i} - \frac{\sum_{s_i = 1, d_i = 0} w_i y_i}{\sum_{s_i =
#'   1, d_i = 0} w_i}.}{tau_iow = sum_(trial, d = 1) w y / sum_(trial, d =
#'   1) w - sum_(trial, d = 0) w y / sum_(trial, d = 0) w.}
#' The first is right when the outcome model is (here linear in `x`
#' within each arm), the second when the sampling model is. Both need
#' every target unit to resemble some trial units (positivity: no
#' \eqn{p_i} near 0) and the effect to depend on no covariate missing from
#' `x`. Standard errors are the standard deviations (on \eqn{B - 1}) of
#' the estimates over \eqn{B} = `nboot` bootstrap draws of the rows within
#' the trial and within the rest, a draw whose fit fails left out
#' (`nfail`); intervals are \eqn{\hat\tau \pm z_{1 - \alpha/2}\,
#' \mathrm{se}}{tau +/- z(1 - alpha/2) se}, with \eqn{1 - \alpha}{1 -
#' alpha} the `level`. The estimate is an average effect for the target
#' population, not the effect for any one person in it.
#'
#' Errors: columns that do not exist, are not numbers, or repeat; `s` not
#' 0 or 1, or not marking units both in and out of the trial; `y` or `d`
#' missing in the trial; `d` not 0 or 1 in the trial, or with one arm
#' only; covariates missing; `trim` not from 0 to below 0.5; `nboot` or
#' `seed` out of range; a fit that fails on the data.
#'
#' @details
#' \strong{Notation.} Rows \eqn{i} with \eqn{s_i \in \{0, 1\}}{s_i in
#' {0, 1}} (in the trial), covariates \eqn{x_i}, and in the trial
#' treatment \eqn{d_i} and outcome \eqn{y_i}; the estimand is
#' \eqn{\tau = E[Y(1) - Y(0) \mid i \in \mathcal{T}]}{tau = E[Y(1) - Y(0)
#' | target]}.
#'
#' \strong{Algorithm.} Closed-form least squares per arm; the sampling
#' score by logistic regression as in [gensw()]; the stratified bootstrap
#' draws from `seed`.
#'
#' \strong{Assumptions.} As stated above: randomisation within the
#' trial, exchangeability of trial and target given \eqn{x} (no effect
#' modifier left out), positivity, and the working model of each estimator.
#'
#' @inheritParams gensw
#' @inheritParams plntfx
#' @param y The name of the outcome column (numbers; read in the trial).
#' @param d The name of the treatment column: 0 or 1 in the trial, both present.
#' @param x The names of the covariate columns (numbers), complete in
#'   every row; for `print()`, an object of class `trnsp`.
#' @param target `"transport"` or `"generalize"` (default `"transport"`).
#' @param trim The bound of the sampling scores, from 0 to below 0.5
#'   (default 0).
#' @param nboot The bootstrap draws: a whole number from 0 (no standard
#'   errors) to 100000 (default 200).
#' @param seed `NULL` (drawn from R's generator, so [set.seed()] fixes it)
#'   or a whole number from 0 to 2147483647; not used without draws.
#' @return An object of class `trnsp`, a list: `tab`, a data frame with
#'   rows `om` and `iow` (`method`, `est`, `se`, `lo`, `hi`); `ps` and `w`,
#'   the sampling scores and weights of every row; `draws` (a matrix,
#'   `NA` for a draw left out); `nfail`; and `target`, `nboot`, `level`,
#'   `seed`.
#' @references
#'   Dahabreh, I. J., Robertson, S. E., Steingrimsson, J. A., Stuart, E. A.
#'   and Hernan, M. A. (2020). Extending inferences from a randomized trial
#'   to a new target population. *Statistics in Medicine*, 39(14),
#'   1999-2014. \doi{10.1002/sim.8426}
#'
#'   Westreich, D., Edwards, J. K., Lesko, C. R., Stuart, E. and Cole, S.
#'   R. (2017). Transportability of trial results using inverse odds of
#'   sampling weights. *American Journal of Epidemiology*, 186(8),
#'   1010-1014. \doi{10.1093/aje/kwx164}
#'
#'   Tipton, E. and Hartman, E. (2023). Generalizability and
#'   transportability. In Zubizarreta, J. R., Stuart, E. A., Small, D. S.
#'   and Rosenbaum, P. R. (eds), *Handbook of Matching and Weighting
#'   Adjustments for Causal Inference*, ch. 3. Chapman and Hall/CRC.
#'   \doi{10.1201/9781003102670}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(9)
#' n <- 600
#' d <- data.frame(age = rnorm(n, 35, 10))
#' d$s <- rbinom(n, 1, plogis(-0.05 * (d$age - 35)))
#' d$t <- ifelse(d$s == 1, rbinom(n, 1, 0.5), NA)
#' d$y <- ifelse(d$s == 1, 0.5 * d$t + 0.02 * d$t * d$age + rnorm(n), NA)
#' trnsp(d, "y", "t", "s", "age", nboot = 100, seed = 1)
#' @export
trnsp <- function(
  data,
  y,
  d,
  s,
  x,
  target = c("transport", "generalize"),
  trim = 0,
  nboot = 200,
  level = 0.95,
  seed = NULL
) {
  f <- "trnsp"
  dd <- .axdat(data, f)
  .axcols(dd, s, "s", f, n = 1L)
  .axcols(dd, x, "x", f)
  .trcol(dd, y, "y", f)
  .trcol(dd, d, "d", f)
  if (anyDuplicated(c(y, d, s, x))) {
    .ckstop(f, "`y`, `d`, `s` and `x` must name different columns")
  }
  target <- .ckmarg("target", f)
  sv <- .axmat(dd, s, f)[, 1L]
  xm <- .axmat(dd, x, f)
  if (!all(sv %in% c(0, 1))) .ckstop(f, "column `%s` must hold 0 or 1", s)
  if (all(sv == 1) || all(sv == 0)) {
    .ckstop(f, "column `%s` must mark units in and out of the trial", s)
  }
  tr <- sv == 1
  yv <- .trval(dd, y, tr, f)
  dv <- .trval(dd, d, tr, f)
  if (!all(dv[tr] %in% c(0, 1))) {
    .ckstop(f, "column `%s` must hold 0 or 1 in the trial", d)
  }
  if (all(dv[tr] == 1) || all(dv[tr] == 0)) {
    .ckstop(f, "column `%s` must hold both arms in the trial", d)
  }
  trim <- .cknum(trim, "trim", f, min = 0)
  if (trim >= 0.5) .ckstop(f, "`trim` must be below 0.5")
  nboot <- .cknum(nboot, "nboot", f, min = 0, max = 1e5, whole = TRUE)
  level <- .xpopen(level, "level", f)
  seed <- if (nboot > 0) .xpseed(seed, f) else NA_real_
  k <- .Call(C_clab_r_trnsp, xm, yv, as.integer(dv), as.integer(sv),
             target == "generalize", trim, as.integer(nboot), seed)
  se <- k$se
  se[is.nan(se)] <- NA_real_
  z <- stats::qnorm(0.5 + level / 2)
  dr <- matrix(k$draws, nboot, 2L, dimnames = list(NULL, c("om", "iow")))
  dr[is.nan(dr)] <- NA_real_
  structure(
    list(tab = data.frame(method = c("om", "iow"), est = k$est, se = se,
                          lo = k$est - z * se, hi = k$est + z * se,
                          stringsAsFactors = FALSE),
         ps = k$ps, w = k$w, draws = dr, nfail = k$nfail, target = target,
         nboot = nboot, level = level, seed = seed),
    class = "trnsp"
  )
}

#' @rdname trnsp
#' @inheritParams cemtch
#' @export
print.trnsp <- function(x, ...) {
  cat("trnsp: the trial's effect ", if (x[["target"]] == "transport")
        "transported to the rows outside it" else
        "generalised to all rows", ", ", x[["nboot"]],
      " bootstrap draws (", x[["nfail"]], " failed)\n", sep = "")
  print(x[["tab"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' A column name for a variable read in the trial only: the checks of
#' .axcols() but missing values.
#' @noRd
.trcol <- function(d, v, what, f) {
  if (is.null(v)) .ckstop(f, "`%s` must name columns of `data`, got NULL", what)
  if (!is.character(v) || anyNA(v) || !length(v)) {
    .ckstop(f, "`%s` must name columns of `data`", what)
  }
  if (length(v) != 1L) .ckstop(f, "`%s` must name 1 column(s)", what)
  if (!v %in% names(d)) {
    .ckstop(f, "`%s` names columns not in `data`: %s", what, v)
  }
  v
}

#' Its values: numbers, finite in the trial (rows keep), 0 elsewhere.
#' @noRd
.trval <- function(d, v, keep, f) {
  z <- d[[v]]
  if (!is.numeric(z) && !is.logical(z)) {
    .ckstop(f, "column `%s` must be numeric, got %s", v, class(z)[1L])
  }
  z <- as.numeric(z)
  if (!all(is.finite(z[keep]))) {
    .ckstop(f, "column `%s` must be finite in the trial", v)
  }
  z[!keep] <- 0
  z
}
