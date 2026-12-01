#' Targeted maximum likelihood for a randomised trial
#'
#' The average treatment effect of a randomised trial with adjustment for
#' baseline covariates by targeted maximum likelihood (Moore and van der
#' Laan 2009): more precise than the difference in means when the
#' covariates predict the outcome, and consistent whatever the outcome
#' model, since the chance of treatment is known by design.
#'
#' The outcome regression `Q(d, x)` is fitted on an intercept, `d` and `x`
#' (and `d` times each covariate with `inter = TRUE`): least squares for
#' `fam = "gaussian"`, logistic regression for `"binomial"` (an outcome of
#' 0 and 1). The chance of treatment `g` is the trial's share treated
#' (`g = NULL`), a known value (`g`), or a logistic regression on `x`
#' (`gx = TRUE`), bounded to `[gbound, 1 - gbound]`. `Q` is then
#' fluctuated along the clever covariate `H = d / g - (1 - d) / (1 - g)`
#' by a logistic regression with offset `logit(Q)`; a continuous outcome
#' is first put on `[0, 1]` by `bounds` (its range by default) and `Q`
#' kept in `[qbound, 1 - qbound]` (Gruber and van der Laan 2010). The
#' effect is the mean of `Q*(1, x) - Q*(0, x)`, its standard error that of
#' the influence curve, `sd(IC) / sqrt(n)`. The table also gives the
#' plug-in of the unfluctuated `Q` (`gcomp`, without a standard error) and
#' the difference in means (`unadj`, with the unpooled standard error);
#' intervals and p-values are normal.
#'
#' `se` gives the `gcomp` row a standard error. `"hc2"` (continuous
#' outcome) is the HC2 sandwich of the least-squares fit (MacKinnon and
#' White 1985): with \eqn{\hat e_i}{ehat_i} the residuals, \eqn{h_i} the hat
#' values and \eqn{a_i} the weight of participant \eqn{i} in the estimate (a
#' combination of the coefficients: that of `d`, plus those of `d` times
#' each covariate at the covariate's mean with `inter = TRUE`),
#' \deqn{\widehat{V} = \sum_i a_i^2 \hat e_i^2 / (1 - h_i);}{V_hat = sum_i a_i^2
#' e_hat_i^2 / (1 - h_i);}
#' with `inter = TRUE` this is Lin's (2013) estimate and error. `"if"`
#' (either outcome) is the influence function of the g-computation
#' (Tsiatis, Davidian, Zhang and Lu 2008), with \eqn{Q_1}, \eqn{Q_0} the
#' unfluctuated predictions and \eqn{g} the chance of treatment used,
#' \deqn{\phi_i = \frac{d_i}{g_i} (y_i - Q_{1i}) + Q_{1i} -
#'   \frac{1 - d_i}{1 - g_i} (y_i - Q_{0i}) - Q_{0i} - \hat\Delta,}{
#'   phi_i = d_i / g_i (y_i - Q1_i) + Q1_i - (1 - d_i) / (1 - g_i) (y_i -
#'   Q0_i) - Q0_i - Delta,}
#' standard error \eqn{\sqrt{\sum \phi_i^2} / n}{sqrt(sum phi_i^2) / n}. Prefer
#' `"hc2"` for a
#' continuous outcome analysed by regression, as regulators describe it
#' (FDA 2023), and `"if"` for the standardised risk difference of a 0/1
#' outcome. The default `"none"` leaves the row without one.
#'
#' \strong{Setting and notation.} Participants \eqn{i = 1, \dots, n}{i =
#' 1, ..., n} with outcome \eqn{y_i}, treatment \eqn{d_i \in \{0,
#' 1\}}{d_i in {0, 1}} and covariates \eqn{x_i}; the estimand is \eqn{\tau
#' = E[Y(1) - Y(0)]}{tau = E[Y(1) - Y(0)]}. A continuous outcome is scaled
#' to \eqn{\tilde y_i = (y_i - l) / (u - l)}{y~_i = (y_i - l) / (u - l)},
#' \eqn{(l, u)} = `bounds`, and \eqn{\tilde Q_{di}}{Q~_di} the scaled
#' predictions clamped to \eqn{[b, 1 - b]}, \eqn{b} = `qbound`;
#' \eqn{H_i = d_i / g_i - (1 - d_i) / (1 - g_i)}{H_i = d_i / g_i - (1 -
#' d_i) / (1 - g_i)}. The fluctuation \eqn{\hat\epsilon}{eps} maximises
#' \deqn{\sum_i \tilde y_i \log p_i + (1 - \tilde y_i) \log(1 - p_i),
#' \quad p_i = \operatorname{expit}\{\operatorname{logit}(\tilde Q_{d_i i})
#' + \epsilon H_i\},}{sum_i y~_i log p_i + (1 - y~_i) log(1 - p_i), p_i =
#' expit(logit(Q~_(d_i) i) + eps H_i),}
#' then \eqn{Q^*_{1i} = \operatorname{expit}(\operatorname{logit}\tilde
#' Q_{1i} + \hat\epsilon / g_i)}{Q*_1i = expit(logit Q~_1i + eps / g_i)},
#' \eqn{Q^*_{0i} = \operatorname{expit}(\operatorname{logit}\tilde Q_{0i}
#' - \hat\epsilon / (1 - g_i))}{Q*_0i = expit(logit Q~_0i - eps / (1 -
#' g_i))}, \eqn{\hat\psi = n^{-1} \sum_i (Q^*_{1i} - Q^*_{0i})}{psi =
#' mean(Q*_1i - Q*_0i)}, the influence curve \eqn{IC_i = H_i (\tilde y_i -
#' Q^*_{d_i i}) + Q^*_{1i} - Q^*_{0i} - \hat\psi}{IC_i = H_i (y~_i -
#' Q*_(d_i) i) + Q*_1i - Q*_0i - psi}, and `tmle` is \eqn{(u - l)
#' \hat\psi}{(u - l) psi} with standard error \eqn{(u - l)\,
#' \mathrm{sd}(IC) / \sqrt n}{(u - l) sd(IC) / sqrt(n)} (divisor \eqn{n -
#' 1}). `unadj` is \eqn{\bar y_1 - \bar y_0}{ybar_1 - ybar_0} with
#' \eqn{\sqrt{s_1^2 / n_1 + s_0^2 / n_0}}{sqrt(s_1^2 / n_1 + s_0^2 /
#' n_0)}.
#'
#' \strong{Algorithm.} \eqn{Q} by least squares or the package's logistic
#' regression; \eqn{\hat\epsilon}{eps} by Newton's method from 0, a step
#' halved (up to 60 times) while it lowers the log-likelihood, at most 200
#' steps, converged when the step is at most \eqn{10^{-12} (1 +
#' |\epsilon|)}{1e-12 (1 + |eps|)}; no convergence is refused, not
#' returned.
#'
#' \strong{Assumptions.} Randomisation (so \eqn{g} is known or
#' consistently estimated and the estimate is consistent whatever
#' \eqn{Q}), SUTVA, independent participants, outcomes inside `bounds`.
#' The standard errors treat \eqn{g} and the scaling bounds as fixed; with
#' a fitted \eqn{g} (`gx`) that is conservative in a trial. Intervals are
#' asymptotic normal.
#'
#' @param data A data frame, one row per participant of the trial.
#' @param y The name of the outcome column (numbers; 0 or 1 for
#'   `"binomial"`).
#' @param d The name of the treatment column: 0 or 1 (or `FALSE`, `TRUE`),
#'   each arm with two participants or more.
#' @param x `NULL` or the names of the baseline covariate columns
#'   (numbers); for `print()`, an object of class `rcttml`.
#' @inheritParams plntfx
#' @inheritParams enpath
#' @param inter `TRUE` to let the effect vary with the covariates in `Q`.
#' @param g `NULL` (the share treated) or the known chance of treatment:
#'   one number strictly between 0 and 1.
#' @param gx `TRUE` to fit the chance of treatment on `x`.
#' @param gbound The bound of `g`, from 0 to below 0.5. Default 0.01.
#' @param bounds `NULL` (the range of `y`) or two numbers, below and above
#'   every outcome, that put a continuous outcome on `[0, 1]`.
#' @param qbound The bound of the scaled `Q`, above 0 and below 0.5.
#'   Default 0.005.
#' @param se The standard error of the `gcomp` row: `"none"`, `"hc2"`
#'   (`fam = "gaussian"` only) or `"if"`.
#' @return An object of class `rcttml`, a list: `tab`, a data frame with
#'   rows `tmle`, `gcomp` and `unadj` (`method`, `est`, `se`, `lo`, `hi`,
#'   `p`); `eps`, the fluctuation; `g`, the smallest and largest chance of
#'   treatment used; and `fam`, `bounds`, `n`, `level`.
#' @references
#'   Moore, K. L. and van der Laan, M. J. (2009). Covariate adjustment in
#'   randomized trials with binary outcomes: targeted maximum likelihood
#'   estimation. *Statistics in Medicine*, 28(1), 39-64.
#'   \doi{10.1002/sim.3445}
#'
#'   Gruber, S. and van der Laan, M. J. (2010). A targeted maximum
#'   likelihood estimator of a causal effect on a bounded continuous
#'   outcome. *The International Journal of Biostatistics*, 6(1), 26.
#'   \doi{10.2202/1557-4679.1260}
#'
#'   van der Laan, M. J. and Rubin, D. (2006). Targeted maximum likelihood
#'   learning. *The International Journal of Biostatistics*, 2(1), 11.
#'   \doi{10.2202/1557-4679.1043}
#'
#'   Lin, W. (2013). Agnostic notes on regression adjustments to
#'   experimental data: reexamining Freedman's critique. *The Annals of
#'   Applied Statistics*, 7(1), 295-318. \doi{10.1214/12-AOAS583}
#'
#'   MacKinnon, J. G. and White, H. (1985). Some
#'   heteroskedasticity-consistent covariance matrix estimators with
#'   improved finite sample properties. *Journal of Econometrics*, 29(3),
#'   305-325. \doi{10.1016/0304-4076(85)90158-7}
#'
#'   Tsiatis, A. A., Davidian, M., Zhang, M. and Lu, X. (2008). Covariate
#'   adjustment for two-sample treatment comparisons in randomized
#'   clinical trials: a principled yet flexible approach. *Statistics in
#'   Medicine*, 27(23), 4658-4677. \doi{10.1002/sim.3113}
#'
#'   U.S. Food and Drug Administration (2023). *Adjusting for Covariates
#'   in Randomized Clinical Trials for Drugs and Biological Products*.
#'   Guidance for Industry, May 2023 (docket FDA-2019-D-0934).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(10)
#' n <- 300
#' d <- data.frame(prior = rpois(n, 2), age = runif(n, 18, 50),
#'                 t = rbinom(n, 1, 0.5))
#' d$days <- 30 - 6 * d$t + 3 * d$prior - 0.1 * d$age + rnorm(n, sd = 4)
#' rcttml(d, "days", "t", c("prior", "age"))
#' d$rearrest <- rbinom(n, 1, plogis(-1 - 0.6 * d$t + 0.4 * d$prior))
#' rcttml(d, "rearrest", "t", "prior", fam = "binomial")$tab
#' # standard errors for the g-computation row
#' rcttml(d, "days", "t", c("prior", "age"), inter = TRUE, se = "hc2")$tab
#' rcttml(d, "rearrest", "t", "prior", fam = "binomial", se = "if")$tab
#' try(rcttml(d, "rearrest", "t", "prior", fam = "binomial", se = "hc2"))
#' @export
rcttml <- function(
  data,
  y,
  d,
  x = NULL,
  fam = c("gaussian", "binomial"),
  inter = FALSE,
  g = NULL,
  gx = FALSE,
  gbound = 0.01,
  bounds = NULL,
  qbound = 0.005,
  level = 0.95,
  se = c("none", "hc2", "if")
) {
  f <- "rcttml"
  dd <- .axdat(data, f)
  .rtcols(dd, y, d, x, f)
  fam <- .ckmarg("fam", f)
  yv <- .axmat(dd, y, f)[, 1L]
  dv <- .axmat(dd, d, f)[, 1L]
  xm <- .axmat(dd, x, f)
  .rtarm(yv, dv, y, d, fam, f)
  inter <- .ckflag(inter, "inter", f)
  gx <- .ckflag(gx, "gx", f)
  g <- .rtg(g, gx, x, f)
  gbound <- .cknum(gbound, "gbound", f, min = 0)
  if (gbound >= 0.5) .ckstop(f, "`gbound` must be below 0.5")
  bounds <- .rtbnd(bounds, yv, fam, f)
  qbound <- .cknum(qbound, "qbound", f, positive = TRUE)
  if (qbound >= 0.5) .ckstop(f, "`qbound` must be below 0.5")
  level <- .xpopen(level, "level", f)
  se <- .ckmarg("se", f)
  if (se == "hc2" && fam == "binomial") {
    .ckstop(f, "`se = \"hc2\"` is for `fam = \"gaussian\"`")
  }
  k <- .Call(C_clab_r_rcttml, xm, yv, as.integer(dv), fam == "binomial",
             inter, gx, if (is.null(g)) NA_real_ else g, gbound, bounds,
             qbound, match(se, c("none", "hc2", "if")) - 1L)
  structure(
    list(tab = .rttab(k$out, level), eps = k$aux[1L], g = k$aux[2:3],
         fam = fam, bounds = bounds, n = nrow(dd), level = level),
    class = "rcttml"
  )
}

#' @rdname rcttml
#' @inheritParams cemtch
#' @export
print.rcttml <- function(x, ...) {
  cat("rcttml: ", x[["fam"]], " outcome, ", x[["n"]],
      " participants; targeted maximum likelihood, g-computation and the ",
      "difference in means\n", sep = "")
  print(x[["tab"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' The outcome, treatment and covariate columns: present, each once.
#' @noRd
.rtcols <- function(dd, y, d, x, f) {
  .axcols(dd, y, "y", f, n = 1L)
  .axcols(dd, d, "d", f, n = 1L)
  .axcols(dd, x, "x", f, null = TRUE)
  if (anyDuplicated(c(y, d, x))) {
    .ckstop(f, "`y`, `d` and `x` must name different columns")
  }
}

#' The treatment 0 or 1 with two in each arm; a binomial outcome 0 or 1.
#' @noRd
.rtarm <- function(yv, dv, y, d, fam, f) {
  if (!all(dv %in% c(0, 1))) .ckstop(f, "column `%s` must hold 0 or 1", d)
  if (sum(dv) < 2 || sum(1 - dv) < 2) {
    .ckstop(f, "column `%s` must have two participants or more in each arm",
            d)
  }
  if (fam == "binomial" && !all(yv %in% c(0, 1))) {
    .ckstop(f, "with `fam = \"binomial\"`, column `%s` must hold 0 or 1", y)
  }
}

#' The known chance of treatment g, checked against gx and x.
#' @noRd
.rtg <- function(g, gx, x, f) {
  if (!is.null(g)) {
    g <- .xpopen(g, "g", f)
    if (gx) .ckstop(f, "give `g` or `gx`, not both")
  }
  if (gx && is.null(x)) .ckstop(f, "`gx` needs covariates `x`")
  g
}

#' The bounds of a continuous outcome (its range by default); 0, 1 else.
#' @noRd
.rtbnd <- function(bounds, yv, fam, f) {
  if (fam != "gaussian") return(c(0, 1))
  if (is.null(bounds)) bounds <- range(yv)
  bounds <- .cknum(bounds, "bounds", f, scalar = FALSE)
  if (length(bounds) != 2L || bounds[1L] >= bounds[2L] ||
        bounds[1L] > min(yv) || bounds[2L] < max(yv)) {
    .ckstop(f, "`bounds` must be two increasing numbers around `y`")
  }
  bounds
}

#' The table of the three estimates from the kernel's out.
#' @noRd
.rttab <- function(out, level) {
  est <- out[1:3]
  se <- out[4:6]
  se[is.nan(se)] <- NA_real_
  z <- stats::qnorm(0.5 + level / 2)
  data.frame(method = c("tmle", "gcomp", "unadj"), est = est,
             se = se, lo = est - z * se, hi = est + z * se,
             p = 2 * stats::pnorm(-abs(est / se)),
             stringsAsFactors = FALSE)
}
