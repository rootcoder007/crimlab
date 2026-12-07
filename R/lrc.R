#' Long-run effects from a common correlated effects fit
#'
#' The cross-sectionally augmented autoregressive distributed lag
#' (CS-ARDL) long-run effects of Chudik et al. (2016) as Ditzen (2021,
#' sec. 3.2) sets them out, from the unit estimates of [ccepnl()].
#'
#' A dynamic panel \deqn{y_{it} = \mu_i + \sum_{l=1}^{p} \lambda_{l,i}
#' y_{i,t-l} + \sum_{l=0}^{q} \beta_{l,i} x_{i,t-l} + \text{averages} +
#' e_{it}}{y_it = mu_i + sum_l lambda_l,i y_i,t-l + sum_l beta_l,i x_i,t-l
#' + averages + e_it} fitted unit by unit (`ccepnl()` with `ylag` lags of
#' `y` and the lags of `x` as columns of its `x`; "averages" are the
#' cross-sectional means that absorb common factors) has the long-run
#' effect of `x` on the steady state of `y` and the adjustment speed
#' \deqn{\theta_i = \frac{\sum_l \beta_{l,i}}{1 - \sum_l \lambda_{l,i}},
#' \qquad \phi_i = 1 - \sum_l \lambda_{l,i}}{
#' theta_i = sum_l beta_l,i / (1 - sum_l lambda_l,i),
#' phi_i = 1 - sum_l lambda_l,i}
#' (Ditzen 2021, eq. 3
#' and secs. 3.1 and 3.2). Each unit's \eqn{\theta_i}{theta_i} is computed
#' from its estimates; the mean group estimate and its variance are
#' \deqn{\bar\theta = \frac{1}{N} \sum_i \theta_i, \qquad
#' \widehat{\mathrm{Var}}(\bar\theta) = \frac{\sum_i (\theta_i -
#' \bar\theta)^2}{N (N - 1)}}{
#' thetabar = sum_i theta_i / N,
#' Var(thetabar) = sum_i (theta_i - thetabar)^2 / (N (N - 1))}
#' over the \eqn{N} units
#' (Pesaran and Smith 1995, as Chudik et al. 2016 apply it), with `z` the
#' estimate over its standard error and a normal interval at `level`.
#' \eqn{\phi_i}{phi_i} is reported the same way as `"phi"`; a mean
#' \eqn{\phi}{phi} near 0 means slow adjustment and an unstable
#' long-run effect.
#'
#' The long-run effect is a ratio: a unit whose lags of `y` sum close to
#' 1 has a huge \eqn{\theta_i}{theta_i} that can dominate the mean, so
#' look at the unit values (attribute `units`) before reading the mean.
#' The estimate is of an association that persists in the series; it is
#' causal only under the assumptions of the underlying model.
#'
#' Errors: `object` not a fit or a matrix of unit estimates with named
#' columns, fewer than two units, `x` or `ylag` naming columns that are
#' not there, a fit with no lags of `y`, a unit whose lags of `y` sum to
#' 1, `level` out of range.
#'
#' The cross-sectionally augmented distributed lag (CS-DL) estimator of
#' the same paper needs no function of its own: `ccepnl()` with `x` and
#' its first differences `x_t - x_t-1`, ..., lagged up to
#' `floor(T^(1/3)) - 1`, as regressors and `ylag = 0` estimates `theta` as the
#' coefficient of `x` (Ditzen 2021, sec. 3.3); see the examples. Ditzen (2021,
#' sec. 3.3) also lags the averages of `x` up to `floor(T^(1/3))` and keeps the
#' average of `y` unlagged, where `ccepnl(lags = )` lags both.
#'
#' The exponent of cross-sectional dependence of Bailey, Kapetanios and
#' Pesaran (2016), the other topic of Ditzen (2021), is not built here
#' (its bias correction is not set out in Ditzen 2021);
#' Pesaran's CD test is [pcdtst()].
#'
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, N}{i = 1, ..., N}, their estimates
#' \eqn{\hat\lambda_{l,i}}{lambda_l,i} (lags \eqn{l = 1, \dots, p}{l = 1,
#' ..., p} of \eqn{y}) and \eqn{\hat\beta_{l,i}}{beta_l,i} (lags \eqn{l = 0,
#' \dots, q}{l = 0, ..., q} of \eqn{x}); \eqn{\theta_i}{theta_i},
#' \eqn{\phi_i}{phi_i} and their means as above.
#'
#' @section Algorithm:
#' The closed forms unit by unit, then the mean group estimate and its variance.
#'
#' @section Assumptions:
#' Those of the [ccepnl()] fit; the mean group variance treats the unit
#' estimates as independent draws around a common mean (random
#' coefficients) and is large-\eqn{N}{N}.
#'
#' @param object An object of class `ccepnl`, or a data frame or matrix
#'   of unit estimates with one named column per term (as its `bi`).
#' @param x The terms of one regressor and its lags (columns of `bi`), or
#'   a named list of such sets, one long-run effect each (a set without a
#'   name is named by its first column).
#' @param ylag `NULL` (the default: the columns named `L1.y`, `L2.y`,
#'   ... of `bi`) or the names of the columns holding the lags of `y`.
#' @inheritParams ppmlfe
#' @return A data frame, one row per long-run effect and a last row
#'   `"phi"`: `term`, `est` (the mean group estimate), `se`, `z`, `p`,
#'   `lo`, `hi`; with the unit values as the attribute `units` (a matrix,
#'   units by rows of the table).
#' @references
#'   Ditzen, J. (2021). Estimating long-run effects and the exponent of
#'   cross-sectional dependence: an update to xtdcce2. *The Stata Journal*,
#'   21(3), 687-707. \doi{10.1177/1536867X211045560}
#'
#'   Chudik, A., Mohaddes, K., Pesaran, M. H. and Raissi, M. (2016).
#'   Long-run effects in large heterogeneous panel data models with
#'   cross-sectionally correlated errors. In *Essays in Honor of Aman
#'   Ullah* (Advances in Econometrics, vol. 36), 85-135. Emerald.
#'   \doi{10.1108/S0731-905320160000036013}
#'
#'   Pesaran, M. H. and Smith, R. (1995). Estimating long-run
#'   relationships from dynamic heterogeneous panels. *Journal of
#'   Econometrics*, 68(1), 79-113. \doi{10.1016/0304-4076(94)01644-F}
#'
#'   Bailey, N., Kapetanios, G. and Pesaran, M. H. (2016). Exponent of
#'   cross-sectional dependence: estimation and inference. *Journal of
#'   Applied Econometrics*, 31(6), 929-960. \doi{10.1002/jae.2476}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' tt <- 30
#' d <- expand.grid(year = 1:tt, prov = paste0("p", 1:25))
#' f <- rnorm(tt)[d$year]
#' g <- rnorm(25, 1)[as.integer(substring(d$prov, 2))]
#' d$x <- g * f + rnorm(nrow(d))
#' d$xl <- ave(d$x, d$prov, FUN = function(v) c(NA, v[-length(v)]))
#' d$y <- 0
#' for (i in which(d$year > 1)) {
#'   d$y[i] <- 0.4 * d$y[i - 1] + 0.5 * d$x[i] + 0.1 * d$xl[i] +
#'     g[i] * f[i] + rnorm(1)
#' }
#' k <- d$year > 1
#' # CS-ARDL: theta is 0.6 over 0.6, that is 1
#' r <- ccepnl(d$y[k], d[k, c("x", "xl")], d$prov[k], d$year[k], ylag = 1)
#' lrcce(r, c("x", "xl"))
#' # CS-DL: x and its first difference; the coefficient of x is theta
#' d$dx <- d$x - d$xl
#' ccepnl(d$y[k], d[k, c("x", "dx")], d$prov[k], d$year[k], lags = 3)$mg
#' @export
lrcce <- function(object, x, ylag = NULL, level = 0.95) {
  f <- "lrcce"
  b <- .lrcb(object, f)
  a <- .lrcx(b, x, ylag, f)
  x <- a$x
  ylag <- a$ylag
  level <- .axlevel(level, f)
  ci <- function(s) match(s, colnames(b)) - 1
  storage.mode(b) <- "double"
  k <- .Call(C_clab_r_svk, "lrcek", list(
    b = b, xi = as.double(unlist(lapply(x, ci), use.names = FALSE)),
    xg = as.double(lengths(x)), yl = as.double(ci(ylag))
  ))
  if (k[["code"]] != 0) .ckstop(f, "a unit's lags of `y` sum to 1")
  u <- k[["u"]]
  dimnames(u) <- list(rownames(b), c(names(x), "phi"))
  se <- k[["se"]]
  tab <- .axtab(colnames(u), k[["est"]], se, level)
  names(tab)[names(tab) == "stat"] <- "z"
  attr(tab, "units") <- u
  tab
}

#' The unit estimates of lrcce()'s object, checked.
#' @noRd
.lrcb <- function(object, f) {
  b <- if (inherits(object, "ccepnl")) object[["bi"]] else object
  if (is.data.frame(b)) b <- as.matrix(b)
  if (!is.matrix(b) || !is.numeric(b) || is.null(colnames(b))) {
    .ckstop(f, "`object` must be a ccepnl fit or a matrix of unit %s",
            "estimates with named columns")
  }
  if (nrow(b) < 2L) .ckstop(f, "`object` needs two or more units")
  b
}

#' The terms x (a list, named by their first columns when unnamed) and
#' the lags of y (by default the columns L<k>.y) of lrcce(), checked
#' against the unit estimates b: list(x, ylag).
#' @noRd
.lrcx <- function(b, x, ylag, f) {
  if (!is.list(x)) x <- list(x)
  if (is.null(ylag)) ylag <- grep("^L[0-9]+\\.y$", colnames(b), value = TRUE)
  for (s in c(x, list(ylag))) {
    if (!is.character(s) || anyNA(s) || !all(s %in% colnames(b))) {
      .ckstop(f, "`x` and `ylag` must name columns of the unit estimates")
    }
  }
  if (is.null(names(x))) names(x) <- vapply(x, `[`, "", 1L)
  if (!length(ylag)) .ckstop(f, "the fit has no lags of `y`")
  list(x = x, ylag = ylag)
}
