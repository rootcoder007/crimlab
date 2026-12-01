#' Spatial regression: lag, error and combined models
#'
#' Fits the spatial lag model, the spatial error model, or both at once
#' (`"sac"`, one weights matrix \eqn{W} for both),
#' \deqn{y = \rho W y + X \beta + e, \qquad y = X \beta + u,\; u = \lambda
#'   W u + e, \qquad y = \rho W y + X \beta + u,\; u = \lambda W u + e,}{y
#'   = rho W y + X beta + e; y = X beta + u, u = lambda W u + e; y = rho W
#'   y + X beta + u, u = lambda W u + e,}
#' with \eqn{e \sim N(0, \sigma^2 I)}{e ~ N(0, sigma^2 I)}, by maximum
#' likelihood (Ord 1975; Anselin 1988): the likelihood is concentrated in
#' `rho` or `lambda` and maximised by Brent's method on `(-1 / m, 1 / m)`,
#' `m` the largest row sum of `W` (which bounds its spectral radius), with `log
#' |I - rho W|` from a dense LU factorisation, so the cost grows as `n^3` per
#' evaluation (at most 5000 units). The combined model is maximised over
#' both parameters by Nelder and Mead's simplex. Standard errors come from
#' the inverse of the expected information matrix (Anselin 1988, ch. 6);
#' these are the estimates of `spatialreg::lagsarlm()`,
#' `errorsarlm()` and `sacsarlm()`. `durbin = TRUE` adds the lags `W x` of
#' the varying columns (the spatial Durbin model, or the Durbin error
#' model). `method = "2sls"` fits the lag model by two-stage least squares
#' with the instruments `W x` and `W^2 x` (Kelejian and Prucha 1998), as
#' `spatialreg::stsls()` does, without a likelihood; its standard errors
#' divide the residual sum of squares by `n` less the coefficients.
#'
#' Notation: units \eqn{i = 1, \dots, n}{i = 1, ..., n}, \eqn{X} the
#' \eqn{n \times p}{n x p} design, \eqn{W} the weights. Algorithm: Brent's
#' minimiser on \eqn{(-1/m + 10^{-9}, 1/m - 10^{-9})}{(-1/m + 1e-9, 1/m -
#' 1e-9)} to a tolerance of \eqn{10^{-10}}{1e-10}; the combined model's
#' simplex stops when its points are within \eqn{10^{-11}}{1e-11} and
#' their values within \eqn{10^{-12}}{1e-12} relative; a maximum on the
#' boundary of the interval is not an interior estimate. Assumptions:
#' normal, homoskedastic errors; \eqn{W} known and exogenous; \eqn{I -
#' \rho W}{I - rho W} invertible; the model's form correct (a lag and an
#' error process are hard to tell apart).
#'
#' Next to each coefficient is ordinary least squares on the same columns
#' and its usual standard error: leaving out a real spatial lag biases
#' those coefficients, leaving out a spatial error leaves them unbiased but
#' their standard errors wrong. In a lag model a coefficient is not the
#' effect of its variable: see [spill()].
#'
#' @inheritParams cbatt
#' @param x The covariates: a numeric vector, matrix or data frame with
#'   one row per unit (no intercept column when `int = TRUE`).
#' @inheritParams gmoran
#' @param model `"lag"`, `"error"` or `"sac"` (default `"lag"`).
#' @param durbin `TRUE` to add the lagged covariates (default `FALSE`).
#' @param method `"ml"` or `"2sls"` (the lag model only). Default `"ml"`.
#' @param int `TRUE` to add an intercept (default `TRUE`).
#' @return A list of class `sarml`: `coef`, a data frame of `term` (the
#'   covariates, `lag.` before a lagged one, then `rho` and/or `lambda`),
#'   `est`, `se`, `z`, `p` (two-sided normal), `ols` and `olsse`; `fit`,
#'   a named vector: `loglik` and `aic` (`NaN` for two-stage least
#'   squares), `s2` (the error variance, the residual sum of squares over
#'   `n`), `llols` (the log-likelihood of ordinary least squares) and `n`;
#'   `vcov`, the covariance matrix of the coefficients, rows and columns for
#'   every covariate, `rho` and `lambda` (`NaN` for the one not in the
#'   model); `model`, `method`, `durbin`, `nlag` (the lagged covariates) and
#'   `w`.
#' @references Anselin, L. (1988). *Spatial Econometrics: Methods and
#'   Models*. Kluwer, Dordrecht. \doi{10.1007/978-94-015-7799-1}
#'
#'   Ord, K. (1975). Estimation methods for models of spatial interaction.
#'   *Journal of the American Statistical Association*, 70(349), 120-126.
#'   \doi{10.1080/01621459.1975.10480272}
#'
#'   Kelejian, H. H. and Prucha, I. R. (1998). A generalized spatial
#'   two-stage least squares procedure for estimating a spatial
#'   autoregressive model with autoregressive disturbances. *Journal of
#'   Real Estate Finance and Economics*, 17(1), 99-121.
#'   \doi{10.1023/A:1007707430416}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(80), y = runif(80))
#' w <- spwt(p, k = 5)
#' W <- matrix(0, 80, 80)
#' W[cbind(w$i, w$j)] <- w$w
#' x <- rnorm(80)
#' y <- solve(diag(80) - 0.5 * W, 1 + 2 * x + rnorm(80))
#' f <- sarml(y, x, w)
#' f
#' spill(f)
#' @export
sarml <- function(y, x, w, model = "lag", durbin = FALSE, method = "ml",
                  int = TRUE) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.numeric(x) && !is.logical(x)) {
    stop("sarml: `x` must be a numeric matrix, data frame or vector.",
         call. = FALSE)
  }
  if (is.null(dim(x))) x <- matrix(x, dimnames = list(NULL, "x"))
  .Call(C_clab_r_sarml, y, x, w, model, durbin, method, int)
}

#' @export
print.sarml <- function(x, ...) {
  f <- x[["fit"]]
  cat("sarml: ", x[["model"]], if (x[["durbin"]]) " Durbin", " model by ",
      x[["method"]], ", ", f[["n"]], " units", sep = "")
  if (x[["method"]] == "ml") {
    cat(", log-likelihood ", format(signif(f[["loglik"]], 6)), " (OLS ",
        format(signif(f[["llols"]], 6)), ")", sep = "")
  }
  cat("\n")
  print(x[["coef"]], row.names = FALSE)
  invisible(x)
}

#' Direct, indirect and total effects of a spatial lag model
#'
#' In a model with a spatial lag of the outcome,
#' \eqn{y = \rho W y + X \beta + W X \theta + e}{y = rho W y + X beta + W X
#' theta + e}, a change in covariate \eqn{k} at every unit moves the
#' outcomes by
#' \deqn{S_k = (I - \rho W)^{-1} (\beta_k I + \theta_k W):}{S_k = (I - rho
#'   W)^-1 (beta_k I + theta_k W):}
#' the direct effect is \eqn{\mathrm{tr}(S_k) / n}{tr(S_k) / n}, the total
#' \eqn{1^\top S_k 1 / n}{1' S_k 1 / n} (the mean row sum), and their
#' difference the indirect effect, the spillover to other units (LeSage
#' and Pace 2009). An analysis that reads `beta_k` alone can report "no
#' effect" where the effect is all spillover. With row-standardised
#' weights the total is \eqn{(\beta_k + \theta_k) / (1 - \rho)}{(beta_k +
#' theta_k) / (1 - rho)}, proved in Lean:
#' see `proof("spill")`. Standard errors are by the delta method in `rho`,
#' `beta_k` and `theta_k`, with the exact derivatives
#' \eqn{\partial (I - \rho W)^{-1} / \partial \rho = (I - \rho W)^{-1} W
#' (I - \rho W)^{-1}}{d (I - rho W)^-1 / d rho = (I - rho W)^-1 W (I - rho
#' W)^-1}. The effects
#' are those of
#' `spatialreg::impacts()`, which gives simulated rather than delta-method
#' standard errors. Notation: \eqn{n} units, \eqn{1} the vector of ones,
#' covariate \eqn{k}. Algorithm: one dense inverse of \eqn{I - \rho W}{I -
#' rho W}, \eqn{O(n^3)}{O(n^3)}. Assumptions: those of the fitted model;
#' the effects are of a change at every unit at once.
#'
#' @param fit A [sarml()] fit of a lag or combined model (`"lag"` or
#'   `"sac"`, with or without `durbin`); or `NULL` (the default), with `w`,
#'   `rho`, `b` (and `th`) given.
#' @inheritParams gmoran
#' @param rho Without `fit`: the spatial lag coefficient (default `NULL`;
#'   required then).
#' @param b Without `fit`: the coefficients of the covariates (named, or
#'   `x1`, `x2`, ...; default `NULL`, required then).
#' @param th `NULL` (the default) for no lagged covariates, or the
#'   coefficients of their lags, as many as `b`.
#' @return A data frame with one row per covariate: `term`, `direct`,
#'   `indirect`, `total` and their standard errors `sed`, `sei`, `set` (`NaN`
#'   without a fit).
#' @references LeSage, J. and Pace, R. K. (2009). *Introduction to Spatial
#'   Econometrics*. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9781420064254}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' p <- cbind(x = runif(40), y = runif(40))
#' w <- spwt(p, k = 4)
#' spill(w = w, rho = 0.4, b = c(gent = 0.1), th = 0.3)
#' @export
spill <- function(fit = NULL, w = NULL, rho = NULL, b = NULL, th = NULL) {
  if (is.null(fit)) {
    return(.spillx(w, rho, b, th))
  }
  if (!inherits(fit, "sarml") || !isTRUE(fit[["model"]] %in% c("lag", "sac"))) {
    stop("spill: `fit` must be a sarml() fit of a lag or combined model; ",
         "in an error model the coefficients are the effects.", call. = FALSE)
  }
  tm <- fit[["coef"]][["term"]]
  v <- fit[["vcov"]]
  nl <- fit[["nlag"]]
  lg <- if (nl > 0L) utils::tail(rownames(v)[seq_len(nrow(v) - 2L)], nl)
  xs <- setdiff(rownames(v)[seq_len(nrow(v) - 2L)], c("(Intercept)", lg))
  if (nl > 0L) xs <- sub("^lag[.]", "", lg)
  est <- stats::setNames(fit[["coef"]][["est"]], tm)
  id <- c("rho", xs, lg)
  .Call(C_clab_r_spill, fit[["w"]], est[["rho"]], unname(est[xs]),
        if (nl > 0L) unname(est[lg]), v[id, id], xs)
}

#' Global Moran's I with its inference
#'
#' Moran's (1950) I of values on units with spatial weights \eqn{w_{ij}}:
#' with \eqn{z_i = x_i - \bar x}{z_i = x_i - mean(x)} and
#' \eqn{S_0 = \sum_{ij} w_{ij}}{S0 = sum w_ij},
#' \deqn{I = \frac{n}{S_0} \frac{\sum_{ij} w_{ij} z_i z_j}{\sum_i z_i^2},}{I
#'   = n / S0 sum_ij w_ij z_i z_j / sum z_i^2,}
#' its expectation \eqn{-1 / (n - 1)} and its variance under normality and under
#' randomisation (Cliff and Ord 1981), the z statistics and their upper
#' normal tails (positive autocorrelation: neighbours alike), and, with
#' `nsim > 0`, the permutation p-value \eqn{(1 + \#\{I^* \ge I\}) /
#' (\mathrm{nsim} + 1)}{(1 + #{I* >= I}) / (nsim + 1)}, the
#' values shuffled over the units from `seed`. These are the statistics of
#' `spdep::moran.test()` and `spdep::moran.mc()`. Given a matrix or data
#' frame, each column is tested on the same weights: one row per category
#' or year, a sweep of a variable across a polygon surface. [lmorn()] gives
#' the local statistics, which add up to `S0 I` with row-standardised weights.
#'
#' The variances, with \eqn{S_1 = \tfrac12 \sum_{ij} (w_{ij} +
#' w_{ji})^2}{S1 = sum_ij (w_ij + w_ji)^2 / 2}, \eqn{S_2 = \sum_i (w_{i\cdot}
#' + w_{\cdot i})^2}{S2 = sum_i (w_i. + w_.i)^2} and \eqn{b_2 = n \sum_i
#' z_i^4 / (\sum_i z_i^2)^2}{b2 = n sum z^4 / (sum z^2)^2}, are
#' \deqn{V_N = \frac{n^2 S_1 - n S_2 + 3 S_0^2}{(n^2 - 1) S_0^2} - E^2,}{VN
#'   = (n^2 S1 - n S2 + 3 S0^2) / ((n^2 - 1) S0^2) - E^2,}
#' \deqn{V_R = \frac{n\{(n^2 - 3n + 3) S_1 - n S_2 + 3 S_0^2\} - b_2\{(n^2
#'   - n) S_1 - 2 n S_2 + 6 S_0^2\}}{(n - 1)(n - 2)(n - 3) S_0^2} - E^2,}{VR
#'   = (n ((n^2 - 3n + 3) S1 - n S2 + 3 S0^2) - b2 ((n^2 - n) S1 - 2 n S2
#'   + 6 S0^2)) / ((n - 1)(n - 2)(n - 3) S0^2) - E^2,}
#' \eqn{E = -1/(n-1)}{E = -1 / (n - 1)}, \eqn{z = (I - E) / \sqrt V}{z =
#' (I - E) / sqrt(V)}, \eqn{p = 1 - \Phi(z)}{p = 1 - Phi(z)}. Algorithm:
#' sums over the nonzero weights, one shuffle per permutation from
#' `seed`. Assumptions: under the null the values are
#' exchangeable over the units (randomisation) or independent normal.
#'
#' The expectation, variances and permutations treat `x` as raw values.
#' Residuals of a regression are not: their null moments depend on the
#' design, and they are not exchangeable over the units. On residuals,
#' `i` is still Moran's I, but `e`, the variances, the z statistics and
#' the p-values (`pperm` included) are approximate; [lmspd()] tests the
#' residuals of a least-squares fit with the moments of regression
#' residuals, and gives the Lagrange multiplier tests.
#'
#' @param x The values: finite numbers, one per unit; or a matrix or data
#'   frame with one column per variable.
#' @param w The weights: [spwt()]'s list, an spdep `listw` object, or an `n
#'   x n` matrix of weights from 0 (zero diagonal).
#' @inheritParams gstr
#' @inheritParams nnidx
#' @return A data frame with one row per variable: `var` (its name), `i`,
#'   `e`, `vn` and `vr`, `zn` and `zr`, `pn` and `pr`, `pperm` (`NaN`
#'   without permutations) and `s0` (the sum of the weights); `NA` but `s0`
#'   for a constant variable.
#' @references Moran, P. A. P. (1950). Notes on continuous stochastic
#'   phenomena. *Biometrika*, 37(1-2), 17-23. \doi{10.2307/2332142}
#'
#'   Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
#'   Applications*. Pion, London.
#'
#'   Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied
#'   Spatial Data Analysis with R*, 2nd ed., sec. 9.3. Springer.
#'   \doi{10.1007/978-1-4614-7618-4}
#'
#'   Laniyonu, A. (2018). Coffee shops and street stops: policing
#'   practices in gentrifying neighborhoods. *Urban Affairs Review*,
#'   54(5), 898-930. \doi{10.1177/1078087416689728} (Moran's I and robust
#'   Lagrange multiplier tests on the residuals of a least-squares fit of
#'   stops by census tract, which lead to spatial Durbin models).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(50), y = runif(50))
#' w <- spwt(p, k = 4)
#' gmoran(p[, 1] + rnorm(50, sd = 0.2), w, nsim = 99, seed = 1)
#' # a sweep over three yearly counts
#' gmoran(data.frame(y1 = rpois(50, 3), y2 = rpois(50, 3 + 4 * p[, 1]),
#'                   y3 = rpois(50, 9 * p[, 1])), w)
#' @export
gmoran <- function(x, w, nsim = 0, seed = NULL) {
  if (is.data.frame(x)) x <- as.matrix(x)
  .Call(C_clab_r_gmoran, x, w, nsim, seed)
}

#' Bivariate Moran's I
#'
#' Whether high values of one variable sit next to high values of another
#' (Wartenberg 1985): with \eqn{z^x}{zx} and \eqn{z^y}{zy} the centred
#' values,
#' \deqn{I_{xy} = \frac{n}{S_0} \frac{\sum_{ij} w_{ij} z^x_i z^y_j}{
#'   \sqrt{\sum_i (z^x_i)^2 \sum_i (z^y_i)^2}},}{I = n / S0 sum_ij w_ij zx_i
#'   zy_j / sqrt(sum zx^2 sum zy^2),}
#' which is Moran's I ([gmoran()]) when `y` is `x` (proved in
#' Lean: see `proof("bvmor")`) and, with row-standardised weights,
#' `spdep::moran_bv()`'s statistic. Inference is by permutation: `y`'s
#' values are shuffled over the units `nsim` times from `seed` while `x`
#' stays, so under the null its expectation is 0. The statistic mixes the
#' two variables' correlation at a unit with their spatial association; it
#' is not a test of spillover from `x` to `y`. Notation as in [gmoran()];
#' algorithm: \eqn{O(\text{nonzero weights})}{O(nonzero weights)} per
#' permutation; assumption: under the null `y` is exchangeable over the
#' units given `x`.
#'
#' @param x,y The two variables: finite numbers, one per unit, neither constant.
#' @param nsim The number of permutations: a whole number from 0 (default 999).
#' @inheritParams gmoran
#' @inheritParams gstr
#' @return A named numeric vector: `i`, `mean` and `sd` (of the permuted
#'   statistics), `z` (`(i - mean) / sd`), `p` (`(1 + #{I* >= I}) / (nsim +
#'   1)`) and `ptwo` (`(1 + min(#{I* >= I}, #{I* <=` `I})) / (nsim + 1)`);
#'   `NaN` without permutations.
#' @references Wartenberg, D. (1985). Multivariate spatial correlation: a
#'   method for exploratory geographical analysis. *Geographical Analysis*,
#'   17(4), 263-283. \doi{10.1111/j.1538-4632.1985.tb00849.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(60), y = runif(60))
#' a <- p[, 1] + rnorm(60, sd = 0.3)
#' b <- p[, 1] + rnorm(60, sd = 0.3)
#' bvmor(a, b, spwt(p, k = 5), nsim = 199, seed = 1)
#' @export
bvmor <- function(x, y, w, nsim = 999, seed = NULL) {
  .Call(C_clab_r_bvmor, x, y, w, nsim, seed)
}

#' spill() without a fit: the effects of the coefficients given.
#' @noRd
.spillx <- function(w, rho, b, th) {
  if (is.null(w) || is.null(rho) || is.null(b)) {
    stop("spill: give a sarml() fit, or `w`, `rho` and `b`.", call. = FALSE)
  }
  nm <- names(b)
  if (is.null(nm)) nm <- paste0("x", seq_along(b))
  .Call(C_clab_r_spill, w, rho, b, th, NULL, nm)
}
