#' Empirical semivariogram
#'
#' The classical estimator of Matheron (1963): half the mean squared
#' difference of the values over the pairs of points whose distance falls
#' in each of `nbins` equal bins of `(0, cutoff]` (the first bin closed at
#' 0). Bins without pairs are left out. The semivariogram describes how
#' dissimilar values become with distance and is the first step of
#' kriging, for example of the rates of a crime, a disease or a survey
#' outcome measured at places.
#'
#' In symbols, with \eqn{N(h)} the pairs \eqn{(i, j)} whose distance falls
#' in the bin centred at \eqn{h},
#' \deqn{\hat\gamma(h) = \frac{1}{2 |N(h)|} \sum_{(i,j) \in N(h)} (v_i -
#' v_j)^2.}{gamma(h) = (1 / (2 |N(h)|)) sum over N(h) of (v_i - v_j)^2.}
#' A semivariance that keeps rising with distance, as in the example,
#' points to a trend (see [trsurf()]) rather than to spatial dependence.
#'
#' @inheritParams cgstat
#' @section Setting and notation:
#' Points \eqn{s_i \in \mathbb{R}^2}{s_i in R^2}, \eqn{i = 1, \dots, n}{i =
#' 1, ..., n}, with values \eqn{v_i}; \eqn{h} a bin centre,
#' \eqn{N(h)} its pairs, \eqn{\hat\gamma(h)}{gamma(h)} the
#' semivariance.
#'
#' @section Algorithm:
#' Every pair once, \eqn{O(n^2)}; the bins of width `cutoff / nbins`.
#'
#' @section Assumptions:
#' Intrinsic stationarity and isotropy: \eqn{E(v_i - v_j) = 0}{E(v_i -
#' v_j) = 0} and \eqn{\mathrm{Var}(v_i - v_j) = 2\gamma(h_{ij})}{Var(v_i -
#' v_j) = 2 gamma(h_ij)} depending on the distance alone.
#'
#' @param v The values: finite numbers, one per point.
#' @param nbins The number of distance bins: one whole number from 1 to
#'   67108864 (2^26). Default `15`.
#' @param cutoff The largest distance used: `NULL` for a third of the
#'   largest distance between two points (the convention of gstat), or one
#'   positive number.
#' @return A data frame with one row per bin holding pairs: `dist` (the
#'   centre of the bin), `gamma` (the semivariance) and `np` (the number of
#'   pairs).
#' @references Matheron, G. (1963). Principles of geostatistics.
#'   *Economic Geology*, 58(8), 1246-1266. \doi{10.2113/gsecongeo.58.8.1246}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated values with a trend from west to east
#' set.seed(1)
#' p <- cbind(x = runif(60, 0, 10), y = runif(60, 0, 10))
#' v <- p[, 1] * 0.5 + rnorm(60, 0, 0.3)
#' vgemp(p, v = v)
#' @family geostatistics
#' @export
vgemp <- function(x, y = NULL, v, nbins = 15, cutoff = NULL) {
  .Call(C_clab_r_vgemp, x, y, v, nbins, cutoff)
}

#' Fit a variogram model by Gaussian maximum likelihood
#'
#' Fits the nugget, partial sill and range of a spherical, exponential or
#' Gaussian covariance model by maximising the Gaussian log-likelihood of
#' the values about their mean (Mardia and Marshall 1984). The search
#' is the Nelder-Mead simplex of R's `optim()` (at most 800 evaluations)
#' on the logarithms of the three parameters, from 0.1 and 0.9 of the
#' variance of the values and a quarter of the largest distance. The
#' covariance matrix gets `1e-8` of the variance on its diagonal so that
#' it stays positive definite.
#'
#' With nugget \eqn{c_0}, partial sill \eqn{c_1} and range \eqn{a}, the
#' semivariance at distance \eqn{h > 0} is \eqn{\gamma(h) = c_0 + c_1
#' s(h)}{gamma(h) = c0 + c1 s(h)} (0 at \eqn{h = 0}), with
#' \deqn{s(h) = \tfrac{3}{2}\tfrac{h}{a} - \tfrac{1}{2}\big(\tfrac{h}{a}\big)^3
#' \ (h < a),\ 1\ (h \ge a); \quad s(h) = 1 - e^{-h/a}; \quad s(h) = 1
#' - e^{-(h/a)^2}}{s(h) = 1.5 h / a - 0.5 (h / a)^3 for h < a, 1 beyond
#' (spherical); 1 - exp(-h / a) (exponential); 1 - exp(-(h / a)^2)
#' (Gaussian)}
#' for the spherical, exponential and Gaussian models; the covariance is
#' \eqn{c_0 + c_1 - \gamma(h)}{c0 + c1 - gamma(h)}. For the exponential
#' and Gaussian models `range` is a scale: \eqn{s(h)} reaches 0.95 (the
#' semivariance 95% of the way from the nugget to the sill) at about
#' \eqn{3a} and \eqn{\sqrt{3}\,a}{sqrt(3) a}.
#'
#' @inheritParams vgemp
#' @section Setting and notation:
#' As in [vgemp()]; \eqn{c_0}, \eqn{c_1}, \eqn{a} the nugget, partial sill
#' and range, \eqn{\mu}{mu} the constant mean (fixed at the mean of the
#' values, not estimated with the covariance), \eqn{\ell}{l} the Gaussian
#' log-likelihood.
#'
#' @section Assumptions:
#' A Gaussian, second-order stationary, isotropic process with the chosen
#' covariance family; the likelihood can have several local maxima, and
#' the simplex returns the one it reaches.
#'
#' @param model `"exponential"`, `"spherical"` or `"gaussian"`.
#'   Default `"exponential"`.
#' @return A list of class `vgfit`: `model`, `nugget`, `psill`, `range`,
#'   `loglik` (the log-likelihood without its constant term
#'   `-(n / 2) log(2 pi)`), `conv` (`TRUE`
#'   when the simplex converged) and `nfn` (the evaluations).
#' @references Mardia, K. V. and Marshall, R. J. (1984). Maximum likelihood
#'   estimation of models for residual covariance in spatial regression.
#'   *Biometrika*, 71(1), 135-146. \doi{10.1093/biomet/71.1.135}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(40, 0, 10), y = runif(40, 0, 10))
#' v <- p[, 1] * 0.5 + rnorm(40, 0, 0.3)
#' vgfit(p, v = v)
#' @family geostatistics
#' @export
vgfit <- function(x, y = NULL, v, model = "exponential") {
  .Call(C_clab_r_vgfit, x, y, v, model)
}

#' @export
print.vgfit <- function(x, ...) {
  cat(
    "vgfit: ",
    x[["model"]],
    " model by maximum likelihood",
    if (!x[["conv"]]) " (not converged)",
    "\n",
    sep = ""
  )
  print(unlist(x[c("nugget", "psill", "range", "loglik")]))
  invisible(x)
}

#' Ordinary kriging
#'
#' Predicts the values at new locations `at` by ordinary kriging: the
#' best linear unbiased predictor under a variogram model with an unknown
#' constant mean (Cressie 1993, sec. 3.2), with its kriging variance. The
#' variogram is `vgm`, a list such as [vgfit()] returns; without it, an
#' exponential model is fitted by weighted least squares to the 15-bin
#' [vgemp()] semivariogram with the weights `np / h^2` of Cressie (1985),
#' which is fast but rougher than [vgfit()].
#'
#' The prediction at \eqn{s_0} is \eqn{\hat Z(s_0) = \sum_i \lambda_i
#' Z(s_i)}{Z(s0) = sum_i l_i Z(s_i)}, the weights solving
#' \deqn{\sum_j \lambda_j \gamma(s_i - s_j) + m = \gamma(s_i - s_0), \quad
#' \sum_j \lambda_j = 1,}{sum_j l_j gamma(s_i - s_j) + m = gamma(s_i -
#' s0), sum_j l_j = 1,}
#' with \eqn{m} the Lagrange multiplier, and the kriging variance is
#' \eqn{\sigma^2(s_0) = \sum_i \lambda_i \gamma(s_i - s_0) + m}{sum_i l_i
#' gamma(s_i - s0) + m}. The variance assumes the variogram known: it
#' leaves out the error of estimating it.
#'
#' @inheritParams vgemp
#' @section Setting and notation:
#' Values \eqn{Z(s_i)} at points \eqn{s_i}, a prediction location
#' \eqn{s_0}, \eqn{\gamma}{gamma} the variogram, \eqn{\lambda_i}{l_i} the
#' weights, \eqn{m} the Lagrange multiplier, \eqn{\sigma^2(s_0)}{sigma2(s0)}
#' the kriging variance.
#'
#' @section Algorithm:
#' One \eqn{(n + 1)}{(n + 1)} by \eqn{(n + 1)}{(n + 1)} kriging system
#' factorised once and solved for every location (\eqn{O(n^3 + n^2
#' n_0)}{O(n^3 + n^2 n0)}); the default variogram by weighted least
#' squares on the 15-bin semivariogram.
#'
#' @section Assumptions:
#' Intrinsic stationarity with an unknown constant mean, and a known
#' variogram (its estimation error is not in the variance).
#'
#' @param at The prediction locations: a matrix or data frame of two
#'   coordinate columns, as `x`.
#' @param vgm `NULL` (the default) for the exponential model fitted by
#'   weighted least squares as described above, or a list with `model`
#'   (`"exponential"`, `"spherical"` or `"gaussian"`), `nugget`, `psill`
#'   (from 0) and `range` (positive).
#' @return A data frame with one row per prediction location: `pred` and
#'   `var` (the kriging variance, at least 0).
#' @references Cressie, N. (1985). Fitting variogram models by weighted
#'   least squares. *Mathematical Geology*, 17(5), 563-586.
#'   \doi{10.1007/BF01032109}
#'
#'   Cressie, N. (1993). *Statistics for Spatial Data*, revised edition.
#'   Wiley, New York. \doi{10.1002/9781119115151}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(60), y = runif(60))
#' v <- sin(3 * p[, 1]) + rnorm(60, sd = 0.1)
#' okrge(p, v = v, at = cbind(0.5, 0.5))
#' okrge(p, v = v, at = cbind(0.5, 0.5),
#'       vgm = list(model = "exponential", nugget = 0.01, psill = 0.3,
#'                  range = 0.4))
#' @family geostatistics
#' @export
okrge <- function(x, y = NULL, v, at, vgm = NULL) {
  .Call(C_clab_r_okrge, x, y, v, at, vgm)
}

#' Ordinary block kriging
#'
#' Predicts the mean value over each block (an area such as a district)
#' by ordinary kriging with point-to-block covariances averaged over the
#' block, `C(s_i, B) = (1 / |B|) int_B` `C(s_i, u) du`, under the exponential
#' covariance `(sill - nugget) exp(-h / range)`, plus `nugget` at distance
#' 0 (Schabenberger and Gotway 2005, ch. 4). A block is a box, given as a
#' 2 x 2 matrix of its lower and upper corners (rows) and integrated on a
#' regular grid of `round(sqrt(nq))^2` points, or a matrix of the points
#' that discretise it.
#'
#' @details
#' \strong{Setting.} Values \eqn{Z(s_1), \dots, Z(s_n)}{Z(s_1), ...,
#' Z(s_n)} at points \eqn{s_i \in \mathbb{R}^2}{s_i in R^2} (planar
#' coordinates, Euclidean distance \eqn{h}) follow \eqn{Z(s) = \mu +
#' \varepsilon(s)}{Z(s) = mu + e(s)} with \eqn{\mu}{mu} an unknown constant
#' and the isotropic covariance, known and not estimated,
#' \deqn{C(h) = c_1 e^{-h/a} + c_0 \mathbf{1}\{h = 0\}, \qquad c_0 =
#' \mathrm{nugget},\ c_1 = \mathrm{sill} - \mathrm{nugget},\ a =
#' \mathrm{range},}{C(h) = c1 exp(-h / a) + c0 [h = 0], c0 = nugget, c1 =
#' sill - nugget, a = range,}
#' so `sill` is the total variance \eqn{C(0)} and `range` a scale (the
#' correlation falls to \eqn{e^{-1}}{exp(-1)} at \eqn{h = a}). A block
#' \eqn{B} is represented by points \eqn{u_1, \dots, u_M}{u_1, ..., u_M}:
#' for a box with corners \eqn{(\ell_1, \ell_2)}{(l1, l2)} and
#' \eqn{(r_1, r_2)}, the \eqn{M = k^2}{M = k^2} points of the grid
#' \eqn{\ell + (i - \tfrac12)(r - \ell)/k}{l + (i - 1/2)(r - l) / k},
#' \eqn{i = 1, \dots, k}{i = 1, ..., k}, on each axis: the centres of
#' \eqn{k^2} equal cells (the midpoint rule), \eqn{k} the nearest whole
#' number to \eqn{\sqrt{nq}}{sqrt(nq)}; for \eqn{k = 1} the centre of the
#' box alone, which makes the result the ordinary kriging of that point.
#' (Before 0.1.0 the grid was `seq(l, r, length.out = k)`, corners
#' included and the lower corner alone for \eqn{k = 1}: results for boxes
#' differ from 0.0.4.) The estimand is the discretised
#' block mean \eqn{Z(B) = M^{-1} \sum_m Z(u_m)}{Z(B) = (1 / M) sum_m
#' Z(u_m)}.
#'
#' \strong{Predictor.} With \eqn{\mathbf{C} = [C(\lVert s_i - s_j
#' \rVert)]_{ij}}{C = [C(|s_i - s_j|)]}, the point-to-block covariances
#' \eqn{c_{B,i} = M^{-1} \sum_m C(\lVert s_i - u_m \rVert)}{c_B,i = (1 /
#' M) sum_m C(|s_i - u_m|)} and the block-to-block covariance
#' \eqn{\bar C_{BB} = M^{-2} \sum_m \sum_l C(\lVert u_m - u_l
#' \rVert)}{C_BB = (1 / M^2) sum_m sum_l C(|u_m - u_l|)} (the nugget
#' enters it through the \eqn{M} terms \eqn{m = l}, and enters
#' \eqn{c_{B,i}}{c_B,i} only where a data point coincides with a grid
#' point), the weights \eqn{\lambda}{lambda} and the Lagrange multiplier
#' \eqn{\kappa}{kappa} solve
#' \deqn{\begin{pmatrix} \mathbf{C} & \mathbf{1} \\ \mathbf{1}^\top & 0
#' \end{pmatrix} \begin{pmatrix} \lambda \\ \kappa \end{pmatrix} =
#' \begin{pmatrix} c_B \\ 1 \end{pmatrix},}{[C 1; 1' 0] [lambda; kappa] =
#' [c_B; 1],}
#' and
#' \deqn{\hat Z(B) = \lambda^\top Z, \qquad \sigma^2_B = \bar C_{BB} -
#' \lambda^\top c_B - \kappa, \qquad \mathrm{se} = \sqrt{\max(\sigma^2_B,
#' 0)}.}{Z(B) = lambda' Z, sigma2_B = C_BB - lambda' c_B - kappa, se =
#' sqrt(max(sigma2_B, 0)).}
#' \eqn{\sigma^2_B}{sigma2_B} is the minimised mean squared prediction
#' error \eqn{E[(\hat Z(B) - Z(B))^2]}{E[(Z(B)^ - Z(B))^2]} under the
#' model; it leaves out the error of choosing the covariance parameters.
#' No interval is formed; under Gaussianity \eqn{\hat Z(B) \pm
#' z_{1-\alpha/2}\,\mathrm{se}}{Z(B)^ +- z se} would be one.
#'
#' \strong{Algorithm.} One LU factorisation with partial pivoting of the
#' \eqn{(n + 1) \times (n + 1)}{(n + 1) x (n + 1)} system, solved for all
#' blocks at once: \eqn{O(n^3 + n N + \sum_b M_b^2)}{O(n^3 + n N + sum_b
#' M_b^2)} operations, \eqn{N} the points of all blocks. A singular
#' system (two data points at the same place with `nugget = 0`) is
#' refused.
#'
#' \strong{Relation to other software.} With a box discretised by
#' `nq = 16`, the results equal those of `gstat::krige()` with a block
#' given as the same \eqn{4 \times 4}{4 x 4} grid of points relative to the
#' centre of the box (tested on grids given to both as points) and `vgm(psill =
#' sill - nugget, "Exp", range, nugget)`;
#' gstat's `var1.var` is `se^2`.
#'
#' @inheritParams vgemp
#' @section Algorithm:
#' The covariance matrix of the points and the ordinary kriging system
#' factorised once; for each block its point-to-block and block-to-block
#' averages over the \eqn{M} points (\eqn{O(n M + M^2)}{O(n M + M^2)}),
#' then the predictor and variance. No iteration.
#'
#' @section Assumptions:
#' A second-order stationary, isotropic process with the given exponential
#' covariance (known, not estimated) and an unknown constant mean; the
#' block mean is that of the discretised block.
#'
#' @param blocks A list of blocks: each a 2 x 2 matrix (rows: lower and
#'   upper corner, columns: x and y), or a matrix of two columns of points.
#' @param nq The size of the grid of a box: one whole number from 1. A box
#'   is averaged over `round(sqrt(nq))^2` points (`nq` rounded to a square:
#'   10 gives 9). The points of all the blocks must be at most 67108864
#'   (2^26). Default `25`.
#' @param nugget,sill,range The covariance: `nugget` from 0, `sill` at least
#'   `nugget`, `range` positive. Defaults `sill = 1`, `range = 1`.
#' @return A data frame with one row per block: `est` (the kriged mean) and
#'   `se` (its kriging standard error).
#' @references Schabenberger, O. and Gotway, C. A. (2005). *Statistical
#'   Methods for Spatial Data Analysis*. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9781315275086}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(30), y = runif(30))
#' v <- p[, 1] + rnorm(30, sd = 0.1)
#' bkrig(p, v = v, blocks = list(rbind(c(0, 0), c(0.5, 0.5)),
#'                               rbind(c(0.5, 0.5), c(1, 1))),
#'       range = 0.3)
#' @family geostatistics
#' @export
bkrig <- function(
  x,
  y = NULL,
  v,
  blocks,
  nq = 25,
  nugget = 0,
  sill = 1,
  range = 1
) {
  .Call(C_clab_r_bkrig, x, y, v, blocks, nq, nugget, sill, range)
}

#' Leave-one-out cross-validation of ordinary kriging
#'
#' Predicts each value from all the others by ordinary kriging with the
#' exponential covariance of [bkrig()], and summarises the residuals by
#' the mean squared prediction error `MSPE = (1 / n) sum (Z(s_i) -`
#' `Z_-i(s_i))^2`, its root and the mean absolute error (Schabenberger and
#' Gotway 2005, ch. 4). Comparing it across covariance parameters chooses
#' among them.
#'
#' @details
#' The model and the covariance \eqn{C(h) = c_1 e^{-h/a} + c_0
#' \mathbf{1}\{h = 0\}}{C(h) = c1 exp(-h / a) + c0 [h = 0]} are those of
#' [bkrig()] (\eqn{c_0} = `nugget`, \eqn{c_1} = `sill - nugget`, \eqn{a} =
#' `range`). For each \eqn{i}, the ordinary kriging weights
#' \eqn{\lambda^{(-i)}}{lambda^(-i)} of the other \eqn{n - 1} points solve
#' \deqn{\begin{pmatrix} \mathbf{C}_{-i} & \mathbf{1} \\ \mathbf{1}^\top
#' & 0 \end{pmatrix} \begin{pmatrix} \lambda^{(-i)} \\ m \end{pmatrix} =
#' \begin{pmatrix} c_{-i}(s_i) \\ 1 \end{pmatrix},}{[C_-i 1; 1' 0]
#' [lambda; m] = [c_-i(s_i); 1],}
#' \eqn{\mathbf{C}_{-i}}{C_-i} the covariance matrix of the other points
#' and \eqn{c_{-i}(s_i)}{c_-i(s_i)} their covariances with \eqn{s_i}
#' (without the nugget unless a point coincides with \eqn{s_i}). Then
#' \deqn{r_i = Z(s_i) - \sum_{j \ne i} \lambda^{(-i)}_j Z(s_j), \quad
#' \mathrm{mspe} = \frac{1}{n}\sum_i r_i^2, \quad \mathrm{rmspe} =
#' \sqrt{\mathrm{mspe}}, \quad \mathrm{mae} = \frac{1}{n}\sum_i
#' |r_i|.}{r_i = Z(s_i) - sum_(j != i) lambda_j Z(s_j), mspe = (1 / n)
#' sum r_i^2, rmspe = sqrt(mspe), mae = (1 / n) sum |r_i|.}
#' Each of the \eqn{n} systems is solved afresh by LU with partial
#' pivoting, \eqn{O(n^4)} in all. The kriging variances are not returned,
#' so standardised residuals are not formed. At least 3 points are
#' needed; a singular system (two points at the same place with
#' `nugget = 0`) is refused. The residuals equal `residual` of
#' `gstat::krige.cv()` with `vgm(psill = sill - nugget, "Exp", range,
#' nugget)`.
#'
#' @inheritParams bkrig
#' @section Setting and notation:
#' As in [bkrig()]; \eqn{\hat Z_{-i}(s_i)}{Z_-i(s_i)} the ordinary kriging
#' prediction of \eqn{v_i} from the other \eqn{n - 1} values, \eqn{r_i =
#' v_i - \hat Z_{-i}(s_i)}{r_i = v_i - Z_-i(s_i)}; \eqn{\mathrm{mspe} =
#' n^{-1} \sum r_i^2}{mspe = mean r_i^2}, \eqn{\mathrm{rmspe} =
#' \sqrt{\mathrm{mspe}}}{rmspe = sqrt(mspe)}, \eqn{\mathrm{mae} = n^{-1}
#' \sum |r_i|}{mae = mean |r_i|}.
#'
#' @section Algorithm:
#' \eqn{n} ordinary kriging fits, each leaving one point out.
#'
#' @section Assumptions:
#' Those of [bkrig()]; the criterion compares covariance parameters on
#' the same data.
#'
#' @return A list of class `krigcv`: `mspe`, `rmspe`, `mae` and `resid` (the
#'   leave-one-out residuals).
#' @inherit bkrig references
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(30), y = runif(30))
#' krigcv(p, v = rnorm(30), range = 0.2)
#' @family geostatistics
#' @export
krigcv <- function(x, y = NULL, v, nugget = 0, sill = 1, range = 1) {
  .Call(C_clab_r_krigcv, x, y, v, nugget, sill, range)
}

#' @export
print.krigcv <- function(x, ...) {
  cat(
    "krigcv: leave-one-out kriging of ",
    length(x[["resid"]]),
    " values\n",
    sep = ""
  )
  print(unlist(x[c("mspe", "rmspe", "mae")]))
  invisible(x)
}

#' Polynomial trend surface
#'
#' Fits the mean of the values as a polynomial in the coordinates by
#' ordinary least squares, `mu(s) = sum_k beta_k f_k(s)`, the `f_k` the
#' monomials up to degree `order`: `1`; `x`, `y`; `x2`, `y2`, `xy`; `x3`,
#' `y3`, `x2y`, `xy2` (Schabenberger and Gotway 2005, ch. 2). The large-
#' scale trend is often removed this way before a variogram is fitted to
#' the residuals.
#'
#' @details
#' With \eqn{s_i = (x_i, y_i)} the raw coordinates (not centred or
#' scaled) and \eqn{F} the \eqn{n \times p}{n x p} matrix of the
#' monomials, \eqn{p = 1, 3, 6, 10} for `order` 0 to 3 (the complete
#' polynomial of that degree, columns in the order above), the model is
#' \eqn{v = F\beta + \varepsilon}{v = F beta + e},
#' \eqn{E\varepsilon = 0}{E e = 0}, \eqn{\mathrm{Var}\,\varepsilon =
#' \sigma^2 I}{Var e = sigma^2 I}, and
#' \deqn{\hat\beta = (F^\top F)^{-1} F^\top v, \quad \hat\sigma^2 =
#' \frac{\lVert v - F\hat\beta \rVert^2}{\max(n - p, 1)}, \quad
#' \mathrm{se}_j = \sqrt{\hat\sigma^2 [(F^\top F)^{-1}]_{jj}},}{beta =
#' (F'F)^-1 F'v, sigma2 = |v - F beta|^2 / max(n - p, 1), se_j =
#' sqrt(sigma2 [(F'F)^-1]_jj),}
#' \deqn{R^2 = 1 - \frac{\lVert v - F\hat\beta \rVert^2}{\sum_i (v_i -
#' \bar v)^2}}{R2 = 1 - RSS / sum (v_i - mean(v))^2}
#' (1 when the values are constant). These are the estimates, standard
#' errors and R-squared of `lm(v ~ x + y + I(x^2) + I(y^2) + I(x * y))`
#' for order 2. The standard errors assume independent errors of equal
#' variance: with spatially correlated residuals they are too small, and
#' [sglmx()] or [smixm()] model the correlation. No test or interval is
#' returned (`summary()` gives `est / se` as `z`). With \eqn{n = p} the
#' fit is exact and the standard errors are 0. Collinear monomials (for
#' example all points on a line) are refused. High orders on raw
#' coordinates far from the origin are ill-conditioned: centre the
#' coordinates first.
#'
#' @inheritParams vgemp
#' @section Setting and notation:
#' As above: \eqn{s_i = (x_i, y_i)}, \eqn{F}, \eqn{p}, \eqn{\beta}{beta},
#' \eqn{\sigma^2}{sigma^2}.
#'
#' @section Algorithm:
#' Least squares in closed form (normal equations, refused when
#' \eqn{F} is of lower rank).
#'
#' @param order The degree: 0, 1, 2 or 3. Default `2`.
#' @return A list of class `trsurf`: `coef` and `se` (named by monomial),
#'   `r2`, `order` and `n`. [summary()] gives the table of coefficients.
#' @inherit bkrig references
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(50), y = runif(50))
#' v <- 1 + 2 * p[, 1] - p[, 2]^2 + rnorm(50, sd = 0.1)
#' f <- trsurf(p, v = v)
#' f
#' summary(f)
#' @family geostatistics
#' @export
trsurf <- function(x, y = NULL, v, order = 2) {
  .Call(C_clab_r_trsurf, x, y, v, order)
}

#' @export
print.trsurf <- function(x, ...) {
  cat(
    "trsurf: trend surface of order ",
    x[["order"]],
    " on ",
    x[["n"]],
    " points, R-squared ",
    format(signif(x[["r2"]], 4)),
    "\n",
    sep = ""
  )
  print(x[["coef"]])
  invisible(x)
}

#' @export
summary.trsurf <- function(object, ...) .ctab(object[["coef"]], object[["se"]])

#' Spatial linear model by profile maximum likelihood
#'
#' The Gaussian spatial linear model `v = Z beta + delta + e`, `delta` a
#' Gaussian process with covariance `sigma2 exp(-h / phi)`, without a
#' nugget (Schabenberger and Gotway 2005, ch. 5). The range `phi` is found
#' by maximising the profile likelihood with Brent's method on `log(phi)`
#' over `[log(max(h / 100, 0.001)),` `log(max(3 h, 1))]`, `h` the largest
#' distance, as R's `optimize()` runs it; `beta` follows by generalised
#' least squares. The standard errors use `sigma2` estimated with `n - p`
#' degrees of freedom.
#'
#' @details
#' \strong{Model.} \eqn{v \sim N(Z\beta, \sigma^2 R_\phi)}{v ~ N(Z beta,
#' sigma2 R_phi)} with \eqn{(R_\phi)_{ij} = \exp(-h_{ij}/\phi) + 10^{-8}
#' \mathbf{1}\{i = j\}}{(R_phi)_ij = exp(-h_ij / phi) + 1e-8 [i = j]},
#' \eqn{h_{ij}} the Euclidean distance between points \eqn{i} and
#' \eqn{j} and \eqn{Z} of rank \eqn{p < n}. The \eqn{10^{-8}}{1e-8} keeps
#' \eqn{R_\phi}{R_phi} positive definite; there is no nugget otherwise.
#'
#' \strong{Estimator.} For fixed \eqn{\phi}{phi},
#' \deqn{\hat\beta(\phi) = (Z^\top R_\phi^{-1} Z)^{-1} Z^\top R_\phi^{-1}
#' v, \quad Q(\phi) = (v - Z\hat\beta)^\top R_\phi^{-1} (v -
#' Z\hat\beta),}{beta(phi) = (Z' R^-1 Z)^-1 Z' R^-1 v, Q(phi) = (v - Z
#' beta)' R^-1 (v - Z beta),}
#' and, with \eqn{\sigma^2}{sigma^2} profiled out at \eqn{Q/n}, the negative
#' profile log-likelihood
#' \deqn{-\ell_p(\phi) = \tfrac{1}{2}\big[n \log(2\pi Q(\phi)/n) + \log
#' |R_\phi| + n\big]}{-l(phi) = (1/2) [n log(2 pi Q / n) + log|R_phi| +
#' n]}
#' is minimised over \eqn{\log\phi \in [\log \max(h_{\max}/100, 10^{-3}),
#' \log \max(3 h_{\max}, 1)]}{log phi in [log max(hmax / 100, 0.001), log
#' max(3 hmax, 1)]} by Brent's golden-section and parabolic search with
#' tolerance \eqn{\epsilon^{1/4}}{eps^(1/4)} on \eqn{\log\phi}{log phi},
#' \eqn{\epsilon}{eps} the double precision machine epsilon (the default
#' of `optimize()`). The search finds a local minimum in that interval;
#' a maximum outside it is returned at the end point without warning.
#' Each evaluation costs a Cholesky factorisation, \eqn{O(n^3)}.
#'
#' \strong{Variance.} Returned are \eqn{\hat\phi}{phi}, \eqn{\hat\beta =
#' \hat\beta(\hat\phi)}{beta = beta(phi)},
#' \deqn{\hat\sigma^2 = \frac{Q(\hat\phi)}{n - p}, \qquad
#' \mathrm{se}(\hat\beta_j) = \sqrt{\hat\sigma^2\,[(Z^\top
#' R_{\hat\phi}^{-1} Z)^{-1}]_{jj}},}{sigma2 = Q(phi) / (n - p), se_j =
#' sqrt(sigma2 [(Z' R^-1 Z)^-1]_jj),}
#' so `sigma2` is not the maximum likelihood value \eqn{Q/n}; the
#' standard errors treat \eqn{\phi}{phi} as known. `summary()` gives the
#' Wald ratio `z = est / se`; no p-value or interval is returned
#' (\eqn{z} is approximately standard normal for large \eqn{n}).
#'
#' \strong{Relation to other software.} The estimates of \eqn{\beta}{beta} and
#' \eqn{\phi}{phi} agree with `geoR::likfit()` with the nugget fixed at 0 to
#' the tolerance of the two optimisers, and its \eqn{\hat\sigma^2}{sigma2}
#' is `sigma2 * (n - p) / n`. For a nugget, use [smixm()].
#'
#' @inheritParams vgemp
#' @section Setting and notation:
#' Points \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{v_i},
#' design rows \eqn{z_i} (\eqn{Z}, rank \eqn{p}), distances
#' \eqn{h_{ij}}{h_ij}; \eqn{\beta}{beta}, \eqn{\sigma^2}{sigma2},
#' \eqn{\phi}{phi} as above.
#'
#' @section Assumptions:
#' A Gaussian process with exponential covariance and no nugget, isotropic
#' and stationary; the standard errors treat \eqn{\phi}{phi} as known and
#' are large-sample.
#'
#' @param v The outcome: finite numbers, one per point.
#' @param z The design: `NULL` for an intercept alone, or a numeric matrix
#'   (or vector, or data frame) with one row per point; an intercept is
#'   not added.
#' @return A list of class `sglmx`: `coef`, `se`, `sigma2`, `phi`, `tau2`
#'   (the nugget, 0) and `n`. [summary()] gives the table of coefficients.
#' @inherit bkrig references
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(40), y = runif(40))
#' z <- cbind(1, p[, 1])
#' sglmx(1 + 2 * p[, 1] + rnorm(40, sd = 0.2), z, p)
#' @family geostatistics
#' @export
sglmx <- function(v, z = NULL, x, y = NULL) {
  if (is.data.frame(z)) {
    z <- as.matrix(z)
  }
  .Call(C_clab_r_sglmx, v, z, x, y)
}

#' @export
print.sglmx <- function(x, ...) {
  cat(
    "sglmx: spatial linear model, exponential covariance, ",
    x[["n"]],
    " points\n",
    sep = ""
  )
  print(c(x[["coef"]], sigma2 = x[["sigma2"]], phi = x[["phi"]]))
  invisible(x)
}

#' @export
summary.sglmx <- function(object, ...) .ctab(object[["coef"]], object[["se"]])

#' Spatial linear mixed model by REML
#'
#' The model `v = Z beta + delta + e`, `delta ~ N(0, sigma2 R_phi)` with the
#' exponential correlation `R_phi = exp(-h / phi)` and a nugget `e ~ N(0,
#' tau2 I)`, `tau2 = nu sigma2`, by restricted maximum likelihood
#' (Patterson and Thompson 1971; Schabenberger and Gotway 2005, ch. 5). The
#' search is R's Nelder-Mead (`optim()`, 400 evaluations, relative
#' tolerance `1e-6`) on `(log phi, log nu)` from `(log(h / 3), log(0.1))`,
#' `h` the largest distance (at least 1).
#'
#' @details
#' \strong{Model.} \eqn{v \sim N(Z\beta, \sigma^2 V_\theta)}{v ~ N(Z
#' beta, sigma2 V)}, \eqn{V_\theta = R_\phi + \nu I}{V = R_phi + nu I},
#' \eqn{(R_\phi)_{ij} = \exp(-h_{ij}/\phi)}{(R_phi)_ij = exp(-h_ij /
#' phi)}, \eqn{h_{ij}} the Euclidean distance, \eqn{\theta = (\phi,
#' \nu)}{theta = (phi, nu)}, \eqn{Z} of rank \eqn{p < n}. So the partial
#' sill is \eqn{\sigma^2}{sigma2}, the nugget \eqn{\tau^2 = \nu
#' \sigma^2}{tau2 = nu sigma2} and the total sill \eqn{\sigma^2 +
#' \tau^2}{sigma2 + tau2}; `phi` is a scale, as in [sglmx()].
#'
#' \strong{Estimator.} For fixed \eqn{\theta}{theta}, \eqn{\hat\beta(\theta) =
#' (Z^\top V^{-1} Z)^{-1} Z^\top V^{-1} v}{beta(theta) = (Z' V^-1 Z)^-1 Z'
#' V^-1 v}, \eqn{Q(\theta) = (v - Z\hat\beta)^\top V^{-1} (v -
#' Z\hat\beta)}{Q = (v - Z beta)' V^-1 (v - Z beta)} and
#' \eqn{\hat\sigma^2(\theta) = Q/(n - p)}{sigma2(theta) = Q / (n - p)},
#' the restricted (residual) maximum likelihood value. The objective is
#' the negative restricted log-likelihood with \eqn{\sigma^2}{sigma^2} profiled
#' out, up to the constant \eqn{-\tfrac12 \log|Z^\top Z|}{-(1/2)
#' log|Z'Z|}:
#' \deqn{-\ell_R(\theta) = \tfrac{1}{2}\big[\log|V_\theta| + \log|Z^\top
#' V_\theta^{-1} Z| + (n - p)\log(2\pi\hat\sigma^2(\theta)) + (n -
#' p)\big].}{-l_R(theta) = (1/2) [log|V| + log|Z' V^-1 Z| + (n - p)
#' log(2 pi sigma2(theta)) + (n - p)].}
#' It is minimised over \eqn{(\log\phi, \log\nu)}{(log phi, log nu)} by
#' the Nelder-Mead simplex of `optim()` (reflection 1, contraction 0.5,
#' expansion 2; first simplex step \eqn{0.1 \max_j |\theta_j|}{0.1 max
#' |theta_j|}) from \eqn{(\log(h_{\max}/3), \log 0.1)}{(log(hmax / 3),
#' log 0.1)}, \eqn{h_{\max}}{hmax} the largest distance or 1 if smaller.
#' It stops when the spread of the function values over the simplex is at
#' most \eqn{10^{-6}(|f_0| + 10^{-6})}{1e-6 (|f0| + 1e-6)}, \eqn{f_0}{f0}
#' the value at the start, as `optim()` does (`conv = TRUE`),
#' or after 400 evaluations or a shrink that fails to reduce the simplex
#' (`conv = FALSE`: the best point found is still returned). A
#' \eqn{\theta}{theta} at which \eqn{V} is not numerically positive
#' definite, or \eqn{\hat\sigma^2 \le \sqrt{\epsilon}\max(1,
#' \lVert L^{-1} v \rVert^2 / n)}{sigma2 <= sqrt(eps) max(1, |L^-1 v|^2 /
#' n)} (\eqn{L} the Cholesky factor of \eqn{V}), is given the value
#' \eqn{10^{12}}{1e12}. Each evaluation is \eqn{O(n^3)}.
#'
#' \strong{Variance.} At \eqn{\hat\theta}{theta},
#' \deqn{\mathrm{se}(\hat\beta_j) = \sqrt{\hat\sigma^2 [(Z^\top
#' V_{\hat\theta}^{-1} Z)^{-1}]_{jj}},}{se_j = sqrt(sigma2 [(Z' V^-1
#' Z)^-1]_jj),}
#' which treats \eqn{\theta}{theta} as known (no Kenward-Roger or similar
#' correction). `summary()` gives the Wald ratio `z = est / se`; no
#' p-value, interval, likelihood or standard error of
#' \eqn{\hat\theta}{theta} is returned.
#'
#' \strong{Relation to other software.} The estimates agree with the REML
#' fit of `geoR::likfit(lik.method = "REML")` with an exponential
#' covariance and an estimated nugget to the tolerance of the two
#' optimisers (`tau2 / sigma2` is geoR's relative nugget).
#'
#' @inheritParams sglmx
#' @section Setting and notation:
#' As in [sglmx()], with the nugget ratio \eqn{\nu}{nu}, \eqn{\tau^2 = \nu
#' \sigma^2}{tau2 = nu sigma2} and \eqn{\theta = (\phi, \nu)}{theta = (phi,
#' nu)}.
#'
#' @section Assumptions:
#' A Gaussian process with exponential covariance plus independent
#' measurement error, isotropic and stationary; REML treats \eqn{\theta}{theta}
#' as known in the standard errors.
#'
#' @return A list of class `smixm`: `coef`, `se`, `sigma2`, `tau2`, `phi`,
#'   `conv` and `n`. [summary()] gives the table of coefficients.
#' @references Patterson, H. D. and Thompson, R. (1971). Recovery of
#'   inter-block information when block sizes are unequal. *Biometrika*,
#'   58(3), 545-554. \doi{10.1093/biomet/58.3.545}
#'
#'   Schabenberger, O. and Gotway, C. A. (2005). *Statistical Methods for
#'   Spatial Data Analysis*. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9781315275086}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = runif(40), y = runif(40))
#' smixm(1 + 2 * p[, 1] + rnorm(40, sd = 0.3), cbind(1, p[, 1]), p)
#' @family geostatistics
#' @export
smixm <- function(v, z = NULL, x, y = NULL) {
  if (is.data.frame(z)) {
    z <- as.matrix(z)
  }
  .Call(C_clab_r_smixm, v, z, x, y)
}

#' @export
print.smixm <- function(x, ...) {
  cat(
    "smixm: spatial linear mixed model by REML, ",
    x[["n"]],
    " points",
    if (!x[["conv"]]) " (not converged)",
    "\n",
    sep = ""
  )
  print(c(
    x[["coef"]],
    sigma2 = x[["sigma2"]],
    tau2 = x[["tau2"]],
    phi = x[["phi"]]
  ))
  invisible(x)
}

#' @export
summary.smixm <- function(object, ...) .ctab(object[["coef"]], object[["se"]])

#' A spatial data object
#'
#' Holds points with their attributes and their coordinate reference
#' system: the coordinates come from two columns of a data frame, the
#' other columns are kept as attributes. The system is an EPSG code, never
#' a PROJ string: 4326 (WGS 84 longitude and latitude, in degrees), 3857
#' (Web Mercator, in metres) or another code, taken to be in metres.
#' [spxy()] returns the coordinates, [crsof()] the system, [lfspec()] the
#' specification of a web map and [spsamp()] a sample of the points.
#'
#' @param data A data frame holding the coordinate columns and any
#'   attributes.
#' @param coords The names of the two coordinate columns: x (or longitude)
#'   first (default `c("lon", "lat")`).
#' @param crs The EPSG code: one positive whole number (default 4326). It
#'   is recorded, not checked against a registry, and nothing is
#'   reprojected.
#' @return A list of class `spobj`: `coords` (a numeric two-column matrix,
#'   columns named by `coords`, no row names; every value finite, else an
#'   error), `data` (a data frame of the other columns, in their order),
#'   `cnames` (character, `coords`), `crs` (the code as given), `units`
#'   (`"degrees"` for 4326, `"metres"` for every other code) and `n`
#'   (integer, the number of points).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(lon = c(-79.4, -79.3), lat = c(43.6, 43.7), v = c(1, 2))
#' s <- spobj(d, c("lon", "lat"))
#' s
#' format(s)
#' summary(s)
#' @family geostatistics
#' @export
spobj <- function(data, coords = c("lon", "lat"), crs = 4326) {
  .spargs(data, coords, crs)
  xy <- as.matrix(data[coords])
  if (!is.numeric(xy) || !all(is.finite(xy))) {
    stop("spobj: the coordinates must be finite numbers.", call. = FALSE)
  }
  storage.mode(xy) <- "double"
  rownames(xy) <- NULL
  structure(
    list(
      coords = xy,
      data = data[setdiff(names(data), coords)],
      cnames = coords,
      crs = crs,
      units = if (crs == 4326) "degrees" else "metres",
      n = nrow(xy)
    ),
    class = "spobj"
  )
}

#' @export
format.spobj <- function(x, ...) {
  sprintf(
    "spobj: %d points, EPSG:%s (%s)",
    x[["n"]],
    format(x[["crs"]]),
    x[["units"]]
  )
}

#' @export
print.spobj <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  invisible(x)
}

#' @export
summary.spobj <- function(object, ...) {
  xy <- object[["coords"]]
  data.frame(
    coord = object[["cnames"]],
    min = apply(xy, 2L, min),
    max = apply(xy, 2L, max),
    row.names = NULL
  )
}

#' The coordinates of a spatial data object
#'
#' @param x A [spobj()] object.
#' @return The numeric two-column matrix of coordinates (`x$coords`), in
#'   the units of `x$crs`, its columns named by the coordinate columns, no
#'   row names; an error when `x` is not a `spobj`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' spxy(spobj(data.frame(lon = 1:3, lat = 1:3)))
#' @family geostatistics
#' @export
spxy <- function(x) {
  .isobj(x, "spxy")
  x[["coords"]]
}

#' The coordinate reference system of a spatial data object
#'
#' Gives the system as its EPSG code and a label in the style of WKT2,
#' never as a PROJ string. The label is not a full WKT2 definition: it is
#' `GEOGCRS["WGS 84", EPSG:4326]` for 4326,
#' `PROJCRS["WGS 84 / Pseudo-Mercator", EPSG:3857]` for 3857 and
#' `EPSG:<code>` for any other code.
#'
#' @inheritParams spxy
#' @return A list: `epsg` (the numeric code of `x`) and `wkt` (one string,
#'   the label above).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' crsof(spobj(data.frame(lon = 1, lat = 1)))
#' @family geostatistics
#' @export
crsof <- function(x) {
  .isobj(x, "crsof")
  if (!is.numeric(x[["crs"]]) || length(x[["crs"]]) != 1L) {
    .ckstop("crsof", "`x$crs` must be one EPSG code")
  }
  wkt <- switch(
    as.character(x[["crs"]]),
    "4326" = "GEOGCRS[\"WGS 84\", EPSG:4326]",
    "3857" = "PROJCRS[\"WGS 84 / Pseudo-Mercator\", EPSG:3857]",
    sprintf("EPSG:%s", x[["crs"]])
  )
  list(epsg = x[["crs"]], wkt = wkt)
}

#' The specification of a web map
#'
#' Describes an interactive map of the points as data, for a mapping
#' library to draw: the tile provider, the centre (the mean longitude and
#' latitude), a zoom level and the points in longitude and latitude. Web
#' Mercator coordinates (EPSG:3857) are taken back to longitude and
#' latitude by the inverse of the spherical Mercator projection.
#' Nothing is drawn or fetched.
#'
#' @details
#' Only EPSG:4326 and EPSG:3857 are accepted (any other code is an error).
#' For 3857, with \eqn{R = 6378137} m and \eqn{(x, y)} in metres,
#' \deqn{\lambda = \frac{180}{\pi}\,\frac{x}{R}, \qquad
#'   \varphi = \frac{180}{\pi}\left(2\arctan e^{y/R} - \frac{\pi}{2}
#'   \right)}{lon = (180 / pi) x / R, lat = (180 / pi) (2 atan(exp(y / R))
#'   - pi / 2)}
#' in degrees; 4326 coordinates are copied. The centre is the arithmetic
#' mean of the \eqn{n} longitudes and of the \eqn{n} latitudes,
#' \eqn{(\bar\lambda, \bar\varphi)}{(mean lon, mean lat)}, not a geodesic
#' centroid (points either side of the antimeridian give a centre far from
#' both). The zoom is always 8 and the provider always
#' `"OpenStreetMap"`: neither is fitted to the points.
#'
#' @inheritParams spxy
#' @section Setting and notation:
#' \eqn{(x, y)} planar coordinates in metres (EPSG:3857), \eqn{R} the
#' sphere's radius, \eqn{\lambda}{lon}, \eqn{\varphi}{lat} longitude and
#' latitude in degrees.
#'
#' @section Algorithm:
#' The closed forms above, point by point; the mean of each coordinate.
#'
#' @section Assumptions:
#' Coordinates in EPSG:4326 or the spherical Web Mercator of EPSG:3857.
#'
#' @return A list: `provider` (`"OpenStreetMap"`), `interactive` (`TRUE`),
#'   `center` (a numeric vector named `lon`, `lat`, in degrees), `zoom`
#'   (integer, 8) and `points` (a numeric \eqn{n \times 2}{n x 2} matrix
#'   with columns `lon` and `lat`, in degrees).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lfspec(spobj(data.frame(lon = c(-79.4, -79.3), lat = c(43.6, 43.7))))
#' @family geostatistics
#' @export
lfspec <- function(x) {
  .Call(C_clab_r_lfspec, x)
}

#' Sample points, by local density or uniformly
#'
#' Draws `size` of the points without replacement. With `dens = TRUE` each
#' draw picks a point with probability proportional to its local density
#' `sum_j exp(-(d_ij / b)^2)`, `b` the median distance between points
#' (great-circle distance for EPSG:4326), so that dense areas are sampled
#' more; otherwise every point is equally likely.
#'
#' @details
#' With \eqn{d_{ij}} the distance between points \eqn{i} and \eqn{j}
#' (Euclidean in the units of the coordinates; for EPSG:4326 the
#' haversine distance on a sphere of radius 6371008.8 m) and \eqn{b} the
#' median of the positive \eqn{d_{ij}}, the density weight and its
#' normalised form are
#' \deqn{w_i = \sum_{j=1}^{n} \exp\{-(d_{ij}/b)^2\}, \qquad p_i =
#' \frac{w_i}{\sum_k w_k},}{w_i = sum_j exp(-(d_ij / b)^2), p_i = w_i /
#' sum_k w_k,}
#' the sum including \eqn{j = i} (a term 1); `dens = FALSE` gives
#' \eqn{p_i = 1/n}{p_i = 1 / n}. The draws are sequential without
#' replacement: at draw \eqn{r}, unit \eqn{i} not yet drawn is chosen
#' with probability \eqn{p_i / \sum_{k \in U_r} p_k}{p_i / sum over the
#' units left of p_k}, \eqn{U_r} the units left (successive sampling).
#' The attribute `prob` is \eqn{p}, the probability at the first draw
#' only: the inclusion probabilities of a sample of `size` > 1 are not
#' proportional to \eqn{p} and are not computed, so the sample is not a
#' probability-proportional-to-size design with known inclusion
#' probabilities. The draws come from the package's own generator seeded
#' by `seed`; they are the same on every platform for the same seed,
#' and R's random number state is used only to draw a seed when `seed`
#' is `NULL`. Points that all coincide (no positive distance) are
#' refused; \eqn{O(n^2)} time and memory.
#' This is a heuristic of this package that combines a Gaussian kernel
#' density with sequential unequal-probability sampling; no source
#' defining this rule was found, and none is cited for it.
#'
#' @inheritParams spxy
#' @section Setting and notation:
#' Points \eqn{i = 1, \dots, n}{i = 1, ..., n}, distances \eqn{d_{ij}}{d_ij},
#' \eqn{b}, \eqn{w_i}, \eqn{p_i} and the units left \eqn{U_r} as above.
#'
#' @section Algorithm:
#' The \eqn{n} by \eqn{n} distances (\eqn{O(n^2)}), the weights, then
#' `size` sequential draws, each from one uniform of the package's
#' generator.
#'
#' @section Assumptions:
#' None for the draw; the weights are a heuristic for density, with the
#' median distance as a fixed bandwidth, and the sample is not a design
#' with known inclusion probabilities (see above).
#'
#' @param size The number of points: one whole number from 0 to the number
#'   of points.
#' @param dens `TRUE` to sample by local density. Default `TRUE`.
#' @param seed `NULL` (a seed drawn from R's generator, so that
#'   `set.seed()` fixes the draws) or one whole number from 0.
#' @return An integer vector of row numbers, with the attribute `prob`, the
#'   probability of each point at the first draw.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- spobj(expand.grid(lon = 1:5, lat = 1:5))
#' spsamp(s, 5, seed = 1)
#' @family geostatistics
#' @export
spsamp <- function(x, size, dens = TRUE, seed = NULL) {
  .Call(C_clab_r_spsamp, x, size, dens, seed)
}

#' the coefficient table of a fit
#' @noRd
.ctab <- function(b, s) {
  data.frame(
    term = names(b),
    est = unname(b),
    se = unname(s),
    z = unname(b / s)
  )
}

#' The arguments of spobj() checked.
#' @noRd
.spargs <- function(data, coords, crs) {
  if (!is.data.frame(data)) {
    stop("spobj: `data` must be a data frame.", call. = FALSE)
  }
  if (
    !is.character(coords) ||
      length(coords) != 2L ||
      anyNA(coords) ||
      !all(coords %in% names(data))
  ) {
    stop("spobj: `coords` must name two columns of `data`.", call. = FALSE)
  }
  if (
    !is.numeric(crs) ||
      length(crs) != 1L ||
      is.na(crs) ||
      crs != round(crs) ||
      crs < 1
  ) {
    stop("spobj: `crs` must be one EPSG code, a whole number.", call. = FALSE)
  }
}

#' Refuses anything that is not the object spobj() returns.
#' @noRd
.isobj <- function(x, f) {
  if (!inherits(x, "spobj")) {
    stop(f, ": `x` must be the object spobj() returns.", call. = FALSE)
  }
}
