#' Conditional simulation of a Gaussian random field
#'
#' Draws realisations of a Gaussian random field at target locations that
#' honour the observed values, by conditioning an unconditional simulation
#' on the data through kriging (Schabenberger and Gotway 2005, sec. 7.2.2):
#' the spread of the draws shows the uncertainty a single kriged map
#' hides, and functions of the field (the area above a threshold) can be
#' computed on each draw.
#'
#' @section Setting and notation:
#' Data \eqn{Z(s_1), \dots, Z(s_n)}{Z(s_1), ..., Z(s_n)} at locations
#' \eqn{s_i}{s_i}; targets \eqn{s_{n+1}, \dots, s_{n+m}}{s_(n+1), ...,
#' s_(n+m)}. The field is second-order stationary and isotropic with
#' covariance \eqn{C(h) = c_1 \rho(h/a) + c_0 1\{h = 0\}}{C(h) = c1
#' rho(h / a) + c0 1(h = 0)} from the variogram `vgm` of [vgfit()]
#' (nugget \eqn{c_0}{c0}, partial sill \eqn{c_1}{c1}, range \eqn{a}{a}):
#' \eqn{\rho(r) = e^{-r}}{rho(r) = exp(-r)} (exponential), \eqn{1 - 1.5 r +
#' 0.5 r^3}{1 - 1.5 r + 0.5 r^3} for \eqn{r < 1}{r < 1} and 0 beyond
#' (spherical), \eqn{e^{-r^2}}{exp(-r^2)} (Gaussian). The nugget is put on
#' the diagonal only (a measurement error or micro-scale term attached to
#' each listed point).
#'
#' @section Estimator:
#' Let \eqn{K}{K} be the covariance of all \eqn{N = n + m}{N = n + m}
#' points and \eqn{K = R^\top R}{K = R'R} its Cholesky factorisation. An
#' unconditional draw is \eqn{S = R^\top e}{S = R' e}, \eqn{e \sim
#' N(0, I_N)}{e ~ N(0, I)} (sec. 7.1). With \eqn{p(s_0; W)}{p(s0; W)} the
#' kriging predictor of \eqn{W(s_0)}{W(s0)} from \eqn{W(s_1), \dots,
#' W(s_n)}{W(s_1), ..., W(s_n)}, the conditional draw is (eq. 7.1)
#' \deqn{Z_c(s_0) = p(s_0; Z) + S(s_0) - p(s_0; S_n).}{Zc(s0) = p(s0; Z) +
#'   S(s0) - p(s0; S_n).}
#' Simple kriging (`krig = "simple"`, known mean \eqn{\mu}{mu}):
#' \eqn{p(s_0; Z) = \mu + \lambda^\top (Z - \mu 1)}{p = mu + lambda'(Z -
#' mu)} with \eqn{C_n \lambda = c_0}{C lambda = c} (and \eqn{p(s_0; S_n) =
#' \lambda^\top S_n}{lambda' S_n} for the zero-mean draw); then the draws
#' have exactly the conditional distribution of the field given the data,
#' mean \eqn{p(s_0; Z)}{p} and variance \eqn{\sigma^2 - \lambda^\top
#' c}{sigma^2 - lambda' c}, \eqn{\sigma^2 = c_0 + c_1}{sigma^2 = c0 + c1}.
#' Ordinary kriging (`krig = "ordinary"`, unknown constant mean):
#' \eqn{[C_n\ 1; 1^\top\ 0][\lambda; \mu_L] = [c; 1]}{[C 1; 1' 0][lambda;
#' muL] = [c; 1]}, \eqn{p = \lambda^\top Z}{p = lambda' Z}, kriging
#' variance \eqn{\sigma^2 - \lambda^\top c - \mu_L}{sigma^2 - lambda' c -
#' muL}; the draws then also carry the uncertainty of the mean. `pred` and
#' `var` are the kriging predictor and variance at the targets; the mean
#' and variance of the draws approach them as `nsim` grows.
#'
#' @section Algorithm:
#' One Cholesky factorisation (\eqn{O(N^3)}{O(N^3)}, \eqn{N \le 4000}{N <=
#' 4000}), one LU solve of the kriging system for all targets, then per
#' draw \eqn{N}{N} normal deviates drawn as R's `rnorm()` draws them after
#' `set.seed(seed)`, and \eqn{O(N^2 + nm)}{O(N^2 + n m)}. The draws are
#' reproducible across languages for a given seed.
#'
#' @section Assumptions and failure cases:
#' Gaussianity, stationarity and a known covariance: the variogram is
#' taken as true, so its estimation uncertainty is not in the draws (a
#' Bayesian treatment would add it). A target at a data location, or
#' two coincident data, with `nugget = 0` make the joint covariance
#' \eqn{K}{K} singular, and the call is refused ("coincident points make
#' the covariance matrix singular: they need a nugget"); with a nugget
#' the draw at a data location does not reproduce the datum. Sequential
#' Gaussian simulation, simulated annealing and non-Gaussian (e.g. indicator)
#' simulation are not done.
#'
#' @section Relation to other software:
#' Same conditioning as `gstat::krige(..., nsim =)` with a fixed variogram
#' (which uses sequential simulation, so draws differ but their
#' distribution agrees).
#'
#' @param x,y Data locations: `x` and `y` vectors, or a two-column matrix
#'   in `x` with `y = NULL`; planar.
#' @param v The observed values, one per data location.
#' @param at The targets: a two-column matrix or data frame.
#' @param vgm The variogram: a [vgfit()] result or a list with `model`,
#'   `nugget`, `psill`, `range`.
#' @param nsim The number of draws, from 1. Default `1`.
#' @param krig `"ordinary"` or `"simple"`. Default `"ordinary"`.
#' @param mean The known mean for simple kriging. `NULL` (the default) is
#'   accepted with `krig = "ordinary"`, which does not read it; with
#'   `krig = "simple"` it must be one number.
#' @param seed The seed of the normal draws. Default `42`.
#' @return A list of class `grfsim`: `sim` (a matrix, one row per target
#'   and one column per draw), `pred`, `var` (the kriging predictor and
#'   variance), `krig`, `nsim`, and `at`.
#' @references Schabenberger, O. and Gotway, C. A. (2005). *Statistical
#'   Methods for Spatial Data Analysis*, sec. 7.1-7.2, pp. 405-409.
#'   Chapman & Hall/CRC, Boca Raton. ISBN 978-1-58488-322-7.
#'
#'   Journel, A. G. and Huijbregts, C. J. (1978). *Mining Geostatistics*.
#'   Academic Press, London.
#' @seealso [vgfit()], [okrge()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(runif(30), runif(30))
#' v <- sin(3 * p[, 1]) + rnorm(30, sd = 0.1)
#' vg <- list(model = "exponential", nugget = 0.01, psill = 0.5, range = 0.3)
#' g <- as.matrix(expand.grid(seq(0, 1, 0.25), seq(0, 1, 0.25)))
#' s <- grfsim(p, v = v, at = g, vgm = vg, nsim = 50, seed = 2)
#' cbind(pred = s$pred, simmean = rowMeans(s$sim))[1:5, ]
#' @export
grfsim <- function(x, y = NULL, v, at, vgm, nsim = 1, krig = "ordinary",
                   mean = NULL, seed = 42) {
  f <- "grfsim"
  p <- .p4xy(x, y, f)
  a <- .p4xy(at, NULL, f, "at", NULL)
  if (!is.list(vgm) ||
      !all(c("model", "nugget", "psill", "range") %in% names(vgm))) {
    .ckstop(f, paste("`vgm` must be a vgfit() result or a list with model,",
                     "nugget, psill and range."))
  }
  r <- .sv(f, list(x = p$x, y = p$y, v = v, ax = a$x, ay = a$y,
                   model = vgm$model, nugget = vgm$nugget,
                   psill = vgm$psill, range = vgm$range, krig = krig,
                   mean = mean, nsim = nsim, seed = seed), "spfit")
  colnames(r$at) <- c("x", "y")
  r
}
