#' The U-learner of conditional average treatment effects
#'
#' Estimates how the effect of a 0/1 treatment varies with the covariates
#' (Kunzel et al. 2019, sec. 2 and appendix): the outcome regression
#' `m(x) = E[y | x]` and the propensity `e(x) = P(d = 1 | x)` are learned
#' out of fold, as in [dmlx()], each fold predicted by learners fitted on
#' the others; the pseudo-outcome `u = (y - m) / (d - e)` has expectation
#' `tau(x)` given `x` when the treatment is unconfounded given `x`; and
#' `tau` is the learner `lrnt` fitted to `u` on all the rows. The mean of
#' `tau` over the rows is reported as `ate`.
#'
#' The denominator `d - e` is near 0 for a treated row with a propensity
#' near 1 or an untreated row with one near 0, where `u` explodes: it is
#' moved to `clip` (or `-clip`) when nearer 0 than that. The learners, the
#' folds, the clipping and the final fit are all compiled.
#'
#' With \eqn{\hat m_{-k}}{mhat_-k} and \eqn{\hat e_{-k}}{e_hat_(-k)} the
#' learners fitted
#' without fold \eqn{k} and \eqn{r_i = d_i - \hat e_{-k(i)}(x_i)}{r_i = d_i -
#' e_hat_(-k(i))(x_i)},
#' \deqn{u_i = \frac{y_i - \hat m_{-k(i)}(x_i)}{\tilde r_i}, \quad
#'   \tilde r_i = r_i \; (|r_i| \ge c), \quad \tilde r_i = c \,
#'   sign(r_i) \; (|r_i| < c),}{u_i = (y_i - m_-k(i)(x_i)) / r~_i, r~_i =
#'   r_i when |r_i| >= c, else c sign(r_i),}
#' \eqn{c} = `clip` (a denominator of exactly 0 is moved to \eqn{+c}),
#' and \eqn{\hat\tau}{tau} is `lrnt` fitted to \eqn{u} on \eqn{x};
#' \eqn{ate = n^{-1} \sum_i \hat\tau(x_i)}{ate = mean of tau(x_i)}.
#' Without unconfoundedness and overlap (propensities away from 0 and 1)
#' the effects are not causal; Nie and Wager (2021) show the U-learner is
#' unstable where \eqn{d - e} is small, which the clipping only bounds.
#' The effect at a row is a model's prediction for cases like it, not a
#' measured effect on that person.
#'
#' With `oof = TRUE` the final fit is cross-fitted on the folds of `fold`:
#' \deqn{\hat\tau(x_i) = \hat\tau_{-k(i)}(x_i),}{tau(x_i) =
#'   tau_-k(i)(x_i),}
#' \eqn{\hat\tau_{-k}}{tau_-k} being `lrnt` fitted to \eqn{u} on the rows
#' outside fold \eqn{k}, so that no row's own pseudo-outcome enters its
#' effect. The in-sample `tau` (`oof = FALSE`, the default, as Kunzel et
#' al. describe the learner) must not be used to rank rows, to form groups
#' ([cateq()]), to test calibration ([catcal()]) or to choose whom to treat:
#' a flexible `lrnt` reproduces each row's own noisy \eqn{u_i}, so a
#' ranking on it follows the noise and the groups' scores are biased
#' apart. Use `oof = TRUE` for those (with `"glm"` the two differ little).
#' The out-of-fold effects come from `nf` fits of `lrnt` rather than one,
#' each on \eqn{(nf - 1) / nf}{(nf - 1) / nf} of the rows; `ate` is then
#' their mean. The tutorial of the Golub Capital Social Impact Lab (2023,
#' sec. 4.2.2.1) ranks and groups rows on effects predicted in this way,
#' for rows left out of the fit.
#'
#' @details
#' \strong{Notation.} Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' outcome \eqn{y_i}, treatment \eqn{d_i \in \{0, 1\}}{d_i in {0, 1}},
#' covariates \eqn{x_i} and fold \eqn{k(i)}; \eqn{m(x) = E[y \mid x]}{m(x)
#' = E[y | x]}, \eqn{e(x) = P(d = 1 \mid x)}{e(x) = P(d = 1 | x)}, and the
#' estimand \eqn{\tau(x) = E[Y(1) - Y(0) \mid X = x]}{tau(x) = E[Y(1) -
#' Y(0) | X = x]}.
#'
#' \strong{Algorithm.} (1) \eqn{\hat m}{m} and \eqn{\hat e}{e} out of fold
#' by `lrn` and `lrnd`; (2) \eqn{u_i} with the clipped denominator; (3)
#' `lrnt` fitted to \eqn{u} (once on all rows, or per fold with `oof`).
#'
#' \strong{Assumptions.} Unconfoundedness and overlap, as said above; the
#' learners consistent for \eqn{m} and \eqn{e}; no standard error of
#' \eqn{\hat\tau}{tau} or of `ate` is given.
#'
#' @inheritParams dmlx
#' @param x The covariates: a numeric matrix, one row per observation;
#'   may be `NULL` when `pred` is given (no learner then reads it). For
#'   `print()`, a result of `ulcate()`.
#' @param y The outcome: one finite number per row of `x`.
#' @param d The treatment: 0 or 1, both present.
#' @param fold The fold of each row, whole numbers from 1 to the number of
#'   folds (at least 2), each used.
#' @param lrn The learner of the outcome regression `m`: `"glm"`,
#'   `"lasso"`, `"ridge"`, `"enet"`, `"forest"` or `"stack"`, as in
#'   [dmlx()] (default `"lasso"`).
#' @param lrnd The learner of the propensity `e`, from the same choices (a
#'   probability: logistic for `"glm"`). Default `lrn`.
#' @param lrnt The learner that fits `tau` to the pseudo-outcome, from the
#'   same choices; `"glm"` gives an effect linear in the covariates
#'   (default `"glm"`).
#' @param clip The smallest size of `d - e`: one number above 0 and below
#'   0.5 (default 0.01).
#' @param pred `NULL` (default) to learn `m` and `e`, or their predictions: a
#'   matrix with one row per observation and two columns, `m` then `e`.
#' @param oof `FALSE` to fit `tau` on all the rows and predict the same
#'   rows; `TRUE` to predict each fold's rows from `lrnt` fitted on the
#'   other folds (see Details). Default `FALSE`.
#' @inheritParams dmlx
#' @return An object of class `ulcate`, a list: `tau`, the effect at each
#'   row; `ate`, its mean; `u`, the pseudo-outcome; `pred`, the
#'   out-of-fold predictions (columns `m` and `e`).
#' @references
#'   Kunzel, S. R., Sekhon, J. S., Bickel, P. J. and Yu, B. (2019).
#'   Metalearners for estimating heterogeneous treatment effects using
#'   machine learning. *Proceedings of the National Academy of Sciences*,
#'   116(10), 4156-4165. \doi{10.1073/pnas.1804597116}
#'
#'   Nie, X. and Wager, S. (2021). Quasi-oracle estimation of heterogeneous
#'   treatment effects. *Biometrika*, 108(2), 299-319.
#'   \doi{10.1093/biomet/asaa076}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' n <- 400
#' x <- matrix(rnorm(n * 2), n)
#' d <- rbinom(n, 1, plogis(0.5 * x[, 1]))
#' y <- x[, 2] + d * (1 + x[, 1]) + rnorm(n)
#' fold <- sample(rep(1:4, length.out = n))
#' r <- ulcate(y, d, x, fold, lrn = "glm", lrnd = "glm")
#' r
#' @export
ulcate <- function(y, d, x, fold, lrn = "lasso", lrnd = lrn, lrnt = "glm",
                   clip = 0.01, alpha = 0.5, nlam = 100, nfin = 5, tol = 1e-7,
                   scr = TRUE, hon = FALSE, ntree = 500, mtry = NULL,
                   pred = NULL, stk = c("glm", "lasso", "forest"), nstk = 5,
                   disc = FALSE, seed = 1, oof = FALSE) {
  .Call(C_clab_r_ulcate, y, d, x, fold, lrn, lrnd, lrnt, clip, alpha, nlam,
        nfin, tol, scr, hon, ntree, mtry, pred, stk, nstk, disc, seed, oof)
}

#' @rdname ulcate
#' @inheritParams cemtch
#' @export
print.ulcate <- function(x, ...) {
  cat("ulcate: U-learner of the effect of d, ", length(x[["tau"]]),
      " rows; mean effect ", format(x[["ate"]], digits = 4), "\n",
      "tau from ", format(min(x[["tau"]]), digits = 4), " to ",
      format(max(x[["tau"]]), digits = 4), "\n",
      sep = "")
  invisible(x)
}
