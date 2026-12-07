#' Stacking: the super learner
#'
#' Combines the learners of the package (least squares or logistic
#' regression, the elastic net of [enpath()], the random forest of
#' [rfor()]) into one predictor by stacking (van der Laan, Polley and
#' Hubbard 2007): a prediction of the outcome from the predictors that, in
#' large samples, predicts new rows about as well as the best weighted
#' combination of its learners.
#'
#' Each learner \eqn{\ell = 1, \dots, L}{l = 1, ..., L} is fitted \eqn{K}
#' times, on the rows outside each fold, and predicts the fold left out,
#' giving the cross-fitted prediction \eqn{\hat f_\ell^{(-k(i))}(x_i)}{f_l(x_i)}
#' of row \eqn{i} from the fit without its fold \eqn{k(i)}. The risk of a
#' learner and the meta-weights are
#' \deqn{\begin{aligned} R_\ell &= \frac{1}{n} \sum_i \{y_i - \hat
#'   f_\ell^{(-k(i))}(x_i)\}^2, \\ \tilde\beta &= \arg\min_{\beta \ge 0} \sum_i
#'   \Big\{y_i - \sum_\ell \beta_\ell \hat f_\ell^{(-k(i))}(x_i)\Big\}^2, \\
#'   \hat\beta_\ell &= \frac{\tilde\beta_\ell}{\sum_m \tilde\beta_m},
#'   \end{aligned}}{R_l = mean_i (y_i -
#'   f_l(x_i))^2, b~ = argmin_(b >= 0) sum_i (y_i - sum_l b_l f_l(x_i))^2,
#'   b_l = b~_l / sum_m b~_m,}
#' a non-negative least squares fit without intercept (Lawson and Hanson
#' 1974), as the `method.NNLS` of 'SuperLearner'. With `disc = TRUE`, or
#' when every \eqn{\tilde\beta_\ell}{b~_l} is 0, all the weight goes to the
#' learner of least \eqn{R_\ell}{R_l}: the discrete super learner. The
#' prediction at a new row is \eqn{\sum_\ell \hat\beta_\ell \hat
#' f_\ell(x)}{sum_l b_l f_l(x)}, with each \eqn{\hat f_\ell}{f_l} of
#' positive weight refitted on all the rows. Everything, the folds
#' included, is computed in the compiled core and is the same for the same
#' `seed`; with one learner the stack is that learner, bit for bit.
#'
#' For a 0/1 outcome the learners predict probabilities (logistic
#' regression, the binomial elastic net, the forest's mean), the risk
#' \eqn{R_\ell}{R_l} is the Brier score and the weighted sum is again a
#' probability.
#'
#' With case weights \eqn{w_i > 0}{w_i > 0} (`w`), every fit of every
#' learner (on each fold and on all the rows) gets the weights of its
#' training rows: `"glm"` maximises the weighted likelihood (as
#' [lgtreg()] with `w`, or weighted least squares), `"lasso"`, `"ridge"`
#' and `"enet"` take them as [enpath()] does (the weights of glmnet; the
#' penalty's inner folds are dealt as without weights), `"forest"` draws
#' its bootstrap bags with probabilities \eqn{w_i / \sum_k w_k}{w_i /
#' sum_k w_k} (as [rfor()] with `w` and `repl = TRUE`), and `"cart"` and
#' `"boost"` take them as the case weights of [cartr()] and [sgbst()]. The
#' risk and the meta-weights become
#' \deqn{\begin{aligned} R_\ell &= \frac{\sum_i w_i \{y_i - \hat
#'   f_\ell^{(-k(i))}(x_i)\}^2} {\sum_i w_i}, \\ \tilde\beta &= \arg\min_{\beta
#'   \ge 0} \sum_i w_i \Big\{y_i - \sum_\ell \beta_\ell \hat
#'   f_\ell^{(-k(i))}(x_i)\Big\}^2, \end{aligned}}{
#'   R_l = sum_i w_i (y_i - f_l(x_i))^2 / sum_i w_i, b~ = argmin_(b >= 0)
#'   sum_i w_i (y_i - sum_l b_l f_l(x_i))^2,}
#' the non-negative least squares fit to the rows scaled by
#' \eqn{\sqrt{w_i}}{sqrt(w_i)}. The folds are dealt as without weights.
#' Without `w` every row weighs 1 and all is as above. The weights are
#' not a sampling design; no variance is computed from them.
#'
#' Read `risk` to compare the learners and `wt` to see which the stack
#' relies on. The weights are not a test of which predictors matter, and a
#' prediction is an estimate for a row like those the stack was fitted
#' on, not a statement about one person.
#'
#' Errors: `x` with fewer than four rows or no column, or with missing or
#' infinite values; `y` not finite, or not 0 and 1 for `"binomial"`;
#' `newx` with other columns; `nfold` or `nfin` above the rows of `x`;
#' a learner named twice or unknown; a learner that fails on a fold.
#'
#' @details
#' \strong{Notation.} Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' predictors \eqn{x_i \in \mathbb{R}^p}{x_i in R^p}, outcome \eqn{y_i}
#' and weight \eqn{w_i}; folds \eqn{k(i) \in \{1, \dots, K\}}{k(i) in {1,
#' ..., K}}; learners \eqn{\ell}{l}; \eqn{Z} the \eqn{n \times L}{n x L}
#' matrix of cross-fitted predictions (`oof`).
#'
#' \strong{Algorithm.} (1) Folds: a shuffle of the rows from `seed`,
#' dealt round robin (or `fold` as given). (2) Each learner is fitted on
#' each fold's complement and predicts the fold; `"glm"` by iteratively
#' reweighted least squares (tolerance \eqn{10^{-10}}{1e-10}, at most 50
#' steps), the elastic nets on their path with the penalty chosen by
#' `nfin` inner folds. (3) \eqn{\tilde\beta}{b~} by the active set
#' method of Lawson and Hanson (1974, ch. 23) on the normal equations
#' \eqn{Z^\top W Z}{Z'WZ} and \eqn{Z^\top W y}{Z'Wy}; a learner whose
#' column makes the system singular (its predictions a combination of the
#' others' to \eqn{10^{-12}}{1e-12}) gets weight 0. (4) The learners of
#' positive weight are refitted on all rows and predict `newx`.
#'
#' \strong{Assumptions.} Rows independent and identically distributed,
#' so that cross-validated risk estimates the risk on new rows; the
#' oracle property of the super learner is asymptotic and relative to
#' the learners listed. The meta-weights carry no standard error.
#'
#' [dmlx()] takes the same stack as a nuisance learner (`lrn = "stack"`).
#'
#' @param x The predictors: a numeric matrix with at least four rows, no
#'   missing values.
#' @inheritParams enpath
#' @param lrns The learners to stack, each named once: from `"glm"`,
#'   `"lasso"`, `"ridge"`, `"enet"`, `"forest"`, `"cart"` and `"boost"`, as in
#'   [dmlx()] (default `c("glm", "lasso", "forest")`).
#' @param nfold The number of folds when `fold` is `NULL`: one whole number
#'   from 2 to the rows of `x` (default 5).
#' @param fold `NULL` to draw the folds from `seed` (a shuffle of the rows
#'   dealt round robin, so that fold sizes differ by at most one), or the
#'   fold of each row: whole numbers from 1 to the number of folds, each used.
#' @param disc `TRUE` for the discrete super learner (all the weight on the
#'   learner of least risk), `FALSE` for the non-negative weights
#'   (default `FALSE`).
#' @param newx `NULL` to predict the rows of `x`, or the rows to predict: a
#'   numeric matrix with the columns of `x`.
#' @param alpha,nlam The mixing parameter of `"enet"`, from 0 to 1, and
#'   the number of penalties on each elastic net path, as in [dmlx()]
#'   (defaults 0.5 and 100).
#' @param nfin The number of inner folds that choose the penalty of the
#'   elastic net, at least 2 and at most the rows of `x` (default 5).
#' @param ntree The number of trees of `"forest"` and of `"boost"`: a whole
#'   number, at least 1 (default 500).
#' @param mtry The columns tried at each split of `"forest"`: `NULL` for
#'   the default of [dmlx()], or a whole number.
#' @param seed The seed of the folds, the inner folds and the forests: one
#'   number, at least 0 (default 1).
#' @param w `NULL` (every row 1), or the case weight of each row of `x`:
#'   positive finite numbers.
#' @return A list: `wt`, the meta-weights (non-negative, summing to 1) and
#'   `risk`, the cross-validated mean squared error of each learner
#'   (weighted by `w` when given), both
#'   named by learner; `fold`, the fold of each row; `oof`, the
#'   cross-fitted predictions, one column per learner; and `pred`, the
#'   stack's predictions at the rows of `newx`.
#' @section Coefficients are not effects:
#'   The Golub Capital Social Impact Lab (2023, sec. 2.2.1) explains why
#'   coefficients selected by the lasso should not be read as effects: omitted
#'   variable bias, which refitting on the selected covariates does not remove.
#' @references van der Laan, M. J., Polley, E. C. and Hubbard, A. E.
#'   (2007). Super learner. *Statistical Applications in Genetics and
#'   Molecular Biology*, 6(1), 25. \doi{10.2202/1544-6115.1309}
#'
#'   Lawson, C. L. and Hanson, R. J. (1974). *Solving Least Squares
#'   Problems*. Prentice-Hall, Englewood Cliffs, NJ.
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [dmlx()] and [ulcate()], which take the stack as a learner;
#'   [enpath()] and [rfor()] for the learners alone.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(300 * 4), 300)
#' y <- sin(2 * x[, 1]) + x[, 2] + rnorm(300, sd = 0.3)
#' s <- suplrn(x, y, lrns = c("glm", "lasso", "forest"), ntree = 50)
#' s$wt
#' s$risk
#' @export
suplrn <- function(x, y, fam = "gaussian", lrns = c("glm", "lasso", "forest"),
                   nfold = 5, fold = NULL, disc = FALSE, newx = NULL,
                   alpha = 0.5, nlam = 100, nfin = 5, ntree = 500,
                   mtry = NULL, seed = 1, w = NULL) {
  .Call(C_clab_r_suplrn, x, y, fam, lrns, nfold, fold, disc, newx, alpha,
        nlam, nfin, ntree, mtry, seed, w)
}
