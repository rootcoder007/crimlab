#' Double machine learning by cross-fitting
#'
#' Estimates a causal parameter from orthogonal scores whose nuisance
#' functions (outcome regressions, propensities) are learned out of fold:
#' each fold's predictions come from learners fitted on the other folds,
#' so that the estimate keeps root-n inference while the learners are
#' flexible (Chernozhukov et al. 2018). The learning, the scores, the
#' estimate and its standard error are all compiled; the folds are the
#' caller's, so results can be matched with other software fold for fold.
#'
#' The models are those of 'DoubleML', with its scores and its defaults:
#' * `"plr"`, the partially linear regression `y = theta d + g(x) + e`,
#'   score `"po"` (partialling out: nuisances `l = E[y | x]`, `m = E[d |
#'   x]`) or `"iv"` (IV-type: also `g`, learned on `y - theta0 d` with
#'   `theta0` from the partialling-out score);
#' * `"pliv"`, the partially linear IV model with one instrument `z`
#'   (nuisances `l`, `m = E[z | x]`, \eqn{r = E[d | x]}, and `g` for `"iv"`);
#' * `"irm"`, the interactive regression model for a 0/1 treatment, score
#'   `"ate"` or `"atte"` (nuisances `g0`, `g1`, the outcome regressions
#'   among the untreated and the treated, and the propensity `m`);
#' * `"iivm"`, the interactive IV model (local average effect) for a 0/1
#'   treatment and a 0/1 instrument (`g0`, `g1`, `m = P(z = 1 | x)`, `r0`,
#'   `r1`, the treatment probabilities given `z`);
#' * `"did"`, difference in differences on a panel: `y` is the change in
#'   the outcome, `d` the 0/1 group (nuisances `g0`, the change among the
#'   untreated, and `m`), with the in-sample normalised observational score
#'   of 'DoubleML' for 'Python' (Sant'Anna and Zhao 2020; Chang 2020);
#' * `"didcs"`, the same on repeated cross-sections, `t` the 0/1 period
#'   (nuisances `g00`, `g01`, `g10`, `g11`, the outcome regressions in each
#'   group and period, and `m`);
#' * `"ssm"`, the average effect when the outcome is observed only where
#'   `s` is 1, missing at random given `d` and `x` (Bia, Huber and Laffers
#'   2024; nuisances `pi = P(s = 1 | d, x)`, `m`, `g0`, `g1`);
#' * `"aipw"` and `"tmle"`, the average effect of a 0/1 treatment from the
#'   nuisances of `"irm"`: augmented inverse probability weighting, with the
#'   standard error of the 'AIPW' package (the standard deviation of the
#'   influence function), and targeted maximum likelihood with the
#'   fluctuation of the 'tmle' package (Gruber and van der Laan 2012).
#'
#' The partialling-out score is Neyman-orthogonal, the AIPW term is unbiased
#' when either nuisance is right, and the estimate is the root of the
#' empirical score: see `proof("dmlx")`.
#'
#' Every score is linear in the parameter, \eqn{\psi_i(\theta) =
#' \psi^a_i \theta + \psi^b_i}{psi_i(theta) = psia_i theta + psib_i}, with
#' the nuisances at their out-of-fold predictions. For `"plr"` with
#' `"po"`, \eqn{\psi^a_i = -(d_i - \hat m_i)^2}{psia_i = -(d_i - m_i)^2}
#' and \eqn{\psi^b_i = (y_i - \hat l_i)(d_i - \hat m_i)}{psib_i = (y_i -
#' l_i)(d_i - m_i)}; for `"irm"` with `"ate"`, \eqn{\psi^a_i =
#' -1}{psia_i = -1} and
#' \deqn{\psi^b_i = \hat g_1(x_i) - \hat g_0(x_i) + \frac{d_i (y_i - \hat
#'   g_1(x_i))}{\hat m(x_i)} - \frac{(1 - d_i)(y_i - \hat g_0(x_i))}{1 -
#'   \hat m(x_i)}.}{psib_i = g1(x_i) - g0(x_i) + d_i (y_i - g1(x_i)) /
#'   m(x_i) - (1 - d_i)(y_i - g0(x_i)) / (1 - m(x_i)).}
#' The estimate is \eqn{\hat\theta = -\sum_i \psi^b_i / \sum_i
#' \psi^a_i}{theta = -sum(psib) / sum(psia)} over all folds (DoubleML's
#' `"dml2"`), and its variance
#' \eqn{n^{-1} \overline{\psi^2} / \overline{\psi^a}^2}{mean(psi^2) /
#' mean(psia)^2 / n}, or, with
#' clusters (one-way, models `"plr"` and `"pliv"`), the cluster-robust form
#' of Chiang et al. (2022). With several repetitions of the folds (columns
#' of `fold`), the estimate is the median over repetitions and the
#' variance the median of \eqn{\hat\sigma_r^2 + (\hat\theta_r -
#' \hat\theta)^2}{var_r + (theta_r - theta)^2}.
#'
#' The estimate is causal only under the model's own assumptions (no
#' unmeasured confounding given `x` for `"plr"` and `"irm"`, a valid
#' instrument for `"pliv"` and `"iivm"`, parallel trends for `"did"`);
#' flexible learners do not remove the need for them. Results depend on
#' the folds: report several repetitions.
#'
#' Errors: `x` with fewer than four rows or no column; `y` not one number
#' per row (finite where `s` is 1 for `"ssm"`); `d`, `z`, `s` or `t` not
#' of the form the model needs; `model`, `score`, `lrn` or `lrnd` not one
#' of theirs, or a `score` the model does not take; `fold` not one row per
#' row, not finite, not numbering the same folds in every column; `clu`
#' with a model other than `"plr"` and `"pliv"`, or folds not constant
#' within clusters; `nlam`, `nfin`, `nstk` or `trim` out of range; `pred`
#' of the wrong shape or not finite; a learner that fails on a training set.
#'
#' With `arm = TRUE` the effect is split into the mean outcome under
#' treatment and under control, whose difference is `coef`. For the
#' average effect (`"irm"` with `"ate"`, `"aipw"`), with \eqn{g_0},
#' \eqn{g_1} the outcome regressions and \eqn{m} the propensity,
#' \deqn{\psi_{1i} = g_{1i} + d_i (y_i - g_{1i}) / m_i, \quad
#'   \psi_{0i} = g_{0i} + (1 - d_i) (y_i - g_{0i}) / (1 - m_i),}{psi_1i = g_1i +
#' d_i (y_i - g_1i) / m_i, psi_0i = g_0i + (1 - d_i) (y_i - g_0i) / (1 - m_i),}
#' each mean the mean of its \eqn{\psi}{psi}; for the effect on the treated
#' (`"atte"`), with \eqn{q} the treated share of the row's fold,
#' \deqn{\mu_1 = \frac{\sum_i d_i y_i / q_i}{\sum_i d_i / q_i}, \quad
#'   \mu_0 = \frac{\sum_i \{d_i g_{0i} + m_i (1 - d_i) (y_i - g_{0i}) /
#'   (1 - m_i)\} / q_i}{\sum_i d_i / q_i},}{mu_1 = ((sum_i d_i y_i / q_i) /
#' (sum_i d_i / q_i)), mu_0 = ((sum_i {d_i g_0i + m_i (1 - d_i) (y_i - g_0i) /
#' (1 - m_i)} / q_i) / (sum_i d_i / q_i)),}
#' the mean among the treated and the mean they would have had untreated.
#' Each standard error is the effect's rule applied to the arm's score
#' (the standard deviation over \eqn{\sqrt n}{sqrt(n)} for `"aipw"`, as
#' [aipwx()]
#' and the 'AIPW' package). For `"tmle"` the means are the plug-in means
#' of the fluctuated outcome predictions, each with the standard deviation
#' of its arm's influence function.
#'
#' With `arm = TRUE` and the average effect (`"irm"` with `"ate"`,
#' `"aipw"`, `"tmle"`) the result also holds `score`, the n x 2 matrix of
#' the doubly robust scores of the two arms, columns `g0` and `g1`: row
#' \eqn{i} holds \eqn{(\psi_{0i}, \psi_{1i})}{(psi_0i, psi_1i)} above, with
#' the out-of-fold nuisances and the propensity clipped to
#' \eqn{[t, 1 - t]}{[trim, 1 - trim]} as the estimate clips it; for
#' `"tmle"`, \eqn{\psi_{1i} = q_{1i} + d_i (y_i - q_{1i}) / \max(m_i,
#' t)}{psi_1i = q1_i + d_i (y_i - q1_i) / max(m_i, trim)} and
#' \eqn{\psi_{0i} = q_{0i} + (1 - d_i)(y_i - q_{0i}) / \max(1 - m_i,
#' t)}{psi_0i = q0_i + (1 - d_i)(y_i - q0_i) / max(1 - m_i, trim)}, with
#' \eqn{q} the fluctuated predictions. The column means are `mu0` and
#' `mu1` (for `"tmle"` to the convergence of the fluctuation, about
#' \eqn{10^{-13}}{1e-13}), and `g1 - g0` are the effect scores whose mean is
#' `coef`. These are the scores [polval()], [ratetc()], [cateq()],
#' [catcal()], [blproj()], [poltr()], [cstcrv()], [cfrst()] and [ctrhon()]
#' take as `score`; they also take the result of `dmlx()` itself there. On
#' the treated (`"atte"`) no such per-row arm scores exist (the estimate
#' is a ratio of sums) and `score` is `NULL`.
#'
#' Nuisances learned elsewhere (or on the whole sample, as [aipwx()] fits
#' them) go in `pred`; `fold = NULL` and `x = NULL` then give the closed
#' form on all rows. The cross-fitted estimate needs the folds: without
#' them, predictions fitted on the same rows they are evaluated on can
#' bias the estimate when the learners are flexible.
#'
#' Errors, beyond each argument's own: `x` `NULL` without `pred`, or
#' `fold` `NULL` without `pred` when there are fewer than five rows or
#' `seed` is not a number from 0; `arm = TRUE` for another model or with
#' several columns of
#' `fold`; an arm mean that is not finite.
#'
#' @section Setting and notation:
#' Observations \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome
#' \eqn{y_i}{y_i}, treatment \eqn{d_i}{d_i} (the \eqn{D_i}{D_i} of the
#' shared notation), covariates \eqn{x_i}{x_i}, instrument \eqn{z_i}{z_i}
#' where the model has one; folds \eqn{k(i)}{k(i)}, \eqn{K}{K} of them;
#' nuisances \eqn{\eta = (l, m, r, g, g_0, g_1, \dots)}{eta} predicted for
#' row \eqn{i}{i} by learners fitted without fold \eqn{k(i)}{k(i)};
#' \eqn{\psi(W_i; \theta, \eta) = \psi_a \theta + \psi_b}{psi = psi_a
#' theta + psi_b} the linear orthogonal score of `"plr"`, `"pliv"`,
#' `"irm"` and `"iivm"`, \eqn{\hat\theta =
#' -\sum \psi_b / \sum \psi_a}{theta = -sum psi_b / sum psi_a} (DML2, all
#' folds pooled), \eqn{\hat J = n^{-1}\sum \psi_a}{J = mean(psi_a)} and
#' \eqn{\mathrm{se} = \{n^{-1} \sum \psi_i^2 / \hat J^2 / n\}^{1/2}}{se =
#' sqrt(mean(psi^2) / J^2 / n)}; \eqn{t}{t} = `trim`.
#'
#' @section Forest propensities:
#' The default `mtry` of `"forest"`, \eqn{\min(\lceil \sqrt p + 20 \rceil,
#' p)}{min(ceiling(sqrt(p) + 20), p)} (the rule of 'grf', chosen for
#' [rfor()] by prediction error with 20 and 200 columns), is every column
#' when \eqn{p \le 26}{p <= 26}. The trees are then bagged trees grown to
#' nodes of 10 rows, strongly correlated with each other, and with coarse
#' covariates (integer codes) their out-of-fold propensities pile up at 0
#' and 1. The scores then carry weights \eqn{1 / \hat m}{1 / m} and
#' \eqn{1 / (1 - \hat m)}{1 / (1 - m)} of up to \eqn{1 / t}{1 / trim}, and
#' the estimate itself is more variable: its standard error is wide because
#' the estimate is, not because the variance formula is wrong. On the
#' welfare experiment of the General Social Survey made observational by
#' selecting rows on age and political views (9078 rows, six integer
#' covariates, true propensities from 0.15 to 0.85), `model = "irm"`,
#' `lrn = "forest"`, `ntree = 200` and `trim = 0.01` gave out-of-fold
#' propensities from 0 to 1 (3.3 per cent outside 0.02 to 0.98) and a
#' standard error of 0.037; on the same folds `mtry = 2` gave 0.013 and
#' `hon = TRUE` 0.011, and 'grf' 0.012 on the same rows. In 100 simulated
#' samples of 2000 rows with such covariates (`dev/dmlcov.R`), the 95 per
#' cent intervals covered the true effect in 95, 97 and 96 per cent of the
#' samples for the default forests, honest forests (`hon = TRUE`) and a
#' forest outcome with a logistic propensity (`lrnd = "glm"`), with mean
#' standard errors 0.066, 0.025 and 0.033 against standard deviations of
#' the estimates of 0.060, 0.028 and 0.028: the default is valid but
#' wasteful. For propensities from a forest with few columns use
#' `hon = TRUE`, a smaller `mtry`, or another `lrnd`, and look at the range
#' of `pred[, "m", ]` first; trimming bounds the scores, it does not make
#' the propensities right.
#'
#' @param y The outcome: one number per row of `x` (for `"did"`, the
#'   change between the periods; for `"ssm"`, `NA` allowed where `s` is 0).
#' @param d The treatment: numbers (`"plr"`, `"pliv"`) or 0 and 1.
#' @param x The covariates: a numeric matrix, one row per observation;
#'   may be `NULL` when `pred` is given (no learner then reads it).
#' @param model One of `"plr"`, `"pliv"`, `"irm"`, `"iivm"`, `"aipw"`,
#'   `"tmle"`, `"did"`, `"didcs"`, `"ssm"`. Default `"plr"`.
#' @param fold The fold of each row, whole numbers from 1 to the number of
#'   folds (at least 2), each used; or a matrix of them, one column per
#'   repetition of the cross-fitting. `NULL` (the default) without `pred`:
#'   five folds of sizes that differ by at most one, the rows dealt at
#'   random from `seed` by the generator [suplrn()] deals its folds with
#'   (the same folds in R, on the command line and in Python; at least
#'   five rows). With `pred` given, `NULL` puts every row in one fold: for
#'   `"atte"` the treated share is then that of the whole sample.
#' @param z The instrument (`"pliv"`; 0 and 1 for `"iivm"`), else `NULL`
#'   (the default).
#' @param s For `"ssm"`, 1 where the outcome is observed and 0 where not;
#'   else `NULL` (the default).
#' @param t For `"didcs"`, the period of each row, 0 or 1; else `NULL` (the
#'   default).
#' @param score `NULL` for the default (`"po"`, `"ate"` or `"obs"`), or
#'   `"po"` or `"iv"` for `"plr"` and `"pliv"`, `"ate"` or `"atte"` for
#'   `"irm"`, `"obs"` or `"exp"` for `"did"` and `"didcs"`: the
#'   observational score, or the experimental one of 'DoubleML' for
#'   'Python' for a treatment assigned at random (in-sample normalised;
#'   nuisances `g0`, `g1` on a panel, the four cell regressions on
#'   cross-sections, no propensity).
#' @param lrn The learner of the outcome nuisances: `"glm"` (least squares;
#'   logistic regression for a probability), `"lasso"`, `"ridge"` or
#'   `"enet"` (the elastic net of [enpath()] with mixing `alpha`, the penalty
#'   chosen by cross-validation within the training folds), or `"forest"`
#'   (the random forest of [rfor()] with `ntree` trees and `mtry` columns
#'   per split, nodes of 5 rows, or 10 for a probability, left unsplit),
#'   `"cart"` (the regression tree of [cartr()] with `minsplit = 20`,
#'   `minbkt = 7` and `cp = 0.01`; its leaf means are the probabilities for
#'   a 0/1 target), `"boost"` (the boosting of [sgbst()]: squared error, or
#'   the binomial deviance for a 0/1 target, `ntree` trees of 3 splits,
#'   shrinkage 0.1, half the rows per tree, nodes of at least 10 rows,
#'   drawn from `seed`), or `"stack"` (the super learner of [suplrn()]
#'   over the learners `stk`, fitted on `nstk` inner folds of each training
#'   set). Default `"lasso"`.
#' @param lrnd The learner of the treatment, instrument and selection
#'   nuisances, from the same choices. Default `lrn`.
#' @param alpha The mixing parameter of `"enet"`, from 0 to 1. Default `0.5`.
#' @param nlam The number of penalties on each elastic net path, at most
#'   67108864 (2^26). Default `100`.
#' @param nfin The number of inner folds that choose the penalty, at
#'   least 2 and at most the rows of `x`. Default `5`.
#' @param tol,scr The convergence threshold and the screening of the
#'   elastic net learners, as in [enpath()].
#'   Defaults `tol = 1e-7`, `scr = TRUE`.
#' @param hon `TRUE` for honest forests, on half-samples without
#'   replacement with `imb = 0.05`, as 'grf' grows them (see [rfor()]).
#'   Default `FALSE`.
#' @inheritParams suplrn
#' @param mtry The columns tried at each split of `"forest"`: `NULL` for the
#'   default of [rfor()], or a whole number (more than the columns means all
#'   of them).
#' @param stk The learners of `"stack"`, each named once, from the other
#'   choices of `lrn`. Default `c("glm", "lasso", "forest")`.
#' @param nstk The number of inner folds of `"stack"`, at least 2. Default `5`.
#' @param disc `TRUE` for the discrete super learner in `"stack"` (the one
#'   learner of least cross-validated risk), `FALSE` for non-negative
#'   weights summing to 1. Default `FALSE`.
#' @param trim Propensities are kept within `trim` of 0 and 1: `NULL` for
#'   the default of the reference implementation (1e-12 for `"irm"`,
#'   `"iivm"` and `"ssm"`, as 'DoubleML'; 0.01 for `"did"` and `"didcs"`, as
#'   'DoubleML' for 'Python'; 0.025 for `"aipw"`, as 'AIPW'; for `"tmle"`,
#'   `5 / sqrt(n) / log(n)`, a lower bound only, as 'tmle').
#' @param clu `NULL` (the default: no clusters), or the cluster of each
#'   row (whole numbers from 1 to
#'   the number of clusters, each used), for `"plr"` and `"pliv"`; folds
#'   must then be constant within clusters. For two-way clustering, a
#'   matrix of two such columns, one per kind of cluster; `fold` is then a
#'   matrix of two columns, the fold of each row's cluster of each kind
#'   (constant within it), the test set of each pair of folds is the rows
#'   in both and its training set the rows in neither, and the variance is
#'   the two-way form of Chiang et al. (2022) as 'DoubleML' computes it.
#' @param pred `NULL` to learn the nuisances, or their predictions: a
#'   matrix with one row per observation and one column per nuisance, in
#'   the order listed above (an array with a third dimension for several
#'   repetitions). The estimate is then a closed form of these.
#' @param seed The seed of the inner folds and of the forests: one number,
#'   at least 0. Default `1`.
#' @param arm `TRUE` to add the mean outcome under each arm, with its
#'   standard error (models `"irm"`, `"aipw"` and `"tmle"`, one column of
#'   `fold`); see Details. Default `FALSE`.
#' @return A list: `coef` and `se`, the estimate and its standard error;
#'   `reps`, a data frame with each repetition's `coef` and `se`; `psia`
#'   and `psib`, the score elements (one column per repetition; the
#'   estimate solves `mean(psia * coef + psib) = 0`); `pred`, the
#'   out-of-fold predictions, an array named by nuisance; with `arm =
#'   TRUE`, `arm`, a data frame with rows `mu1` and `mu0` (`term`, `est`,
#'   `se`), and `score`, the n x 2 doubly robust scores (`g0`, `g1`) of the
#'   average effect (`NULL` for `"atte"`; see Details).
#' @section Worked example:
#'   The tutorial of the Golub Capital Social Impact Lab (2023, ch. 3)
#'   derives the AIPW estimator step by step on the public GSS
#'   welfare-wording data. On a subsample drawn by the rule of its sec. 3.3
#'   (not the tutorial's draw: seed 1, 9078 rows), `dmlx(model = "aipw",
#'   lrn = "lasso")` with five folds gives -0.357 (standard error 0.0099);
#'   the tutorial prints -0.355 (0.0090) for its own draw (sec. 3.6). The
#'   two agree to the second decimal; the draws differ, so closer agreement
#'   is not expected.
#' @references Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E.,
#'   Hansen, C., Newey, W. and Robins, J. (2018). Double/debiased machine
#'   learning for treatment and structural parameters. *The Econometrics
#'   Journal*, 21(1), C1-C68. \doi{10.1111/ectj.12097}
#'
#'   Chiang, H. D., Kato, K., Ma, Y. and Sasaki, Y. (2022). Multiway
#'   cluster robust double/debiased machine learning. *Journal of Business
#'   and Economic Statistics*, 40(3), 1046-1056.
#'   \doi{10.1080/07350015.2021.1895815}
#'
#'   Sant'Anna, P. H. C. and Zhao, J. (2020). Doubly robust
#'   difference-in-differences estimators. *Journal of Econometrics*,
#'   219(1), 101-122. \doi{10.1016/j.jeconom.2020.06.003}
#'
#'   Chang, N.-C. (2020). Double/debiased machine learning for
#'   difference-in-differences models. *The Econometrics Journal*, 23(2),
#'   177-191. \doi{10.1093/ectj/utaa001}
#'
#'   Bia, M., Huber, M. and Laffers, L. (2024). Double machine learning for
#'   sample selection models. *Journal of Business and Economic
#'   Statistics*, 42(3), 958-969. \doi{10.1080/07350015.2023.2271071}
#'
#'   Gruber, S. and van der Laan, M. J. (2012). tmle: an R package for
#'   targeted maximum likelihood estimation. *Journal of Statistical
#'   Software*, 51(13), 1-35. \doi{10.18637/jss.v051.i13}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 500
#' x <- matrix(rnorm(n * 5), n)
#' d <- x[, 1] + rnorm(n)
#' y <- 0.5 * d + x[, 1] - x[, 2] + rnorm(n)
#' fold <- sample(rep(1:5, length.out = n))
#' r <- dmlx(y, d, x, "plr", fold, lrn = "glm", lrnd = "glm")
#' c(r$coef, r$se)
#' # the arm means from given nuisances, all rows one fold
#' dt <- rbinom(n, 1, plogis(x[, 1]))
#' yt <- dt + x[, 1] + rnorm(n)
#' pr <- cbind(g0 = x[, 1], g1 = 1 + x[, 1], m = plogis(x[, 1]))
#' a <- dmlx(yt, dt, model = "aipw", pred = pr, arm = TRUE)
#' a$arm
#' colMeans(a$score)
#' # the result goes straight to the policy and heterogeneity functions
#' polval(pol = x[, 1] > 0, score = a)$est
#' try(dmlx(yt, dt, model = "plr", pred = pr[, 1:2], arm = TRUE))
#' @export
dmlx <- function(y, d, x = NULL, model = "plr", fold = NULL, z = NULL,
                 s = NULL, t = NULL,
                 score = NULL, lrn = "lasso", lrnd = lrn, alpha = 0.5,
                 nlam = 100, nfin = 5, tol = 1e-7, scr = TRUE, hon = FALSE,
                 ntree = 500, mtry = NULL, trim = NULL, clu = NULL,
                 pred = NULL, stk = c("glm", "lasso", "forest"), nstk = 5,
                 disc = FALSE, seed = 1, arm = FALSE) {
  if (is.null(fold) && is.null(pred)) {
    fold <- .dmlfold(x, y, seed)
  }
  .Call(C_clab_r_dmlx, y, d, x, model, fold, z, s, t, score, lrn, lrnd,
        alpha, nlam, nfin, tol, scr, hon, ntree, mtry, trim, clu, pred, stk,
        nstk, disc, seed, arm)
}

#' The default folds of dmlx(): five, dealt from seed as suplrn() deals
#' them; NULL (refused by the C++ entry) with fewer than five rows or a
#' seed that is not one number from 0.
#' @noRd
.dmlfold <- function(x, y, seed) {
  n <- if (is.null(x)) length(y) else NROW(x)
  ok <- is.numeric(seed) && length(seed) == 1L && is.finite(seed) &&
    seed >= 0
  if (!ok || n < 5L) {
    return(NULL)
  }
  .Call(C_clab_r_lrnfold, n, 5L, seed) + 1L
}
