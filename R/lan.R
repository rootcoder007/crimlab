# Ordered outcomes and spatial diagnostics of the kind A. Laniyonu and
# co-authors report: predicted probabilities at covariate profiles, the
# adjacent-category logit, tests of spatial dependence after least squares
# and a Bayesian ordinal regression. The numbers are computed in C++
# (src/lan.h, called through src/lank.cpp), as the command line computes
# them (cli/jlan.inc); the functions here check the arguments and lay out
# the results.

#' Predicted probabilities of an ordered outcome at profiles
#'
#' After a fit of an ordered outcome (a risk level, a security
#' classification, a sentence band) or of a 0/1 outcome, the probability of
#' each level for chosen kinds of person, and how two of them compare: the
#' difference in percentage points and the ratio ("1.67 times as likely").
#' O'Connell and Laniyonu (2025) report their models of risk scores this
#' way: the probability of a low, medium and high score for White, Black and
#' Indigenous men and women at the mean age, and ratios of those
#' probabilities between groups.
#'
#' A profile is a row of `at`: one value for each covariate of the fit.
#' With \eqn{\eta_j = a_j + x'b_j}{eta_j = a_j + x'b_j} for the thresholds
#' \eqn{j = 1, \dots,
#' M - 1}{j = 1, ..., M - 1} and \eqn{F(t) = 1 / (1 + e^{-t})}: for a cumulative
#' fit
#' ([gologt()], or [bayord()] with `fam = "cum"`),
#' \eqn{p_1 = 1 - F(\eta_1)}{p_1 = 1 - F(eta_1)}, \eqn{p_m = F(\eta_{m-1}) -
#' F(\eta_m)}{p_m = F(eta_(m-1)) - F(eta_m)} and
#' \eqn{p_M = F(\eta_{M-1})}{p_M = F(eta_(M-1))}; for an adjacent-category fit
#' ([acatlg()],
#' [bayord()] with `fam = "acat"`),
#' \deqn{p_m = \exp(s_m) / \sum_{k=1}^M \exp(s_k), \quad
#'   s_m = \sum_{l < m} \eta_l;}{p_m = exp(s_m) / sum_(k=1)^M exp(s_k), s_m =
#' sum_(l < m) eta_l;}
#' for [lgtreg()], \eqn{p = F(\eta_1)}{p = F(eta_1)} for the level `"1"` and
#' \eqn{1 - p}
#' for `"0"`.
#'
#' Standard errors are by the delta method: \eqn{se(p) = \sqrt{g'Vg}}{se(p) =
#' sqrt(g'Vg)}, with
#' \eqn{g} the gradient of \eqn{p} in the coefficients and \eqn{V} their
#' covariance, and the interval \eqn{p \pm z\,se}{p +/- z se} is kept within 0
#' and 1.
#' A difference between a profile \eqn{a} and the reference \eqn{r} is
#' \eqn{100 (p_a - p_r)} percentage points, gradient \eqn{100 (g_a - g_r)};
#' a ratio \eqn{p_a / p_r} has its interval
#' \eqn{\exp(\log(p_a / p_r) \pm z s)}{exp(log(p_a / p_r) +/- z s)}, \eqn{s^2 =
#' h'Vh},
#' \eqn{h = g_a / p_a - g_r / p_r}, and `se` is \eqn{(p_a / p_r) s}. With
#' `nsim > 0` the intervals are instead the quantiles (`quantile()`'s type
#' 7) of the quantities computed at `nsim` coefficient vectors
#' \eqn{\hat\theta + L z}{theta + L z}, \eqn{L L' = V}, \eqn{z} standard normal
#' by the Box-Muller transform of [cunif()]'s uniforms from `seed`, and `se` is
#' their standard deviation; the point estimates stay those of the fit. A
#' [bayord()] fit kept with its draws (`keep = TRUE`) is summarised over
#' its draws: posterior means, standard deviations and credible
#' intervals; without them it is treated as a normal with the posterior
#' means and covariance.
#'
#' For [lgtreg()], which returns no covariance, `x` must be the matrix
#' the fit was given: the covariance is rebuilt as the inverse of
#' \eqn{X'WX} at the estimates, \eqn{W} the diagonal of \eqn{p (1 - p)},
#' whose diagonal gives [lgtreg()]'s standard errors.
#'
#' A difference between profiles is a difference of the fitted model,
#' adjusted only for what the model holds; it is an estimate of
#' disparity, not a finding that anyone discriminated.
#'
#' Errors: `fit` not a result of [gologt()], [acatlg()], [bayord()] or
#' [lgtreg()]; `x` missing for [lgtreg()], or of another number of
#' columns; `at` not a data frame with rows, without a column for a
#' covariate of the fit, or with values that are not finite numbers;
#' `ref` not a row of `at`; `level` outside (0, 1); `nsim` not 0 or a whole
#' number from 2; `seed` not a whole number from 0 below \eqn{2^{53}}; a
#' covariance that is not positive definite.
#'
#' @section Setting and notation:
#' Levels \eqn{m = 1, \dots, M}{m = 1, ..., M}, thresholds \eqn{j}, a
#' profile \eqn{x} (a row of `at`), \eqn{\eta_j}{eta_j}, \eqn{p_m} its
#' probabilities, \eqn{\hat\theta}{theta} the coefficients with covariance
#' \eqn{V}, \eqn{g} the gradient of a quantity in \eqn{\theta}{theta},
#' \eqn{z = z_{(1 + \mathrm{level})/2}}{z = qnorm((1 + level) / 2)}.
#'
#' @section Algorithm:
#' Closed forms and analytic gradients (delta method), or `nsim` normal
#' draws of the coefficients through the Cholesky factor \eqn{L} of
#' \eqn{V}.
#'
#' @section Assumptions:
#' The fitted model; the delta method and the simulation assume the
#' coefficients approximately normal with covariance \eqn{V}
#' (large-sample).
#'
#' @param fit A result of [gologt()], [acatlg()], [bayord()] or [lgtreg()].
#' @param at A data frame of covariate profiles, one per row, with a
#'   column for every covariate of the fit (other columns are ignored).
#' @param ref The row of `at` the others are compared with. Default `1`.
#' @param x For a fit of [lgtreg()] only: the matrix of predictors it was
#'   given (needed there; `NULL`, the default, otherwise).
#' @inheritParams qntreg
#' @param nsim 0 for delta-method intervals, or the number of simulated
#'   coefficient vectors (from 2). Default `0`.
#' @param seed The seed of the simulation, a whole number from 0 below
#'   \eqn{2^{53}}; `NULL` draws one from R's generator.
#' @return A list of three data frames. `prob`, one row per profile and
#'   level: `prof` (the row of `at`), `lev`, `p`, `se`, `lo` and `hi`.
#'   `diff`, one row per other profile and level: `prof`, `ref`, `lev`,
#'   `d` (percentage points), `se`, `lo`, `hi`. `ratio`, the same with `r`
#'   in place of `d`.
#' @references
#'   O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
#'   assessments in Canadian federal prison. *Race and Justice*, 15(3),
#'   428-453. \doi{10.1177/21533687231153993}
#'
#'   Agresti, A. (2010). *Analysis of Ordinal Categorical Data* (2nd ed.).
#'   Wiley. \doi{10.1002/9780470594001}
#' @seealso [acatlg()], [gologt()], [bayord()] and [lgtreg()] for the fits.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' n <- 600
#' d <- data.frame(black = rbinom(n, 1, 0.3), female = rbinom(n, 1, 0.2),
#'                 agec = rnorm(n))
#' e1 <- 0.6 + 0.5 * d$black - 0.8 * d$female
#' e2 <- -1.8 + 0.1 * d$black - 0.3 * d$female
#' u <- runif(n)
#' p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
#' p3 <- exp(e1 + e2) * p1
#' d$risk <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
#'                  c("low", "medium", "high"))
#' f <- acatlg(d, "risk", c("black", "female", "agec"), par = "agec")
#' at <- data.frame(black = c(0, 1, 0), female = c(0, 0, 1), agec = 0)
#' goprob(f, at)
#' goprob(f, at, nsim = 500, seed = 1)$ratio
#' try(goprob(f, data.frame(black = 1)))
#' @export
goprob <- function(fit, at, ref = 1, x = NULL, level = 0.95, nsim = 0,
                   seed = NULL) {
  f <- "goprob"
  m <- .lanfm(fit, x, f)
  x1 <- .lanat(at, m[["cov"]], f)
  ref <- .cknum(ref, "ref", f, min = 1, max = nrow(x1), whole = TRUE)
  level <- .lanlvl(level, f)
  nsim <- .cknum(nsim, "nsim", f, min = 0, max = 1e6, whole = TRUE)
  if (nsim == 1) .ckstop(f, "`nsim` must be 0 or at least 2")
  a <- list(th = m[["th"]], v = m[["v"]], pv = m[["pv"]], J = m[["J"]],
            fam = m[["fam"]], x1 = x1, ref = ref, level = level)
  if (!is.null(m[["draws"]])) {
    a[["dr"]] <- m[["draws"]]
  } else if (nsim > 0) {
    a[["nsim"]] <- nsim
    a[["seed"]] <- .lanseed(seed, f)
  } else {
    a[["z"]] <- stats::qnorm(0.5 + 0.5 * level)
  }
  o <- .Call(C_clab_r_svk, "lanpg", a)
  if (!o[["ok"]]) {
    .ckstop(f, "the covariance of the fit is not positive definite")
  }
  .lanfr(nrow(x1), setdiff(seq_len(nrow(x1)), ref), ref, m[["lev"]], o[["t"]])
}

#' The adjacent-category logit model
#'
#' The adjacent-category logit compares each level of an ordered outcome
#' with the level just below it:
#' \deqn{\log\{P(y = j + 1) / P(y = j)\} = a_j + x'b_j, \quad
#'   j = 1, \dots, M - 1.}{log{P(y = j + 1) / P(y = j)} = a_j + x'b_j, j = 1,
#' ..., M - 1.}
#' It is the model of [gologt()] with `fam = "acat"`, which gives the same
#' estimates and standard errors; here it is fitted by Newton's method,
#' `fit` adds `bic`, and the result has class `acatlg`. [gologt()] by
#' default instead compares all the levels above a cut with all those at
#' or below it, \eqn{P(y > j) = F(a_j + x'b_j)} (the cumulative logit).
#' With slopes free by threshold the two have as many parameters but
#' answer different questions. An adjacent-category slope is the change in
#' the log odds of one step up the scale, between two neighbouring levels
#' only; a cumulative slope is the change in the log odds of being above a
#' cut at all. Prefer the adjacent-category model when the question is
#' about one step of the scale (low to medium, medium to high), and when
#' the slopes are to vary by threshold: its probabilities are positive for
#' every `x`, where a cumulative model with free slopes can give a level a
#' negative probability. Prefer the cumulative model when the scale is a
#' continuous quantity cut into bands and the question is about a cut
#' (Agresti 2010). O'Connell and Laniyonu (2025) fit threshold-specific
#' ordinal logits to risk scores; their paper says only "ordinal logistic
#' regression", but the predicted probabilities it publishes follow from
#' its coefficients under the adjacent-category form, not the cumulative one.
#'
#' By default every covariate has its own slope at each threshold; a
#' covariate named in `par` keeps one slope for all of them, as in
#' [gologt()]. The model is fitted by maximum likelihood with Newton's
#' method (the log-likelihood is concave): every intercept starts at the
#' log of the ratio of the counts of its two levels and every slope at 0, a
#' step is halved until the log-likelihood does not fall (at most 30
#' times), and the steps stop when none moves a coefficient by more than
#' \eqn{10^{-10} (1 + |\theta|)}{10^(-10) (1 + |theta|)}. Standard errors come
#' from the inverse of
#' the information matrix. `wald` tests, for each free covariate, that its
#' slopes are equal at every threshold, \eqn{W = (Cb)'(CVC')^{-1}(Cb)} on
#' \eqn{M - 2} degrees of freedom with \eqn{C} the differences of
#' neighbouring slopes; `lr` is the likelihood-ratio test of the fit
#' against the model with every slope held equal.
#'
#' With all slopes free the model is the baseline-category logit
#' (`nnet::multinom()`) written in other coefficients: the log odds of
#' level \eqn{m} against level 1 is \eqn{\sum_{l < m}(a_l + x'b_l)}{sum_(l <
#' m)(a_l + x'b_l)}. A
#' covariate that separates two neighbouring levels has no finite estimate:
#' its coefficient runs off with a vast standard error and `conv` 0 (the
#' steps have not settled within `maxit`), or the fit is refused once the
#' information matrix is numerically singular. [bayord()]'s priors keep
#' such estimates finite.
#'
#' Errors: those of [gologt()] for `data`, `y`, `x`, `par` and `lev`;
#' `level` outside (0, 1); `maxit` not a whole number from 1 to 10000; an
#' information matrix that is not positive definite (collinear columns, or
#' levels of `y` that the covariates separate).
#'
#' @inheritParams gologt
#' @section Setting and notation:
#' As in [gologt()] with `fam = "acat"`: rows \eqn{i}, outcome levels
#' \eqn{1, \dots, M}{1, ..., M}, intercepts \eqn{\alpha_j}{a_j}, slopes
#' \eqn{\beta_j}{b_j}, \eqn{\ell}{l} the log likelihood.
#'
#' @section Assumptions:
#' Independent rows and the adjacent-category logit with the stated
#' parallel slopes; Wald and likelihood-ratio inference is large-sample.
#'
#' @param maxit The most Newton steps. Default `100`.
#' @return An object of class `acatlg`, a list laid out as [gologt()]'s:
#'   `coef` (`term`, `thr`, `est`, `se`, `z`, `p`, `lo`, `hi`), `wald`,
#'   `lr`, `fit` (`loglik`, `aic`, `bic`, `iter`, `conv`), `vcov`, `lev`,
#'   `n`, and `fam`, `"acat"`.
#' @references
#'   Agresti, A. (2010). *Analysis of Ordinal Categorical Data* (2nd ed.).
#'   Wiley. \doi{10.1002/9780470594001}
#'
#'   O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
#'   assessments in Canadian federal prison. *Race and Justice*, 15(3),
#'   428-453. \doi{10.1177/21533687231153993}
#' @seealso [gologt()] for the cumulative model; [goprob()] for predicted
#'   probabilities; [bayord()] for the Bayesian fit.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' n <- 500
#' d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
#' e1 <- 0.4 + 0.7 * d$race - 0.3 * d$age
#' e2 <- -1 + 0.1 * d$race - 0.3 * d$age
#' u <- runif(n)
#' p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
#' p3 <- exp(e1 + e2) * p1
#' d$risk <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
#'                  c("low", "med", "high"))
#' r <- acatlg(d, "risk", c("race", "age"), par = "age")
#' r$coef
#' r$wald
#' try(acatlg(d, "risk", "sex"))
#' @export
acatlg <- function(data, y, x, par = NULL, lev = NULL, level = 0.95,
                   maxit = 100) {
  f <- "acatlg"
  d <- .lanord(data, y, x, par, lev, f)
  level <- .lanlvl(level, f)
  maxit <- .cknum(maxit, "maxit", f, min = 1, max = 10000, whole = TRUE)
  k <- .lanml(d, "acat", Inf, maxit, f)
  J <- d[["M"]] - 1L
  fr <- sum(d[["pv"]] == 0L)
  lr <- c(stat = NA_real_, df = NA_real_, p = NA_real_)
  if (fr > 0L) {
    d0 <- d
    d0[["pv"]] <- rep(1L, length(d[["pv"]]))
    k0 <- .lanml(d0, "acat", Inf, maxit, f)
    st <- max(2 * (k[["ll"]] - k0[["ll"]]), 0)
    df <- fr * (J - 1)
    lr <- c(stat = st, df = df, p = stats::pchisq(st, df, lower.tail = FALSE))
  }
  r <- .lanout(k, d, level)
  np <- length(k[["th"]])
  ll <- k[["ll"]]
  r[["lr"]] <- lr
  r[["fit"]] <- c(loglik = ll, aic = -2 * ll + 2 * np,
                  bic = -2 * ll + log(r[["n"]]) * np, iter = k[["iter"]],
                  conv = k[["conv"]])
  r[["fam"]] <- "acat"
  structure(r[c("coef", "wald", "lr", "fit", "vcov", "lev", "n", "fam")],
            class = "acatlg")
}

#' Tests of spatial dependence after least squares
#'
#' Whether the residuals of an ordinary least-squares fit to areal data
#' (census tracts, police precincts) are spatially dependent, and whether a
#' spatial lag of the outcome or a spatial error would account for it: the
#' diagnostics Laniyonu (2018) runs before fitting a spatial Durbin model of
#' stops in gentrifying neighbourhoods ([sarml()] fits that model).
#'
#' With \eqn{e} the residuals of \eqn{y} on \eqn{X} (\eqn{n} units,
#' \eqn{k} columns), \eqn{M = I - X(X'X)^{-1}X'}, \eqn{W} the weights and
#' \eqn{S_0} their sum, Moran's I of the residuals is
#' \eqn{I = (n / S_0)\, e'We / e'e}, with its exact mean and variance under
#' independent normal errors (Cliff and Ord 1981, as
#' `spdep::lm.morantest()`):
#' \deqn{\begin{aligned} E(I) &= \frac{n}{S_0} \frac{tr(MW)}{n - k}, \\ Var(I)
#'   &= \left(\frac{n}{S_0}\right)^2 \frac{tr(MWMW') + tr(MWMW) + tr(MW)^2}{(n -
#'   k)(n - k + 2)} - E(I)^2, \end{aligned}}{E(I) = (n / S_0) (tr(MW) / (n -
#' k)), Var(I) = (n / S_0)^2 ((tr(MWMW') + tr(MWMW) + tr(MW)^2) / ((n - k)(n - k
#' + 2))) - E(I)^2,}
#' and \eqn{z = (I - E(I)) / \sqrt{Var(I)}}{z = (I - E(I)) / sqrt(Var(I))} with
#' its upper normal tail
#' (residuals of neighbours alike). These are not the moments of
#' [gmoran()], which are those of a raw variable.
#'
#' The Lagrange multiplier tests (Anselin 1988; Anselin, Bera, Florax and
#' Yoon 1996), with \eqn{\sigma^2 = e'e / n}{sigma^2 = e'e / n}, \eqn{T = tr(W'W
#' + W^2)},
#' \eqn{d_e = e'We / \sigma^2}{d_e = e'We / sigma^2}, \eqn{d_l = e'Wy /
#' \sigma^2}{d_l = e'Wy / sigma^2} and
#' \eqn{nJ = [(WX\hat\beta)'M(WX\hat\beta) + T\sigma^2] / \sigma^2}{nJ = [(W X
#' beta)' M (W X beta) + T sigma^2] / sigma^2}: `lmerr` \eqn{= d_e^2 / T}, the
#' test of a spatial error (Burridge 1980 showed it is the score test that
#' Moran's I approximates); `lmlag` \eqn{= d_l^2 / nJ}, of a spatial lag; the
#' robust forms, which allow for the other kind of dependence, `rlmerr` \eqn{=
#' (d_e - T d_l / nJ)^2 / (T - T^2 / nJ)} and `rlmlag` \eqn{= (d_l - d_e)^2 /
#' (nJ - T)}, each on 1 degree of freedom; and `sarma` \eqn{=} `rlmlag` \eqn{+}
#' `lmerr`, on 2, of both at once. These are the statistics of
#' `spdep::lm.RStests()` (`RSerr`, `RSlag`, `adjRSerr`, `adjRSlag`, `SARMA`).
#' When both robust tests reject, as in Laniyonu (2018), neither simple model
#' suffices and a model with both lags, such as the spatial Durbin model, is the
#' usual next step.
#'
#' The traces are computed from the weights' pairs without forming an
#' \eqn{n \times n}{n x n} matrix. The weights are used as given:
#' row-standardise
#' them first ([spwt()]'s default) to test as most applied work does.
#'
#' Errors: `y` or `x` not finite numbers; `x` with another number of rows
#' than `y` has values; fewer than \eqn{k + 2} units; collinear columns;
#' a fit with no residual; weights as [gmoran()] refuses them, or with no
#' positive weight.
#'
#' @inheritParams cbatt
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, outcome \eqn{y}, design
#' \eqn{X} (\eqn{k} columns), weights \eqn{W}, least squares residuals,
#' \eqn{\sigma^2}{sigma^2}, \eqn{T}, \eqn{M}, \eqn{d_e}, \eqn{d_l} and
#' \eqn{nJ} as above.
#'
#' @section Algorithm:
#' One least squares fit; \eqn{T = \mathrm{tr}(W'W + W^2)}{T = tr(W'W +
#' W^2)} from the weights' pairs; the five statistics in closed form, each
#' referred to its chi-square.
#'
#' @section Assumptions:
#' The tests are score tests under normal, homoskedastic errors and the
#' given weights; they are large-sample, and each tests one alternative
#' (error or lag) of the weights used.
#'
#' @param x The covariates: a numeric vector, matrix or data frame, one row
#'   per unit (no intercept column when `int = TRUE`).
#' @param w The weights: [spwt()]'s list, an spdep `listw` object, or an
#'   `n x n` matrix of weights from 0 (zero diagonal).
#' @inheritParams sarml
#' @return A list: `moran`, a named vector (`i`, `e`, `v`, `z`, `p`, the
#'   upper normal tail of `z`); `lm`, a data frame of the five Lagrange
#'   multiplier tests (`test`, `stat`, `df`, `p`, the upper chi-squared
#'   tail); `fit` (`n`, `k`, `s2` the residual variance \eqn{e'e/n}{e'e /
#'   n}, `s0` the sum of the weights).
#' @references
#'   Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
#'   Applications*. Pion, London. ISBN 0-85086-081-4.
#'
#'   Anselin, L. (1988). Lagrange multiplier test diagnostics for spatial
#'   dependence and spatial heterogeneity. *Geographical Analysis*, 20(1),
#'   1-17. \doi{10.1111/j.1538-4632.1988.tb00159.x}
#'
#'   Anselin, L., Bera, A. K., Florax, R. and Yoon, M. J. (1996). Simple
#'   diagnostic tests for spatial dependence. *Regional Science and Urban
#'   Economics*, 26(1), 77-104. \doi{10.1016/0166-0462(95)02111-6}
#'
#'   Burridge, P. (1980). On the Cliff-Ord test for spatial correlation.
#'   *Journal of the Royal Statistical Society Series B*, 42(1), 107-108.
#'   \doi{10.1111/j.2517-6161.1980.tb01108.x}
#'
#'   Laniyonu, A. (2018). Coffee shops and street stops: policing
#'   practices in gentrifying neighborhoods. *Urban Affairs Review*, 54(5),
#'   898-930. \doi{10.1177/1078087416689728}
#' @seealso [gmoran()] for Moran's I of a variable; [sarml()] and
#'   [spill()] for the spatial models; [spwt()] for the weights.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' p <- cbind(x = runif(60), y = runif(60))
#' w <- spwt(p, k = 4)
#' x <- rnorm(60)
#' y <- 1 + x + 2 * p[, 1] + rnorm(60, sd = 0.3)
#' lmspd(y, x, w)
#' try(lmspd(y[-1], x, w))
#' @export
lmspd <- function(y, x, w, int = TRUE) {
  f <- "lmspd"
  y <- .cknum(y, "y", f, scalar = FALSE)
  if (is.data.frame(x)) x <- as.matrix(x)
  x <- .cknum(x, "x", f, scalar = FALSE)
  if (is.null(dim(x))) dim(x) <- c(length(x), 1L)
  int <- .ckflag(int, "int", f)
  n <- length(y)
  if (nrow(x) != n) {
    .ckstop(f, "`x` must have one row per value of `y`, %d", n)
  }
  x1 <- if (int) cbind(1, x) else x
  k <- ncol(x1)
  if (n < k + 2L) .ckstop(f, "at least %d units are needed", k + 2L)
  w <- .lanw(w, n, f)
  o <- .Call(C_clab_r_svk, "lanlm", list(y = y, x1 = x1, i = w[["i"]],
                                         j = w[["j"]], w = w[["w"]]))
  switch(o[["rc"]] + 1,
         NULL,
         .ckstop(f, "the columns of `x` are collinear"),
         .ckstop(f, "the fit leaves no residual: `y` is a combination of `x`"),
         .ckstop(f, "`w` has no positive weight: Moran's I is undefined"))
  mo <- o[["moran"]]
  st <- o[["st"]]
  df <- c(1, 1, 1, 1, 2)
  list(moran = c(i = mo[[1L]], e = mo[[2L]], v = mo[[3L]], z = mo[[4L]],
                 p = stats::pnorm(-mo[[4L]])),
       lm = data.frame(test = c("lmerr", "lmlag", "rlmerr", "rlmlag",
                                "sarma"),
                       stat = st, df = df,
                       p = stats::pchisq(st, df, lower.tail = FALSE)),
       fit = c(n = n, k = k, s2 = o[["s2"]], s0 = o[["s0"]]))
}

#' Bayesian ordinal regression with threshold-varying effects
#'
#' The ordered-outcome models of [acatlg()] (`fam = "acat"`, the default)
#' and [gologt()] (`fam = "cum"`), each slope free by threshold unless
#' named in `par`, fitted in a Bayesian way: the model O'Connell and
#' Laniyonu (2025) fit to the security levels and reintegration scores of
#' people in Canadian federal prison, with race and gender effects that
#' differ at the low-to-medium and the medium-to-high threshold. The two
#' families are those of Bürkner and Vuorre (2019), whose tutorial sets out
#' when each fits.
#'
#' Every coefficient (intercepts and slopes) has the prior
#' \eqn{N(0, psd^2)}, independently; `psd = Inf` is a flat prior. This is
#' this function's choice: the paper reports 4,000 posterior samples and
#' an R-hat of 1 for every estimate, which the defaults (4 chains of 1,000
#' draws after 500 of warm-up) reproduce, but it does not state its priors,
#' its software or its sampler. Weak priors matter little in large samples
#' and a great deal in nearly empty cells, where they hold the estimates
#' that maximum likelihood would send to infinity.
#'
#' The sampler is Hamiltonian Monte Carlo (Neal 2011) on the coefficients
#' standardised at the posterior mode: the mode \eqn{m} is found by
#' Newton's method as in [acatlg()] (with the expected information for the
#' cumulative family), \eqn{\Sigma}{Sigma} is the inverse of the information
#' plus
#' the prior precision there, \eqn{\theta = m + Lz}{theta = m + Lz} with
#' \eqn{LL' = \Sigma}{LL' = Sigma}, and the leapfrog runs in \eqn{z} with the
#' step
#' \eqn{\epsilon = \min(1, P^{-1/4})}{epsilon = min(1, P^(-1/4))} (\eqn{P}
#' coefficients) times a
#' uniform factor from 0.8 to 1.2 drawn at each iteration, and
#' \eqn{\lceil 1.5 / \epsilon \rceil}{ceiling(1.5 / epsilon)} steps. Each chain
#' starts at
#' \eqn{z} drawn from \eqn{N(0, 4I)}, overdispersed about the mode (at
#' the mode itself when that draw is an impossible point). A
#' trajectory that reaches an impossible point (a negative probability of
#' the cumulative model) is rejected and counted in `div`. Every random
#' number comes from [cunif()]: the seed of chain \eqn{c} is
#' \eqn{\lfloor 2^{52} u_c \rfloor}{floor(2^52 u_c)}, \eqn{u} = `cunif(chains,
#' seed)`, and
#' the normals are the Box-Muller transforms of its uniforms, so a seed
#' gives the same draws in every language.
#'
#' Each parameter is reported with its posterior mean, median, standard
#' deviation and equal-tailed credible interval, the rank-normalised split
#' R-hat (the larger of the bulk and the folded one) and the bulk effective
#' sample size of Vehtari, Gelman, Simpson, Carpenter and Bürkner (2021),
#' computed as the 'posterior' package computes them (the autocovariances
#' directly rather than by the fast Fourier transform). Values of R-hat
#' above 1.01 mean the chains have not mixed: run longer.
#'
#' This is a compact sampler written for these models, not a replacement
#' for Stan or 'brms'. Its time grows with the number of rows times the
#' number of coefficients times the leapfrog steps: in R, about half a
#' minute for 3,000 rows and 6 coefficients and about two minutes for
#' 10,000 rows and 10 coefficients with the default iterations (measured
#' on one core of a laptop). Predicted probabilities with credible
#' intervals come from [goprob()] on a fit with `keep = TRUE`.
#'
#' Errors: those of [gologt()] for `data`, `y`, `x`, `par` and `lev`;
#' `fam` not one of the two; `psd` not one positive number; `chains`,
#' `iter` or `warm` not whole numbers in range; `seed` not a whole number
#' from 0 below \eqn{2^{53}}; `level` outside (0, 1); `keep` not `TRUE` or
#' `FALSE`; a posterior mode that cannot be found (collinear columns, or a
#' flat prior with a separated level).
#'
#' @inheritParams gologt
#' @section Setting and notation:
#' As in [gologt()] and [acatlg()]: levels \eqn{1, \dots, M}{1, ..., M},
#' the coefficients \eqn{\theta = (\alpha, \beta)}{theta = (a, b)} with
#' independent normal priors of standard deviation `psd`; the estimand is
#' their posterior distribution given the data.
#'
#' @section Assumptions:
#' The likelihood of the chosen family, independent rows, and the stated
#' prior; the posterior summaries are Monte Carlo estimates whose
#' accuracy depends on the chains having mixed.
#'
#' @param fam `"acat"` (adjacent-category) or `"cum"` (cumulative).
#'   Default `"acat"`.
#' @param psd The prior standard deviation of every coefficient, or `Inf`.
#'   Default `5`.
#' @param chains The number of chains, 1 to 64. Default `4`.
#' @param iter The draws kept per chain, from 4. Default `1000`.
#' @param warm The draws discarded at the start of each chain. Default `500`.
#' @param seed The seed, a whole number from 0 below \eqn{2^{53}}; `NULL`
#'   (the default) draws one from R's generator.
#' @param keep `TRUE` to return the draws. Default `FALSE`.
#' @return An object of class `bayord`, a list: `coef`, one row per
#'   parameter (`term`, `thr` as in [gologt()], `est` the posterior mean,
#'   `med`, `sd`, `lo`, `hi`, `rhat`, `ess`); `mode`, the posterior mode
#'   (`est`, and `se` from the information there); `vcov`, the posterior
#'   covariance; `fit` (`acc`, the share of proposals accepted after
#'   warm-up; `div`, the rejected impossible trajectories; `eps`, `steps`,
#'   `chains`, `iter`, `warm`, `psd`, `seed`); `lev`; `n`; `fam`; and with
#'   `keep`, `draws`, a matrix of one row per draw (chain after chain) and
#'   one column per parameter.
#' @references
#'   O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
#'   assessments in Canadian federal prison. *Race and Justice*, 15(3),
#'   428-453. \doi{10.1177/21533687231153993}
#'
#'   Bürkner, P.-C. and Vuorre, M. (2019). Ordinal regression models in
#'   psychology: a tutorial. *Advances in Methods and Practices in
#'   Psychological Science*, 2(1), 77-101. \doi{10.1177/2515245918823199}
#'
#'   Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Bürkner, P.-C.
#'   (2021). Rank-normalization, folding, and localization: an improved
#'   R-hat for assessing convergence of MCMC. *Bayesian Analysis*, 16(2),
#'   667-718. \doi{10.1214/20-BA1221}
#'
#'   Neal, R. M. (2011). MCMC using Hamiltonian dynamics. In *Handbook of
#'   Markov Chain Monte Carlo*, 113-162. Chapman and Hall/CRC.
#'   \doi{10.1201/b10905-6}
#' @seealso [acatlg()] and [gologt()] for maximum likelihood; [goprob()]
#'   for predicted probabilities.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' n <- 300
#' d <- data.frame(black = rbinom(n, 1, 0.4), agec = rnorm(n))
#' e1 <- 0.5 + 0.6 * d$black
#' e2 <- -1 + 0.1 * d$black
#' u <- runif(n)
#' p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
#' p3 <- exp(e1 + e2) * p1
#' d$osl <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
#'                 c("low", "medium", "high"))
#' b <- bayord(d, "osl", c("black", "agec"), par = "agec", iter = 200,
#'             warm = 100, chains = 2, seed = 1, keep = TRUE)
#' b$coef
#' goprob(b, data.frame(black = 0:1, agec = 0))$ratio
#' try(bayord(d, "osl", "black", psd = 0))
#' @export
bayord <- function(data, y, x, par = NULL, fam = c("acat", "cum"),
                   lev = NULL, psd = 5, chains = 4, iter = 1000, warm = 500,
                   seed = NULL, level = 0.95, keep = FALSE) {
  f <- "bayord"
  fam <- .ckmarg("fam", f)
  d <- .lanord(data, y, x, par, lev, f)
  if (!is.numeric(psd) || length(psd) != 1L || is.na(psd) || psd <= 0) {
    .ckstop(f, "`psd` must be one positive number, or Inf")
  }
  chains <- .cknum(chains, "chains", f, min = 1, max = 64, whole = TRUE)
  iter <- .cknum(iter, "iter", f, min = 4, max = 1e6, whole = TRUE)
  warm <- .cknum(warm, "warm", f, min = 0, max = 1e6, whole = TRUE)
  level <- .lanlvl(level, f)
  keep <- .ckflag(keep, "keep", f)
  seed <- .lanseed(seed, f)
  k <- .lanml(d, fam, psd, 100, f, list(chains = chains, iter = iter,
                                         warm = warm, seed = seed,
                                         level = level))
  r <- .lanbo(k, d, level)
  r[["fit"]] <- c(acc = k[["acc"]], div = k[["div"]], eps = k[["eps"]],
                  steps = k[["nl"]], chains = chains, iter = iter,
                  warm = warm, psd = psd, seed = seed)
  r[["fam"]] <- fam
  if (keep) r[["draws"]] <- r[["dr"]]
  r[["dr"]] <- NULL
  structure(r, class = "bayord")
}

#' @export
print.acatlg <- function(x, ...) {
  .golprt(x, "acatlg")
  invisible(x)
}

#' @export
print.bayord <- function(x, ...) {
  f <- x[["fit"]]
  cat("bayord: ", if (identical(x[["fam"]], "acat")) {
    "adjacent-category"
  } else {
    "cumulative"
  }, " logit, ", x[["n"]], " rows, ", length(x[["lev"]]), " levels; ",
  f[["chains"]], " chains of ", f[["iter"]], " draws after ", f[["warm"]],
  ", acceptance ", format(signif(f[["acc"]], 3)),
  if (f[["div"]] > 0) paste0(", ", f[["div"]], " divergent"), "\n", sep = "")
  print(x[["coef"]], row.names = FALSE)
  invisible(x)
}

# The ordered outcome and its covariates, checked as gologt() checks them:
# x1 the design with a column of 1 first, yc the levels from 1, M their
# number, pv 1 for a covariate held parallel.
.lanord <- function(data, y, x, par, lev, f) {
  dd <- .axdat(data, f)
  .axcols(dd, y, "y", f, n = 1L)
  .axcols(dd, x, "x", f)
  xm <- .axmat(dd, x, f)
  .gopar(par, x, f)
  lv <- .golev(dd[[y]], lev, y, f)
  list(x1 = cbind(1, unname(xm)),
       yc = match(as.character(dd[[y]]), as.character(lv)),
       M = length(lv), pv = as.integer(x %in% par),
       lv = as.character(lv), x = x)
}

# A level strictly between 0 and 1.
.lanlvl <- function(level, f) {
  level <- .cknum(level, "level", f)
  if (level <= 0 || level >= 1) {
    .ckstop(f, "`level` must be strictly between 0 and 1")
  }
  level
}

# A seed for cunif(): the one given, checked, or one from R's generator.
.lanseed <- function(seed, f) {
  if (is.null(seed)) {
    return(floor(stats::runif(1) * 2^31))
  }
  .pseed(seed, f)
}

# The mode by Newton's method from the fixed start, each step halved until
# the log posterior does not fall (src/lan.h): th, v (the inverse
# information), ll, iter, conv, the parameters' columns col of x1 (0 the
# intercept) and thresholds thr (0 for all), and stat and df of the Wald
# tests of equal slopes; with b (chains, iter, warm, seed, level) also
# bayord()'s draws: their summaries st, covariance vc and dr, acc, div, eps
# and nl.
.lanml <- function(d, fam, psd, maxit, f, b = NULL) {
  k <- .Call(C_clab_r_svk, "lanml", c(list(
    x1 = d[["x1"]], yc = d[["yc"]], M = d[["M"]], pv = d[["pv"]], fam = fam,
    psd = psd, maxit = maxit
  ), b))
  if (!k[["ok"]]) {
    .ckstop(f, paste("the information matrix is not positive definite:",
                     "collinear columns in `x`, or levels of `y` that the",
                     "covariates separate"))
  }
  k
}

# The table of a maximum-likelihood fit, laid out as gologt()'s.
.lanout <- function(k, d, level) {
  M <- d[["M"]]
  lv <- d[["lv"]]
  lb <- paste(lv[-M], lv[-1L], sep = "|")
  term <- c("(Intercept)", d[["x"]])[k[["col"]] + 1L]
  thr <- c("all", lb)[k[["thr"]] + 1L]
  th <- k[["th"]]
  v <- k[["v"]]
  se <- sqrt(diag(v))
  z <- th / se
  q <- stats::qnorm(0.5 + 0.5 * level)
  nm <- paste(term, thr, sep = ":")
  dimnames(v) <- list(nm, nm)
  list(coef = data.frame(term = term, thr = thr, est = th, se = se, z = z,
                         p = 2 * stats::pnorm(-abs(z)), lo = th - q * se,
                         hi = th + q * se),
       wald = data.frame(term = d[["x"]], stat = k[["stat"]], df = k[["df"]],
                         p = stats::pchisq(k[["stat"]], k[["df"]],
                                           lower.tail = FALSE)),
       vcov = v, lev = lv, n = length(d[["yc"]]))
}

# The model of a fit for goprob(): th, v, pv (1 for a covariate held
# parallel), J, lev, fam, cov (the covariates) and draws (NULL, or one row
# per draw).
.lanfm <- function(fit, x, f) {
  bad <- "`fit` must be a result of gologt(), acatlg(), bayord() or lgtreg()"
  cf <- if (is.list(fit)) fit[["coef"]]
  if (is.data.frame(cf)) {
    return(.lanfmo(fit, bad, f))
  }
  if (!is.numeric(cf) || is.null(names(cf)) || length(cf) < 2L ||
        is.null(fit[["dev"]])) {
    .ckstop(f, bad)
  }
  if (is.null(x)) {
    .ckstop(f, "`x` is needed with a fit of lgtreg(): the matrix it was given")
  }
  x <- .cknum(x, "x", f, scalar = FALSE)
  if (is.null(dim(x))) dim(x) <- c(length(x), 1L)
  if (ncol(x) != length(cf) - 1L) {
    .ckstop(f, "`x` must have the %d columns of the fit", length(cf) - 1L)
  }
  th <- unname(cf)
  o <- .Call(C_clab_r_svk, "lanvc", list(th = th, x1 = cbind(1, x)))
  if (!o[["ok"]]) .ckstop(f, "the covariance of the fit is singular")
  list(th = th, v = o[["v"]], pv = rep(0L, ncol(x)), J = 1L,
       lev = c("0", "1"), fam = "cum", cov = names(cf)[-1L], draws = NULL)
}

# The model of an ordinal fit (gologt(), acatlg(), bayord()).
.lanfmo <- function(fit, bad, f) {
  cf <- fit[["coef"]]
  tm <- cf[["term"]]
  tr <- cf[["thr"]]
  th <- cf[["est"]]
  v <- fit[["vcov"]]
  lv <- fit[["lev"]]
  P <- length(th)
  ok <- is.character(tm) && is.character(tr) && is.numeric(th) && P > 0L &&
    is.matrix(v) && all(dim(v) == P) && is.character(lv)
  J <- if (ok) sum(tm == "(Intercept)") else 0L
  if (!ok || J < 1L || J != length(lv) - 1L) .ckstop(f, bad)
  cv <- unique(tm[tm != "(Intercept)"])
  pv <- as.integer(vapply(cv, function(k) any(tr[tm == k] == "all"), NA))
  dr <- fit[["draws"]]
  if (J * (1L + sum(pv == 0L)) + sum(pv) != P ||
        !(is.null(dr) || (is.matrix(dr) && ncol(dr) == P))) {
    .ckstop(f, bad)
  }
  list(th = th, v = unname(v), pv = pv, J = J, lev = lv,
       fam = if (identical(fit[["fam"]], "acat")) "acat" else "cum",
       cov = cv, draws = if (!is.null(dr)) unname(dr))
}

# The profiles as rows of the design (a column of 1 first).
.lanat <- function(at, cv, f) {
  at <- .axdat(at, f, "at")
  miss <- setdiff(cv, names(at))
  if (length(miss)) .ckstop(f, "`at` has no column for %s", toString(miss))
  cbind(1, unname(.axmat(at, cv, f)))
}

# The three tables of goprob(), from the twelve columns a (profile-major).
.lanfr <- function(np, ot, ref, lev, a) {
  M <- length(lev)
  k <- length(ot)
  pc <- function(o) {
    data.frame(prof = rep(as.integer(ot), each = M),
               ref = rep(as.integer(ref), k * M), lev = rep(lev, k))
  }
  pr <- data.frame(prof = rep(seq_len(np), each = M), lev = rep(lev, np),
                   p = a[[1L]], se = a[[2L]], lo = a[[3L]], hi = a[[4L]])
  df <- cbind(pc(ot), d = a[[5L]], se = a[[6L]], lo = a[[7L]],
              hi = a[[8L]])
  rt <- cbind(pc(ot), r = a[[9L]], se = a[[10L]], lo = a[[11L]],
              hi = a[[12L]])
  list(prob = pr, diff = df, ratio = rt)
}

# The summaries of bayord()'s draws.
.lanbo <- function(k, d, level) {
  st <- k[["st"]]
  vc <- k[["vc"]]
  dr <- k[["dr"]]
  o <- .lanout(k, d, level)
  cf <- o[["coef"]]
  nm <- paste(cf[["term"]], cf[["thr"]], sep = ":")
  dimnames(vc) <- list(nm, nm)
  colnames(dr) <- nm
  list(coef = data.frame(term = cf[["term"]], thr = cf[["thr"]],
                         est = st[, 1L], med = st[, 2L], sd = st[, 3L],
                         lo = st[, 4L], hi = st[, 5L], rhat = st[, 6L],
                         ess = st[, 7L]),
       mode = data.frame(term = cf[["term"]], thr = cf[["thr"]],
                         est = cf[["est"]], se = cf[["se"]]),
       vcov = vc, lev = o[["lev"]], n = o[["n"]], dr = dr)
}

# The weights as pairs sorted by unit then neighbour: i, j and w; the
# checks and words of gmoran()'s reader.
.lanw <- function(w, n, f) {
  e <- if (is.list(w) && !is.null(w[["neighbours"]])) {
    .lanwl(w, n, f)
  } else if (is.matrix(w)) {
    .lanwm(w, n, f)
  } else {
    .lanws(w, n, f)
  }
  if (!all(is.finite(e[["w"]]) & e[["w"]] >= 0)) {
    .ckstop(f, "`w` must hold finite weights from 0")
  }
  o <- order(e[["i"]], e[["j"]])
  i <- e[["i"]][o]
  j <- e[["j"]][o]
  if (any(i == j)) .ckstop(f, "a unit cannot be its own neighbour in `w`")
  key <- (i - 1) * n + j
  if (anyDuplicated(key)) .ckstop(f, "`w` lists a pair of units twice")
  list(i = i, j = j, w = as.numeric(e[["w"]][o]))
}

# An spdep listw.
.lanwl <- function(w, n, f) {
  nb <- w[["neighbours"]]
  wt <- w[["weights"]]
  if (length(nb) != n || length(wt) != n) {
    .ckstop(f, "`w` must have one row of neighbours and weights per unit")
  }
  i <- j <- v <- numeric(0)
  for (a in seq_len(n)) {
    b <- nb[[a]]
    if (!is.numeric(b) || any(b != floor(b))) {
      .ckstop(f, "`w` must have integer neighbour lists")
    }
    if (length(b) == 1L && b == 0) next
    if (!is.numeric(wt[[a]]) || length(wt[[a]]) != length(b)) {
      .ckstop(f, "`w` must have one weight per neighbour")
    }
    if (any(b < 1 | b > n)) {
      .ckstop(f, "`w` names a neighbour outside 1 to %d", n)
    }
    i <- c(i, rep(a, length(b)))
    j <- c(j, b)
    v <- c(v, wt[[a]])
  }
  list(i = i, j = j, w = v)
}

# An n x n matrix.
.lanwm <- function(w, n, f) {
  if (!identical(dim(w), c(n, n))) {
    .ckstop(f, "`w` must be a %d x %d matrix", n, n)
  }
  if (!is.numeric(w) || !all(is.finite(w))) {
    .ckstop(f, "`w` must hold finite weights from 0")
  }
  if (any(diag(w) != 0)) .ckstop(f, "a unit cannot be its own neighbour in `w`")
  k <- which(w != 0, arr.ind = TRUE)
  list(i = k[, 1L], j = k[, 2L], w = w[k])
}

# The list spwt() returns.
.lanws <- function(w, n, f) {
  if (!is.list(w) || is.null(w[["n"]])) {
    .ckstop(f, paste("`w` must be the list spwt() returns, an spdep listw",
                     "or a matrix"))
  }
  if (!identical(as.numeric(w[["n"]]), as.numeric(n))) {
    .ckstop(f, "`w` is for %g units, not %d", as.numeric(w[["n"]])[[1L]], n)
  }
  i <- w[["i"]]
  j <- w[["j"]]
  if (!is.numeric(i) || !is.numeric(j) || length(i) != length(j) ||
        !is.numeric(w[["w"]]) || length(w[["w"]]) != length(i) ||
        any(i < 1 | j < 1 | i > n | j > n | i != floor(i) | j != floor(j))) {
    .ckstop(f, "`w$i` and `w$j` must be unit numbers from 1 to %d", n)
  }
  list(i = i, j = j, w = w[["w"]])
}
