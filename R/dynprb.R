#' Dynamic random-effects probit: state dependence against heterogeneity
#'
#' People who offended (or were victimised) last period are more likely
#' to do so this period. Either the event itself changes what follows (state
#' dependence: contagion in a criminal career, the boost of repeat
#' victimisation), or the same people are at higher risk throughout
#' (heterogeneity: the flag), and a regression on the lagged outcome
#' alone cannot tell which (Heckman 1981; Nagin and Paternoster 2000).
#' `dynprb()` fits the dynamic probit with a random intercept for each
#' person by maximum likelihood, with Wooldridge's (2005) treatment of
#' the first period, and reports the coefficient and the average partial
#' effect of the lagged outcome net of the heterogeneity, the share of
#' the variance that is heterogeneity, the test that there is none, and
#' the pooled probit for comparison.
#'
#' @section Setting and notation:
#' Person \eqn{i = 1, \dots, n}{i = 1, ..., n} is seen in periods
#' \eqn{t}; \eqn{y_{it} \in \{0, 1\}}{y_it in {0, 1}} is the outcome,
#' \eqn{x_{it}}{x_it} the covariates (`x`), \eqn{y_{i0}}{y_i0} the
#' person's first observed outcome and \eqn{T_i} the set of the
#' person's periods that enter (below), \eqn{N = \sum_i |T_i|}{N = sum_i
#' |T_i|}. The model is
#' \deqn{y_{it} = 1\{\gamma y_{i,t-1} + x_{it}^\top \beta + c_i +
#'   e_{it} > 0\}, \qquad e_{it} \sim N(0, 1) \ \mbox{independent},}{
#'   y_it = 1(gamma y_i,t-1 + x_it' beta + c_i + e_it > 0), e_it ~ N(0,
#'   1) independent,}
#' with a person effect \eqn{c_i}. Because the first outcome of a
#' person seen part-way through a career depends on \eqn{c_i} too, the
#' effect is modelled given it (Wooldridge 2005):
#' \deqn{c_i = a_0 + a_1 y_{i0} + \bar x_i^\top a_2 + \sigma u_i, \qquad
#'   u_i \sim N(0, 1),}{c_i = a_0 + a_1 y_i0 + xbar_i' a_2 + sigma u_i,
#'   u_i ~ N(0, 1),}
#' \eqn{\bar x_i}{xbar_i} the person's means of the covariates over
#' \eqn{T_i} (the periods after the first, as Rabe-Hesketh and Skrondal
#' 2013 advise: means that include the first period bias the estimates
#' in short panels). Writing \eqn{z_{it} = (y_{i,t-1}, x_{it}, 1,
#' y_{i0}, \bar x_i)}{z_it = (y_i,t-1, x_it, 1, y_i0, xbar_i)} and
#' \eqn{\theta = (\gamma, \beta, a_0, a_1, a_2)}{theta = (gamma, beta,
#' a_0, a_1, a_2)}, the parameters are \eqn{\theta}{theta} (rows `lag`,
#' the covariates, `(Intercept)`, `y0`, `m.<covariate>` of `coef`) and
#' \eqn{\sigma \ge 0}{sigma >= 0} (row `sigma`), the standard deviation
#' of the person effect on the scale on which the error has variance 1.
#' The coefficients are on the scale of the latent index given the
#' person effect; dividing by \eqn{\sqrt{1 + \sigma^2}}{sqrt(1 +
#' sigma^2)} gives the population-averaged scale of a pooled probit.
#'
#' @section Estimator:
#' \eqn{(\hat\theta, \hat\sigma)}{(theta^, sigma^)} maximise the
#' log-likelihood \eqn{\ell = \sum_i \log L_i}{l = sum_i log L_i},
#' \deqn{L_i(\theta, \sigma) = \int_{-\infty}^{\infty} \prod_{t \in T_i}
#'   \Phi\{q_{it} (z_{it}^\top \theta + \sigma u)\}\, \phi(u)\, du,
#'   \qquad q_{it} = 2 y_{it} - 1,}{L_i(theta, sigma) = integral of
#'   prod_(t in T_i) Phi(q_it (z_it' theta + sigma u)) phi(u) du, q_it =
#'   2 y_it - 1,}
#' \eqn{\Phi}{Phi} and \eqn{\phi}{phi} the standard normal distribution
#' and density. The integral is computed by adaptive Gauss-Hermite
#' quadrature (Liu and Pierce 1994): with \eqn{\hat u_i}{u^_i} the mode
#' in \eqn{u} of the logarithm of the integrand \eqn{f_i(u)}, \eqn{\hat
#' s_i = \{-\partial^2 \log f_i(\hat u_i) / \partial u^2\}^{-1/2}}{s^_i
#' = (-d2 log f_i(u^_i) / du2)^(-1/2)}, and \eqn{(a_k, \omega_k)}{(a_k,
#' omega_k)}, \eqn{k = 1, \dots, nq}{k = 1, ..., nq}, the nodes and
#' weights of the Gauss-Hermite rule for the weight \eqn{e^{-a^2}}{
#' exp(-a^2)},
#' \deqn{L_i \approx \sqrt2\, \hat s_i \sum_{k=1}^{nq} \omega_k\,
#'   e^{a_k^2}\, f_i(\hat u_i + \sqrt2\, \hat s_i a_k).}{L_i ~ sqrt(2)
#'   s^_i sum_(k=1)^nq omega_k exp(a_k^2) f_i(u^_i + sqrt(2) s^_i a_k).}
#' `loglik` is this approximation at the estimates. `pool` is the
#' probit of \eqn{y_{it}}{y_it} on the same \eqn{z_{it}}{z_it} with
#' \eqn{\sigma = 0}{sigma = 0} (its log-likelihood is `loglik0`).
#'
#' @section Variance and intervals:
#' With \eqn{g_i} the score of person \eqn{i} and \eqn{H} the Hessian
#' of \eqn{\ell}{l} in \eqn{(\theta, \sigma)}{(theta, sigma)}, computed
#' analytically at the quadrature nodes (the nodes held fixed),
#' \deqn{\mathrm{var} = (-H)^{-1}, \qquad \mathrm{rvar} = (-H)^{-1}
#'   \Big(\sum_i g_i g_i^\top\Big) (-H)^{-1},}{var = (-H)^-1, rvar =
#'   (-H)^-1 (sum_i g_i g_i') (-H)^-1,}
#' the inverse observed information and the sandwich with the persons
#' as clusters (no small-sample factor). `se` and `rse` are the square
#' roots of their diagonals; `z`, `p` (two-sided normal) and the
#' interval \eqn{\hat\theta_k \pm z_{(1 + level)/2}\,
#' \mathrm{se}_k}{theta^_k +/- z se_k} use `se`. For `sigma` no `z` or
#' `p` is given (the value 0 is on the boundary; see the test below),
#' and its interval is the Wald interval on the natural scale, not
#' truncated at 0.
#'
#' @section Average partial effect and the share of heterogeneity:
#' With \eqn{m_{it} = z_{it}^\top \hat\theta - \hat\gamma
#' y_{i,t-1}}{m_it = z_it' theta^ - gamma^ y_i,t-1}, the index without
#' the lag, the effect of the lagged outcome on the probability of the
#' outcome, averaged over the person effect and over the rows, is
#' \deqn{\widehat{\mathrm{APE}} = \frac1N \sum_i \sum_{t \in T_i}
#'   \Big[\Phi\Big(\frac{\hat\gamma + m_{it}}{\sqrt{1 +
#'   \hat\sigma^2}}\Big) - \Phi\Big(\frac{m_{it}}{\sqrt{1 +
#'   \hat\sigma^2}}\Big)\Big],}{APE = mean over i, t of Phi((gamma^ +
#'   m_it) / sqrt(1 + sigma^2)) - Phi(m_it / sqrt(1 + sigma^2)),}
#' with standard errors \eqn{(\nabla^\top V \nabla)^{1/2}}{sqrt(grad' V
#' grad)} by the delta method, \eqn{\nabla}{grad} the gradient of the
#' expression in \eqn{(\theta, \sigma)}{(theta, sigma)} with the
#' covariates taken as fixed and \eqn{V} `var` (`se`) or `rvar`
#' (`rse`); the interval is \eqn{\pm z\,\mathrm{se}}{+/- z se}. `pool`
#' of `ape` is the same expression at the pooled probit (\eqn{\sigma =
#' 0}{sigma = 0}). `rho` is \eqn{\hat\sigma^2 / (1 + \hat\sigma^2)}{
#' sigma^2 / (1 + sigma^2)}, the share of the variance of \eqn{\sigma
#' u_i + e_{it}}{sigma u_i + e_it} that is the person's, equal to the
#' correlation of that composite error between two periods.
#'
#' @section Test of no heterogeneity:
#' \eqn{H_0: \sigma = 0}{H0: sigma = 0} against \eqn{\sigma > 0}{sigma >
#' 0} by the likelihood-ratio statistic `lr` \eqn{= 2 (\ell -
#' \ell_0)}{= 2 (l - l0)}, \eqn{\ell_0}{l0} the pooled probit's, taken
#' as 0 when at most \eqn{10^{-10} \max(1, |\ell_0|)}{1e-10 max(1, |l0|)}
#' (negative, or a difference at the rounding of the two log-likelihoods).
#' The null value is on the boundary of the parameter space, so the
#' asymptotic reference distribution is the equal mixture of a point mass
#' at 0 and a chi-square on 1 degree of
#' freedom (Self and Liang 1987): `plr` is \eqn{\frac12 P(\chi^2_1 >
#' lr)}{P(chisq_1 > lr) / 2}, and 1 when `lr` is 0. A lag coefficient
#' that falls from the pooled probit (`pool`) to this fit is the part
#' of the apparent state dependence that heterogeneity explains.
#'
#' @section Algorithm:
#' The pooled probit is fitted by Newton-Raphson from 0. The
#' random-effects likelihood is maximised by Newton-Raphson from the
#' pooled coefficients times \eqn{\sqrt{1.25}}{sqrt(1.25)} and
#' \eqn{\sigma = 0.5}{sigma = 0.5}, in \eqn{\sigma}{sigma} itself (the
#' likelihood is even in it; the absolute value is reported). At each
#' evaluation the modes \eqn{\hat u_i}{u^_i} are found by Newton's
#' method (at most 50 steps, to 1e-10) and the score and Hessian are
#' computed analytically with the nodes held fixed. A step is halved,
#' up to 20 times, while it lowers the likelihood, unless its largest
#' element is below 0.001, when it is taken whole; where \eqn{-H} is
#' not positive definite the outer product of the scores replaces it.
#' The iterations end when the largest element of a step is below
#' `tol` (`conv` 1), after `maxit` steps, or when no step raises the
#' likelihood (`conv` 0, with a warning). One evaluation costs of the
#' order of \eqn{N \cdot nq \cdot p^2}{N nq p^2} operations for \eqn{p}
#' parameters. After the fit one Newton step is computed with \eqn{2\,
#' nq}{2 nq} points: `qchk` is the largest change of an estimate in
#' units of its standard error, and a warning is given when it passes
#' 0.01 (raise `nq`).
#'
#' @section Which rows enter:
#' The periods must be equally spaced: the smallest gap between two
#' distinct values of `time` is the period, and every time must be a
#' whole number of periods from the first. A row enters (is in
#' \eqn{T_i}) when its outcome and covariates are observed and the same
#' person's outcome one period earlier is observed. \eqn{y_{i0}}{y_i0}
#' is the person's first observed outcome, whenever that is, so panels
#' may be unbalanced at either end. After a gap (a missing period, or
#' an outcome that is `NA`) the next row has no lagged outcome and is
#' left out; the rows after it enter again, with the same
#' \eqn{y_{i0}}{y_i0} and person effect: the gap is taken as unrelated
#' to the outcome. A person with no row that enters is dropped
#' (`ndrop`). A mean \eqn{\bar x}{xbar} (or \eqn{y_{i0}}{y_i0}) that is
#' constant or a linear combination of the other columns (the mean of a
#' covariate that does not change over time, of a period indicator in
#' a balanced panel) is left out and named in `notes`.
#'
#' @section Assumptions:
#' Given \eqn{y_{i0}}{y_i0} and \eqn{\bar x_i}{xbar_i} the person effect
#' is normal with constant variance and independent of the covariates
#' in every period (strict exogeneity: no feedback from past outcomes
#' to later covariates); the errors are independent standard normal;
#' the dynamics are of first order with a coefficient common to all
#' persons. State dependence is identified from these assumptions and
#' the functional form: a wrong distribution of the person effect, or
#' serially correlated errors, shows up as state dependence. A positive
#' \eqn{\gamma}{gamma} for recorded events (arrests) may be the
#' recording (surveillance of known people) rather than behaviour.
#' Heckman's (1981) own estimator, a separate equation for the first
#' period, is not offered (Stewart 2007 applies both).
#'
#' @section Edge cases:
#' Missing outcomes and covariates mark rows as not observed; missing
#' `id` or `time`, two rows of a person in one period, and unequal
#' spacing are refused. A lagged outcome that is the same in every row,
#' a constant covariate, or a covariate that is a linear combination of
#' earlier ones is refused, naming it; so is a pooled probit without a
#' finite maximum (an outcome predicted perfectly). When \eqn{\hat
#' \sigma}{sigma^} is 0 or close to it the fit is the pooled probit and
#' the standard error of `sigma` means little.
#'
#' @section Relation to other software:
#' The estimates are those of a random-intercept probit of the outcome
#' on \eqn{z_{it}}{z_it}: `lme4::glmer(y ~ lag + x + y0 + mx + (1 | id),
#' family = binomial("probit"), nAGQ = nq)` gives them to the tolerance
#' of its optimiser. It is the model that Stata's `xtprobit, re` fits
#' to the same columns (not compared here).
#'
#' @param d A data frame in long form, one row per person and period.
#' @param id The name of the column that identifies the person.
#' @param y The name of the 0/1 outcome column (`NA` where not observed).
#' @param time The name of the period column: numbers, equally spaced.
#'   Default `"time"`.
#' @param x `NULL` or the names of the covariate columns: numbers (`NA`
#'   where not observed). `NULL`, the default, fits the model with the
#'   lagged outcome, `y0` and the intercept only.
#' @param nq The number of quadrature points: a whole number from 2 to
#'   200. Default `12`.
#' @inheritParams coxphr
#' @param maxit The most Newton-Raphson iterations: a whole number from
#'   1. Default `100`.
#' @param tol The largest change of a parameter in a step that ends the
#'   iterations: one positive number. Default `1e-8`.
#' @return An object of class `dynprb`, a list: `coef`, one row per
#'   parameter (`term`: `lag`, the covariates, `(Intercept)`, `y0`,
#'   `m.<covariate>` for the means and `sigma`; `est`, `se`, `rse`, `z`,
#'   `p`, `lo`, `hi`; `z` and `p` are `NA` for `sigma`); `ape`, a named
#'   vector for the lagged outcome (`est`, `se`, `rse`, `lo`, `hi`, and
#'   `pool`, the same effect in the pooled probit); `pool`, the pooled
#'   probit (`term`, `est`, `se`); `stat`, a named vector (`loglik`,
#'   `loglik0` of the pooled probit, `lr`, `plr`, `sigma`, `rho`, `nq`,
#'   `qchk`, `iter`, `conv` 1 when converged, `n` persons, `nobs` rows
#'   that enter, `ndrop`); `var` and `rvar`, the variance matrices;
#'   `notes`, text; and `level`.
#' @references
#'   Heckman, J. J. (1981). The incidental parameters problem and the
#'   problem of initial conditions in estimating a discrete time-discrete
#'   data stochastic process. In C. F. Manski and D. McFadden (eds),
#'   *Structural Analysis of Discrete Data with Econometric
#'   Applications*, 179-195. MIT Press, Cambridge, MA.
#'
#'   Wooldridge, J. M. (2005). Simple solutions to the initial conditions
#'   problem in dynamic, nonlinear panel data models with unobserved
#'   heterogeneity. *Journal of Applied Econometrics*, 20(1), 39-54.
#'   \doi{10.1002/jae.770}
#'
#'   Stewart, M. B. (2007). The interrelated dynamics of unemployment and
#'   low-wage employment. *Journal of Applied Econometrics*, 22(3),
#'   511-531. \doi{10.1002/jae.922}
#'
#'   Rabe-Hesketh, S. and Skrondal, A. (2013). Avoiding biased versions
#'   of Wooldridge's simple solution to the initial conditions problem.
#'   *Economics Letters*, 120(2), 346-349.
#'   \doi{10.1016/j.econlet.2013.05.009}
#'
#'   Liu, Q. and Pierce, D. A. (1994). A note on Gauss-Hermite
#'   quadrature. *Biometrika*, 81(3), 624-629.
#'   \doi{10.1093/biomet/81.3.624}
#'
#'   Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
#'   likelihood estimators and likelihood ratio tests under nonstandard
#'   conditions. *Journal of the American Statistical Association*,
#'   82(398), 605-610. \doi{10.1080/01621459.1987.10478472}
#'
#'   Nagin, D. and Paternoster, R. (2000). Population heterogeneity and
#'   state dependence: state of the evidence and directions for future
#'   research. *Journal of Quantitative Criminology*, 16(2), 117-144.
#'   \doi{10.1023/A:1007502804941}
#' @seealso [gmmpnl()] for the linear dynamic panel model, [gbtrj()] for
#'   groups of trajectories, [rptvic()] for repeat victimisation.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' n <- 300
#' nt <- 6
#' a <- rnorm(n, 0, 0.8)
#' d <- data.frame(id = rep(1:n, each = nt), wave = rep(1:nt, n),
#'                 job = rbinom(n * nt, 1, 0.6))
#' d$y <- 0
#' for (i in seq_len(nrow(d))) {
#'   lag <- if (d$wave[i] == 1) 0 else d$y[i - 1]
#'   d$y[i] <- as.numeric(-0.8 + 0.5 * lag - 0.4 * d$job[i] + a[d$id[i]] +
#'                          rnorm(1) > 0)
#' }
#' r <- dynprb(d, id = "id", y = "y", time = "wave", x = "job")
#' r
#' r$ape
#' try(dynprb(d, id = "id", y = "y", time = "wave", x = "nojob"))
#' @export
dynprb <- function(
  d,
  id,
  y,
  time = "time",
  x = NULL,
  nq = 12,
  level = 0.95,
  maxit = 100,
  tol = 1e-8
) {
  fn <- "dynprb"
  a <- .dpin(d, id, y, time, x, fn)
  nq <- .cknum(nq, "nq", fn, min = 2, max = 200, whole = TRUE)
  level <- .axlevel(level, fn)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  p0 <- .dppool(a[["Z"]], a[["y"]])
  if (is.null(p0)) {
    .ckstop(fn, paste("the pooled probit has no finite maximum: the",
                      "outcome is predicted perfectly by the columns"))
  }
  f <- .dpfit(a, p0[["b"]], nq, maxit, tol)
  f2 <- .dpll(a, f[["par"]], .dpgh(2 * nq))
  v <- .evinv(-f[["H"]])
  qchk <- NA_real_
  v2 <- .evinv(-f2[["H"]])
  if (!is.null(v) && !is.null(v2)) {
    qchk <- max(abs(drop(v2 %*% colSums(f2[["G"]]))) / sqrt(diag(v)))
  }
  .dpwarn(f, v, qchk, nq, fn)
  .dpout(a, f, v, p0, qchk, nq, level)
}

#' @export
print.dynprb <- function(x, ...) {
  s <- x[["stat"]]
  cat(
    "dynprb: ", s[["n"]], " persons, ", s[["nobs"]], " person-periods; ",
    "log-likelihood ", format(s[["loglik"]]),
    if (s[["conv"]] != 1) " (not converged)", "\n", sep = ""
  )
  print(x[["coef"]], row.names = FALSE)
  a <- x[["ape"]]
  cat(
    "average partial effect of the lagged outcome ", format(a[["est"]]),
    " (se ", format(a[["se"]]), "); pooled probit ", format(a[["pool"]]),
    "\nshare of variance from heterogeneity ", format(s[["rho"]]),
    "; test of none: chi-square ", format(s[["lr"]]), ", p ",
    format(s[["plr"]]), "\n", sep = ""
  )
  if (length(x[["notes"]])) {
    cat(paste0("note: ", x[["notes"]], "\n"), sep = "")
  }
  invisible(x)
}

#' The warnings of dynprb().
#' @noRd
.dpwarn <- function(f, v, qchk, nq, fn) {
  if (!is.na(qchk) && qchk > 0.01) {
    warning(fn, ": with ", 2 * nq, " quadrature points an estimate moves ",
            "by ", format(signif(qchk, 2)), " standard errors; raise `nq`",
            if (f[["conv"]] != 1L) " (`conv` is 0)", ".", call. = FALSE)
  } else if (f[["conv"]] != 1L || is.null(v)) {
    warning(fn, ": the likelihood was not maximised (`conv` is 0): ",
            if (is.null(v)) {
              "the information matrix is not positive definite."
            } else {
              "no step raised it, or the iterations ran out."
            }, call. = FALSE)
  }
}

#' The data of dynprb(): the rows that enter (y, the columns Z, the
#' person of each row as a code from 1), the persons and the notes.
#' @noRd
.dpin <- function(d, id, y, time, x, fn) {
  .pnldf(d, fn)
  for (w in c("id", "y", "time")) {
    .pnltxt(get(w), w, fn)
  }
  .dpxnm(x, c(id, time, y), fn)
  .pnlcol(d, c(id, time, y, x), fn)
  if (!nrow(d)) {
    .ckstop(fn, "`d` has no rows")
  }
  t <- d[[time]]
  if (!is.numeric(t) || anyNA(t) || !all(is.finite(t))) {
    .ckstop(fn, "`time` must name a column of numbers, none missing")
  }
  v <- d[[y]]
  if (!(is.numeric(v) || is.logical(v)) || !all(v %in% c(0, 1, NA))) {
    .ckstop(fn, "`y` must name a column of 0 and 1 (or NA)")
  }
  if (anyNA(d[[id]])) {
    .ckstop(fn, "`id` must have no missing values")
  }
  key <- .clkey(d[[id]])
  if (anyDuplicated(.clkey(d[[id]], t))) {
    .ckstop(fn, "a person has two rows for one period")
  }
  .dprows(match(key, unique(key)), .dpper(t, fn), as.numeric(v),
          .dpx(d, x, fn), fn)
}

#' The names of the covariates: distinct, none of the other columns.
#' @noRd
.dpxnm <- function(x, other, fn) {
  if (is.null(x)) {
    return(invisible())
  }
  if (!is.character(x) || !length(x) || anyNA(x) || anyDuplicated(x)) {
    .ckstop(fn, "`x` must be distinct column names")
  }
  if (length(intersect(x, other))) {
    .ckstop(fn, "`x` must not name the `id`, `time` or `y` column")
  }
}

#' The covariates as a matrix, one row per row of d.
#' @noRd
.dpx <- function(d, x, fn) {
  X <- matrix(0, nrow(d), length(x), dimnames = list(NULL, x))
  for (k in x) {
    if (!is.numeric(d[[k]]) || any(is.infinite(d[[k]]))) {
      .ckstop(fn, "column `%s` of `x` must be finite numbers (or NA)", k)
    }
    X[, k] <- d[[k]]
  }
  X
}

#' The period of each time as a whole number from 0.
#' @noRd
.dpper <- function(t, fn) {
  u <- sort(unique(t))
  if (length(u) < 2L) {
    .ckstop(fn, "`time` must hold at least two periods")
  }
  st <- min(diff(u))
  k <- (t - u[1L]) / st
  if (any(abs(k - round(k)) > 1e-8)) {
    .ckstop(fn, paste("`time` must be equally spaced periods: the",
                      "smallest gap is %s and %s is not a multiple of it",
                      "from %s"),
            format(st), format(t[which.max(abs(k - round(k)))]),
            format(u[1L]))
  }
  round(k)
}

#' The rows that enter and their columns. p: person codes; k: periods;
#' y: outcomes or NA; X: covariates.
#' @noRd
.dprows <- function(p, k, y, X, fn) {
  o <- order(p, k)
  p <- p[o]
  k <- k[o]
  y <- y[o]
  X <- X[o, , drop = FALSE]
  n <- length(p)
  prev <- c(FALSE, p[-1L] == p[-n] & k[-1L] == k[-n] + 1)
  ylag <- c(NA, y[-n])
  ylag[!prev] <- NA
  ob <- !is.na(y)
  first <- ob & !duplicated(p * ob + (!ob) * 0)
  y0 <- rep(NA_real_, max(p))
  y0[p[first]] <- y[first]
  use <- ob & !is.na(ylag) & (rowSums(is.na(X)) == 0)
  if (!any(use)) {
    .ckstop(fn, paste("no row has its outcome, its covariates and the",
                      "outcome of the period before observed"))
  }
  pu <- p[use]
  Xu <- X[use, , drop = FALSE]
  Xm <- Xu
  for (j in seq_len(ncol(Xu))) Xm[, j] <- stats::ave(Xu[, j], pu)
  if (ncol(Xm)) colnames(Xm) <- paste0("m.", colnames(Xu))
  Z <- cbind(lag = ylag[use], Xu, y0 = y0[pu], Xm)
  dr <- .dpdrop(Z, ncol(Xu), fn)
  Z <- cbind(Z[, dr[["keep"]], drop = FALSE], `(Intercept)` = 1)
  nm <- colnames(Z)
  top <- c("lag", colnames(Xu), "(Intercept)")
  Z <- Z[, c(top, setdiff(nm, top)), drop = FALSE]
  list(y = y[use], Z = Z, p = match(pu, unique(pu)),
       n = length(unique(pu)), ndrop = max(p) - length(unique(pu)),
       notes = dr[["notes"]])
}

#' The columns of Z to keep: y0 and the means are left out when
#' constant or dependent on the columns before them; the lagged outcome
#' or a covariate in that state is refused.
#' @noRd
.dpdrop <- function(Z, nx, fn) {
  keep <- seq_len(ncol(Z))
  notes <- character()
  one <- rep(1L, nrow(Z))
  repeat {
    j <- .evdep(Z[, keep, drop = FALSE], one)
    if (j == 0L) break
    nm <- colnames(Z)[keep[j]]
    if (keep[j] == 1L) {
      .ckstop(fn, paste("the lagged outcome is the same in every row",
                        "that enters: nothing to estimate"))
    }
    if (keep[j] <= 1L + nx) {
      .ckstop(fn, paste("column `%s` of `x` is constant or a linear",
                        "combination of the columns before it"), nm)
    }
    notes <- c(notes, sprintf(
      "%s is constant or a combination of the other columns: left out",
      nm
    ))
    keep <- keep[-j]
  }
  list(keep = keep, notes = notes)
}

#' log Phi(z) and the derivative of it, phi(z) / Phi(z), for z cut at
#' -35 (below it Phi underflows).
#' @noRd
.dpmills <- function(z) {
  z <- pmax(z, -35)
  lp <- stats::pnorm(z, log.p = TRUE)
  lam <- exp(stats::dnorm(z, log = TRUE) - lp)
  # the curvature lam (lam + z), in (0, 1), at the same cut z: with the
  # uncut z it turns negative below -35
  list(lp = lp, lam = lam, cc = lam * (lam + z))
}

#' The pooled probit of y on Z by Newton-Raphson: coefficients,
#' variance and log-likelihood, or NULL without a finite maximum.
#' @noRd
.dppool <- function(Z, y) {
  q <- 2 * y - 1
  b <- numeric(ncol(Z))
  ll <- -Inf
  for (it in 1:100) {
    eta <- drop(Z %*% b)
    m <- .dpmills(q * eta)
    lam <- q * m[["lam"]]
    v <- .evinv(crossprod(Z * m[["cc"]], Z))
    if (is.null(v)) {
      return(NULL)
    }
    st <- drop(v %*% crossprod(Z, lam))
    ll <- sum(m[["lp"]])
    if (max(abs(st)) < 1e-10) {
      return(list(b = b, v = v, ll = ll))
    }
    b <- b + st
    if (max(abs(b)) > 30) {
      return(NULL)
    }
  }
  NULL
}

#' The Gauss-Hermite rule of n points for the weight exp(-x^2) (Golub-Welsch).
#' @noRd
.dpgh <- function(n) {
  k <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1L)] <- J[cbind(k + 1L, k)] <- sqrt(k / 2)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e[["values"]])
  list(x = e[["values"]][o], w = sqrt(pi) * e[["vectors"]][1L, o]^2)
}

#' The mode of each person's integrand in u and its scale there.
#' @noRd
.dpmode <- function(m, q, p, n, sg) {
  u <- numeric(n)
  h <- rep(1, n)
  for (it in 1:50) {
    eta <- m + sg * u[p]
    ml <- .dpmills(q * eta)
    lam <- q * ml[["lam"]]
    g <- sg * as.numeric(rowsum(lam, p)) - u
    h <- sg^2 * as.numeric(rowsum(ml[["cc"]], p)) + 1
    st <- g / h
    u <- u + st
    if (max(abs(st)) < 1e-10) break
  }
  list(u = u, s = 1 / sqrt(h))
}

#' The log-likelihood at par (the coefficients of Z, then sigma) by
#' adaptive Gauss-Hermite quadrature with the rule gh, the persons'
#' scores G (one row per person) and the Hessian H, the nodes held
#' fixed in the derivatives.
#' @noRd
.dpll <- function(a, par, gh) {
  Z <- a[["Z"]]
  p <- a[["p"]]
  n <- a[["n"]]
  nz <- ncol(Z)
  sg <- par[nz + 1L]
  q <- 2 * a[["y"]] - 1
  m <- drop(Z %*% par[seq_len(nz)])
  md <- .dpmode(m, q, p, n, sg)
  K <- length(gh[["x"]])
  U <- md[["u"]] + sqrt(2) * outer(md[["s"]], gh[["x"]])
  eta <- m + sg * U[p, , drop = FALSE]
  ml <- .dpmills(q * eta)
  lam <- q * ml[["lam"]]
  cc <- ml[["cc"]]
  lw <- rowsum(ml[["lp"]], p) - U^2 / 2 +
    outer(log(sqrt(2) * md[["s"]]) - log(2 * pi) / 2,
          log(gh[["w"]]) + gh[["x"]]^2, "+")
  mx <- apply(lw, 1L, max)
  li <- mx + log(rowSums(exp(lw - mx)))
  pk <- exp(lw - li)
  # the score of each person at each node: columns of Z, then sigma
  S <- array(0, c(n, K, nz + 1L))
  for (j in seq_len(nz)) S[, , j] <- rowsum(lam * Z[, j], p)
  S[, , nz + 1L] <- rowsum(lam, p) * U
  G <- apply(S, 3L, function(s) rowSums(pk * s))
  dim(G) <- c(n, nz + 1L)
  pr <- pk[p, , drop = FALSE]
  Ur <- U[p, , drop = FALSE]
  H <- matrix(0, nz + 1L, nz + 1L)
  i <- seq_len(nz)
  H[i, i] <- -crossprod(Z * rowSums(pr * cc), Z)
  H[i, nz + 1L] <- H[nz + 1L, i] <- -colSums(Z * rowSums(pr * cc * Ur))
  H[nz + 1L, nz + 1L] <- -sum(pr * cc * Ur^2)
  for (j in seq_len(nz + 1L)) {
    for (k in seq_len(j)) {
      v <- sum(pk * S[, , j] * S[, , k]) - sum(G[, j] * G[, k])
      H[j, k] <- H[j, k] + v
      if (k < j) H[k, j] <- H[k, j] + v
    }
  }
  list(ll = sum(li), G = G, H = H)
}

#' Newton-Raphson from the pooled probit b0 scaled to sigma 0.5; a step
#' is halved while it lowers the likelihood, and the information is
#' replaced by the outer product of the scores where it is not positive
#' definite.
#' @noRd
.dpfit <- function(a, b0, nq, maxit, tol) {
  gh <- .dpgh(nq)
  par <- c(b0 * sqrt(1.25), 0.5)
  f <- .dpll(a, par, gh)
  iter <- 0L
  conv <- 0L
  while (iter < maxit && conv == 0L) {
    iter <- iter + 1L
    v <- .evinv(-f[["H"]])
    if (is.null(v)) v <- .evinv(crossprod(f[["G"]]))
    if (is.null(v)) break
    st <- drop(v %*% colSums(f[["G"]]))
    if (max(abs(st)) < tol) conv <- 1L
    # near the maximum the step is taken whole: the derivatives hold the
    # nodes fixed, so the likelihood need not rise by its last digits
    g <- .dpstep(a, par, st, f, gh, max(abs(st)) < 1e-3)
    if (is.null(g)) break
    par <- g[["par"]]
    f <- g[["f"]]
  }
  # sigma enters as sigma^2 only: the fit at -sigma is the fit at sigma,
  # with the sign of its score and cross derivatives flipped (no branch:
  # a sigma that converges to about -1e-16 is a matter of rounding)
  k <- length(par)
  sg <- sign(par[k]) + (par[k] == 0)
  par[k] <- sg * par[k]
  f[["G"]][, k] <- sg * f[["G"]][, k]
  f[["H"]][k, -k] <- sg * f[["H"]][k, -k]
  f[["H"]][-k, k] <- sg * f[["H"]][-k, k]
  c(f, list(par = par, iter = iter, conv = conv))
}

#' The point after the step st from par: the whole step when it is
#' small, otherwise the first of st, st/2, ... that raises the
#' likelihood; NULL when none does.
#' @noRd
.dpstep <- function(a, par, st, f, gh, small) {
  for (h in 0:20) {
    g <- .dpll(a, par + st, gh)
    if (is.finite(g[["ll"]]) && (small || g[["ll"]] > f[["ll"]])) {
      return(list(par = par + st, f = g))
    }
    st <- st / 2
  }
  NULL
}

#' The average partial effect of the lagged outcome (column 1 of Z) at
#' the coefficients b and sigma sg, with its gradient in (b, sigma).
#' @noRd
.dpape <- function(Z, b, sg) {
  sc <- 1 / sqrt(1 + sg^2)
  m0 <- drop(Z %*% b) - b[1L] * Z[, 1L]
  m1 <- m0 + b[1L]
  f1 <- stats::dnorm(m1 * sc)
  f0 <- stats::dnorm(m0 * sc)
  gb <- colMeans((f1 - f0) * sc * Z)
  gb[1L] <- mean(f1 * sc)
  gs <- mean(f1 * m1 - f0 * m0) * (-sg * sc^3)
  list(est = mean(stats::pnorm(m1 * sc) - stats::pnorm(m0 * sc)),
       grad = c(gb, gs))
}

#' The result of dynprb().
#' @noRd
.dpout <- function(a, f, v, p0, qchk, nq, level) {
  nm <- c(colnames(a[["Z"]]), "sigma")
  k <- length(nm)
  par <- f[["par"]]
  if (is.null(v)) v <- matrix(NA_real_, k, k)
  rv <- v %*% crossprod(f[["G"]]) %*% v
  dimnames(v) <- dimnames(rv) <- list(nm, nm)
  se <- sqrt(diag(v))
  z <- stats::qnorm(1 - (1 - level) / 2)
  zs <- par / se
  zs[k] <- NA_real_
  co <- data.frame(term = nm, est = par, se = se, rse = sqrt(diag(rv)),
                   z = zs, p = 2 * stats::pnorm(-abs(zs)),
                   lo = par - z * se, hi = par + z * se)
  ap <- .dpape(a[["Z"]], par[-k], par[k])
  ase <- sqrt(sum(ap[["grad"]] * (v %*% ap[["grad"]])))
  ape <- c(est = ap[["est"]], se = ase,
           rse = sqrt(sum(ap[["grad"]] * (rv %*% ap[["grad"]]))),
           lo = ap[["est"]] - z * ase, hi = ap[["est"]] + z * ase,
           pool = .dpape(a[["Z"]], p0[["b"]], 0)[["est"]])
  # a difference at the rounding of the log-likelihoods is no difference:
  # with sigma at its boundary the two fits agree to their last digits
  lr <- 2 * (f[["ll"]] - p0[["ll"]])
  if (lr <= 1e-10 * max(1, abs(p0[["ll"]]))) lr <- 0
  st <- c(
    loglik = f[["ll"]], loglik0 = p0[["ll"]], lr = lr,
    plr = if (lr > 0) stats::pchisq(lr, 1, lower.tail = FALSE) / 2 else 1,
    sigma = par[k], rho = par[k]^2 / (1 + par[k]^2), nq = nq,
    qchk = qchk, iter = f[["iter"]], conv = f[["conv"]], n = a[["n"]],
    nobs = length(a[["y"]]), ndrop = a[["ndrop"]]
  )
  structure(
    list(
      coef = co, ape = ape,
      pool = data.frame(term = nm[-k], est = p0[["b"]],
                        se = sqrt(diag(p0[["v"]]))),
      stat = st, var = v, rvar = rv, notes = a[["notes"]], level = level
    ),
    class = "dynprb"
  )
}
