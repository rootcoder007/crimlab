#' Logistic regression with a random intercept per group
#'
#' A 0/1 outcome of decisions nested in decision makers or places
#' (searches in officers, detention in courts, prison in judges, force in
#' police services) regressed on covariates with a normal random intercept
#' for each group, by maximum likelihood with adaptive Gauss-Hermite
#' quadrature. Reported are the coefficients as odds ratios within a
#' group, the standard deviation of the intercepts with the intraclass
#' correlation and the median odds ratio, the likelihood-ratio test of no
#' group differences, the empirical-Bayes effect of each group (with a
#' caterpillar `plot()`), and population-averaged probabilities at given
#' profiles. [cntmix()] is the same model for counts; [jdgdsp()] describes
#' the spread between decision makers without covariates.
#'
#' It does not fit random slopes, more than two levels, or crossed
#' groups, and gives no robust (sandwich) covariance.
#'
#' @section Setting and notation:
#' Groups \eqn{j = 1, \dots, J}{j = 1, ..., J} with rows \eqn{i = 1,
#' \dots, n_j}{i = 1, ..., n_j}, \eqn{n = \sum_j n_j}{n = sum_j n_j};
#' outcome \eqn{y_{ij} \in \{0, 1\}}{y_ij in 0, 1}, the row
#' \eqn{x_{ij} \in \mathbb{R}^p}{x_ij in R^p} of the design (a 1, then
#' the covariates; a factor contributes an indicator of each level but the
#' first), a fixed case weight \eqn{w_{ij} \ge 0}{w_ij >= 0} (1 without
#' `w`), \eqn{W = \sum w_{ij}}{W = sum w_ij}. With \eqn{F(t) = 1 / (1 +
#' e^{-t})}{F(t) = 1 / (1 + exp(-t))},
#' \deqn{P(y_{ij} = 1 \mid u_j) = F(x_{ij}^\top\beta + u_j), \qquad u_j
#' \sim N(0, \sigma^2) \ \mathrm{independent},}{P(y_ij = 1 | u_j) = F(x_ij'b
#' + u_j), u_j ~ N(0, sigma^2) independent,}
#' the \eqn{y_{ij}}{y_ij} independent given \eqn{u_j}. The parameters are
#' \eqn{\theta = (\beta, \tau)}{theta = (b, tau)} with \eqn{\tau = \log
#' \sigma}{tau = log sigma}: the scale on which the fit and `vcov` work.
#' `sigma` is the standard deviation \eqn{\sigma}{sigma} (as 'lme4'
#' prints it); Stata's `melogit` reports the variance
#' \eqn{\sigma^2}{sigma^2}. \eqn{\exp(\beta_k)}{exp(b_k)} (`or`) is an
#' odds ratio within a group (at \eqn{u_j} fixed), larger in absolute
#' value than the population-averaged one.
#'
#' @section Estimator:
#' With \eqn{v = u / \sigma}{v = u / sigma}, the likelihood of group
#' \eqn{j} is
#' \deqn{L_j(\theta) = \int_{-\infty}^{\infty} \exp\{h_j(v)\}\, dv, \qquad
#' h_j(v) = \sum_{i} w_{ij} \big[y_{ij} \eta_{ij} - \log(1 +
#' e^{\eta_{ij}})\big] - \frac{v^2}{2} - \frac{1}{2}\log(2\pi),}{L_j(theta)
#' = integral of exp(h_j(v)) dv, h_j(v) = sum_i w_ij (y_ij eta_ij - log(1
#' + exp(eta_ij))) - v^2 / 2 - log(2 pi) / 2,}
#' \eqn{\eta_{ij} = x_{ij}^\top\beta + \sigma v}{eta_ij = x_ij'b + sigma
#' v}. It is approximated by adaptive Gauss-Hermite quadrature (Pinheiro
#' and Bates 1995) with the `nq` nodes \eqn{z_k} and weights \eqn{\omega_k}{
#' omega_k} of the rule for \eqn{\int e^{-z^2} f(z)\, dz}{integral of
#' exp(-z^2) f(z) dz}, centred and scaled at the mode of \eqn{h_j}:
#' \deqn{\tilde L_j = \sqrt{2}\, \hat s_j \sum_{k = 1}^{nq} \omega_k\,
#' e^{z_k^2} \exp\{h_j(\hat v_j + \sqrt{2}\, \hat s_j z_k)\}, \qquad
#' \hat v_j = \arg\max_v h_j(v), \quad \hat s_j = \{-h_j''(\hat
#' v_j)\}^{-1/2},}{L~_j = sqrt(2) s_j sum_k omega_k exp(z_k^2) exp(h_j(v_j
#' + sqrt(2) s_j z_k)), v_j = argmax h_j, s_j = (-h_j''(v_j))^(-1/2),}
#' where \eqn{h_j'(v) = \sigma \sum_i w_{ij}(y_{ij} - \pi_{ij}) - v}{
#' h_j'(v) = sigma sum_i w_ij (y_ij - pi_ij) - v} and \eqn{h_j''(v) =
#' -\sigma^2 \sum_i w_{ij} \pi_{ij}(1 - \pi_{ij}) - 1}{h_j''(v) =
#' -sigma^2 sum_i w_ij pi_ij (1 - pi_ij) - 1}, \eqn{\pi_{ij} =
#' F(\eta_{ij})}{pi_ij = F(eta_ij)}. `nq = 1` (\eqn{z_1 = 0}, \eqn{\omega_1
#' = \sqrt\pi}{omega_1 = sqrt(pi)}) is the Laplace approximation
#' \eqn{\tilde L_j = \sqrt{2\pi}\, \hat s_j \exp\{h_j(\hat v_j)\}}{L~_j =
#' sqrt(2 pi) s_j exp(h_j(v_j))} that [cntmix()] uses (Breslow and Clayton
#' 1993). \eqn{\hat\theta}{theta^} maximises \eqn{\tilde\ell(\theta) =
#' \sum_j \log \tilde L_j}{l~(theta) = sum_j log L~_j}, reported as
#' `loglik`; it is a full log-likelihood, comparable with that of the
#' logistic regression (`ll0`).
#'
#' @section Variance and intervals:
#' \eqn{\hat V = \{-\nabla^2 \tilde\ell(\hat\theta)\}^{-1}}{V = (-Hessian
#' of l~ at theta^)^-1}, the inverse observed information of
#' \eqn{(\beta, \tau)}{(b, tau)} (`vcov`). For the coefficients, `z`
#' \eqn{= \hat\beta / se}{= b / se}, `p` \eqn{= 2\Phi(-|z|)}{= 2
#' pnorm(-|z|)}, and the interval of `or` is \eqn{\exp(\hat\beta \pm z_{(1
#' + c)/2}\, se)}{exp(b +- qnorm((1 + c) / 2) se)} at `level` \eqn{c}.
#' For the spread, the interval is formed on the log scale and
#' transformed: with \eqn{se_\tau}{se_tau} the standard error of
#' \eqn{\hat\tau}{tau^},
#' \deqn{\sigma: \ \hat\sigma \exp(\pm z\, se_\tau), \qquad se(\hat\sigma)
#' = \hat\sigma\, se_\tau,}{sigma: sigma^ exp(+- z se_tau), se(sigma^) =
#' sigma^ se_tau,}
#' and the two measures below, increasing in \eqn{\sigma}{sigma}, take
#' their interval from its ends. The intraclass correlation on the latent
#' scale (the share of the variance of the latent propensity
#' \eqn{x^\top\beta + u + \varepsilon}{x'b + u + e},
#' \eqn{\varepsilon}{e} standard logistic with variance \eqn{\pi^2 /
#' 3}{pi^2 / 3}, that lies between groups) and the median odds ratio of
#' Larsen and Merlo (2005) are
#' \deqn{\rho = \frac{\sigma^2}{\sigma^2 + \pi^2 / 3}, \qquad MOR =
#' \exp\{\sqrt{2\sigma^2}\, \Phi^{-1}(0.75)\}:}{rho = sigma^2 / (sigma^2 +
#' pi^2 / 3), MOR = exp(sqrt(2 sigma^2) qnorm(0.75)):}
#' the MOR is the median, over pairs of groups drawn at random, of the
#' odds ratio between the same person in the group of higher and of lower
#' propensity (the difference of two intercepts is \eqn{N(0,
#' 2\sigma^2)}{N(0, 2 sigma^2)}; the median of its absolute value is
#' \eqn{\sqrt{2\sigma^2}\, \Phi^{-1}(0.75)}{sqrt(2 sigma^2) qnorm(0.75)}).
#'
#' @section Test of no group differences:
#' `lr` tests \eqn{H_0: \sigma = 0}{H0: sigma = 0} against \eqn{\sigma >
#' 0}{sigma > 0} with \eqn{LR = 2\{\tilde\ell(\hat\theta) -
#' \ell_0\}}{LR = 2 (l~(theta^) - l0)}, \eqn{\ell_0}{l0} the maximised
#' log-likelihood of the logistic regression without random intercepts.
#' As 0 is on the boundary of the parameter space, the asymptotic null
#' distribution is the mixture \eqn{\frac{1}{2}\chi^2_0 +
#' \frac{1}{2}\chi^2_1}{1/2 chi-square(0) + 1/2 chi-square(1)} (Self and
#' Liang 1987), so
#' \deqn{p = \frac{1}{2} P(\chi^2_1 > LR) \ \ (LR > 0), \qquad p = 1 \ \
#' (LR = 0).}{p = P(chi-square(1) > LR) / 2 for LR > 0, p = 1 for LR = 0.}
#'
#' @section Group effects and predicted probabilities:
#' `re` holds, for each group, summaries of the posterior of \eqn{u_j =
#' \sigma v}{u_j = sigma v} given its data at \eqn{\hat\theta}{theta^},
#' whose density in \eqn{v} is \eqn{\exp\{h_j(v)\} / L_j}{exp(h_j(v)) /
#' L_j}: the mode \eqn{\hat\sigma \hat v_j}{sigma^ v_j} (the conditional
#' mode 'lme4' reports), and the mean and standard deviation by the same
#' quadrature,
#' \deqn{E(v \mid y_j) \approx \sum_k q_{jk} v_{jk}, \quad Var(v \mid
#' y_j) \approx \sum_k q_{jk} v_{jk}^2 - \Big(\sum_k q_{jk}
#' v_{jk}\Big)^2, \quad q_{jk} \propto \omega_k e^{z_k^2} \exp\{h_j(
#' v_{jk})\},}{E(v | y_j) ~ sum_k q_jk v_jk, Var(v | y_j) ~ sum_k q_jk
#' v_jk^2 - (sum_k q_jk v_jk)^2, q_jk proportional to omega_k exp(z_k^2)
#' exp(h_j(v_jk)),}
#' \eqn{v_{jk} = \hat v_j + \sqrt{2}\, \hat s_j z_k}{v_jk = v_j + sqrt(2)
#' s_j z_k}, \eqn{\sum_k q_{jk} = 1}{sum_k q_jk = 1}, times
#' \eqn{\hat\sigma}{sigma^} (for `nq = 1`: the mode and \eqn{\hat\sigma
#' \hat s_j}{sigma^ s_j}), with the interval mean \eqn{\pm z}{+- z} sd.
#' They take \eqn{\hat\theta}{theta^} as known (no allowance for its
#' error) and are shrunk towards 0, the more so the smaller the group.
#' `plot()` draws them in order with their intervals.
#'
#' With `at`, `prob` gives for each profile \eqn{x} the probability in
#' the median group, `cond` \eqn{= F(x^\top\hat\beta)}{= F(x'b)}, and the
#' population-averaged probability
#' \deqn{p(x) = \int F(x^\top\hat\beta + \hat\sigma v)\, \phi(v)\,
#' dv,}{p(x) = integral of F(x'b + sigma v) phi(v) dv,}
#' by the trapezoid rule on the 2001 points \eqn{v = -9, -8.991, \dots,
#' 9}{v = -9, -8.991, ..., 9} (the integrand is analytic, so the rule
#' converges geometrically: exact to rounding for \eqn{\sigma}{sigma}
#' below 50). Its standard error is by the delta method, \eqn{\sqrt{g^\top
#' \hat V g}}{sqrt(g' V g)}, with
#' \deqn{\frac{\partial p}{\partial \beta} = x \int F'(\cdot)\, \phi(v)\,
#' dv, \qquad \frac{\partial p}{\partial \tau} = \sigma \int v\,
#' F'(\cdot)\, \phi(v)\, dv, \qquad F' = F(1 - F),}{dp / db = x integral
#' of F'(.) phi(v) dv, dp / dtau = sigma integral of v F'(.) phi(v) dv,
#' F' = F (1 - F),}
#' and the interval \eqn{p \pm z\, se}{p +- z se} cut at 0 and 1. `p` is
#' nearer 1/2 than `cond`.
#'
#' @section Algorithm:
#' The nodes \eqn{z_k} are the eigenvalues of the symmetric tridiagonal
#' Jacobi matrix with off-diagonal \eqn{\sqrt{k / 2}}{sqrt(k / 2)}
#' (Golub and Welsch 1969), made symmetric, and \eqn{\omega_k e^{z_k^2} =
#' 1 / \sum_{m = 0}^{nq - 1} \psi_m(z_k)^2}{omega_k exp(z_k^2) = 1 /
#' sum_(m < nq) psi_m(z_k)^2} from the orthonormal Hermite functions
#' \eqn{\psi_m}{psi_m} by their three-term recurrence, which keeps the
#' small weights accurate. Each \eqn{\hat v_j}{v_j} is found by Newton's
#' method from 0 (\eqn{h_j} is strictly concave; steps capped at 2, to
#' \eqn{10^{-13}}{1e-13}). \eqn{\tilde\ell}{l~} is maximised by Newton's
#' method on \eqn{(\beta, \tau)}{(b, tau)} from the logistic regression
#' without random intercepts and \eqn{\tau = 0}{tau = 0}
#' (\eqn{\sigma = 1}{sigma = 1}), with the exact gradient of
#' \eqn{\tilde\ell}{l~} (the derivative of the formula above, including
#' \eqn{\partial \hat v_j / \partial\theta = -h_{j, v\theta} / h_j''}{
#' dv_j / dtheta = -h_j,vtheta / h_j''} and \eqn{\partial \hat s_j /
#' \partial\theta = \frac{1}{2} \hat s_j^3\, d h_j''(\hat v_j) /
#' d\theta}{ds_j / dtheta = s_j^3 (d h_j''(v_j) / dtheta) / 2}) and its
#' Hessian by central differences of that gradient (steps \eqn{10^{-5}(1
#' + |\theta_k|)}{1e-5 (1 + |theta_k|)}); the diagonal of the system is
#' inflated when it is not positive definite, and a step is halved (at
#' most 30 times) while it lowers \eqn{\tilde\ell}{l~}. It stops,
#' converged, when no parameter moves by more than \eqn{10^{-9}(1 +
#' |\theta_k|)}{1e-9 (1 + |theta_k|)}, or after 200 steps (`conv` 0, with
#' a note). The Hessian for \eqn{\hat V}{V} is by Richardson
#' extrapolation of the differences at steps \eqn{10^{-3}}{1e-3} and
#' \eqn{5 \times 10^{-4}}{5e-4} times \eqn{(1 + |\theta_k|)}{(1 +
#' |theta_k|)}. One evaluation costs \eqn{O(nq \cdot n p)}{O(nq n p)}.
#'
#' `stab` reports the stability of the quadrature: the model is fitted
#' again with \eqn{2\, nq}{2 nq} nodes from \eqn{\hat\theta}{theta^};
#' `dll` is the change of the log-likelihood and `dmax` the largest
#' change of an estimate (\eqn{\beta}{b} and \eqn{\tau}{tau}) in units of
#' its standard error. A note is added when `dmax` exceeds 0.01: raise
#' `nq`. Large groups and large \eqn{\sigma}{sigma} need more nodes;
#' Laplace is biased towards 0 for small groups.
#'
#' @section Assumptions:
#' The random intercepts are normal, independent between groups and
#' independent of the covariates (a covariate correlated with the group
#' effects biases its coefficient: add its group mean, or use group
#' indicators); the outcomes are independent within a group given its
#' intercept; the logit is linear in \eqn{x}; the weights are frequencies
#' of rows. Inference is asymptotic in the number of groups \eqn{J}: with
#' few groups \eqn{\hat\sigma}{sigma^} is biased downwards and its
#' interval, though formed on the log scale, is rough.
#'
#' @section Edge cases:
#' Missing values are refused. Rows of weight 0 are left out. Groups of
#' one row and groups whose outcomes are all 0 or all 1 are used as they
#' are (their effects are finite and shrunk towards 0), but one group
#' must have two rows and there must be two groups. When the steps take
#' \eqn{\sigma}{sigma} below 0.001 the maximum is taken to be at
#' \eqn{\sigma = 0}{sigma = 0}: the logistic regression is reported, with
#' `sigma` 0 and no interval, `lr` 0 with `p` 1, group effects 0, and a
#' note. A covariate that separates the outcome in the logistic
#' regression is refused by name, as is a column of the design that is
#' constant or a combination of the others. Groups are reported in the
#' sorted order of their labels (text, and the labels of a factor, in the
#' order of their bytes, as `sort(method = "radix")`); the levels of a
#' text covariate are in that order too, the first its reference.
#'
#' @section Other software:
#' `lme4::glmer(y ~ x + (1 | grp), family = binomial, nAGQ = nq)`
#' maximises the same approximation (estimates, log-likelihood and
#' conditional modes agree to its optimiser's tolerance). Stata's
#' `melogit, intpoints(nq)` centres and scales the nodes at the posterior
#' mean and variance instead of the mode and curvature (its default), so
#' it agrees closely but not exactly, and reports
#' \eqn{\sigma^2}{sigma^2}; `estat icc` is \eqn{\rho}{rho}.
#'
#' Errors: `y` not 0 and 1, or all 0 or all 1; `x` not a data frame or
#' numeric matrix of as many rows, or with a column that is constant or a
#' combination of the others (named); `grp` with a missing label, fewer
#' than two groups, or no group of two rows; weights negative or all 0;
#' `nq` not a whole number from 1 to 100; a covariate that separates the
#' outcome (named); `at` without a column for a covariate; `level` outside
#' (0, 1).
#'
#' @param y The outcomes: 0 or 1, one per row.
#' @param x The covariates: a data frame (numbers and logicals as they
#'   are, factors and text as indicators of each level but the first) or a
#'   numeric matrix, one row per outcome; an intercept is added.
#' @param grp The group of each row: labels, at least two groups, one of
#'   them with two rows or more.
#' @param w `NULL` or a case weight from 0 for each row.
#' @param nq The number of quadrature nodes, 1 (Laplace) to 100.
#' @param at `NULL`, or a data frame of covariate profiles, one per row,
#'   with a column for every covariate, for predicted probabilities.
#' @param level The level of the intervals.
#' @return An object of class `mlvlgt`, a list: `coef`, a data frame
#'   (`term`, `est`, `se`, `z`, `p`, `or`, `lo`, `hi`, the last two the
#'   interval of `or`); `sigma` (`est`, `se`, `lo`, `hi`); `icc` and `mor`
#'   (`est`, `lo`, `hi`); `lr`, the test of `sigma = 0` (`stat`, `df`,
#'   `p`); `re`, one row per group (`grp`, `n`, `mode`, `mean`, `sd`,
#'   `lo`, `hi`); `fit` (`loglik`, `ll0` the log-likelihood without random
#'   intercepts, `aic` \eqn{= -2\tilde\ell + 2(p + 1)}{= -2 l~ + 2 (p +
#'   1)}, `bic` \eqn{= -2\tilde\ell + (p + 1)\log W}{= -2 l~ + (p + 1) log
#'   W}, `iter`, `conv`, 1 when converged); `stab` (`nq`, twice the nodes;
#'   `loglik`; `dll`; `dmax`); `prob`, `NULL` or one row per profile
#'   (`prof`, `cond`, `p`, `se`, `lo`, `hi`); `vcov` of the coefficients
#'   and `log(sigma)`; `n`, `ngrp`, `nq`, `level`, `notes`.
#' @references
#'   Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
#'   log-likelihood function in the nonlinear mixed-effects model.
#'   *Journal of Computational and Graphical Statistics*, 4(1), 12-35.
#'   \doi{10.1080/10618600.1995.10474663} (Adaptive Gauss-Hermite
#'   quadrature.)
#'
#'   Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
#'   generalized linear mixed models. *Journal of the American Statistical
#'   Association*, 88(421), 9-25. \doi{10.1080/01621459.1993.10594284}
#'
#'   Golub, G. H. and Welsch, J. H. (1969). Calculation of Gauss
#'   quadrature rules. *Mathematics of Computation*, 23(106), 221-230.
#'   \doi{10.1090/S0025-5718-69-99647-1}
#'
#'   Larsen, K. and Merlo, J. (2005). Appropriate assessment of
#'   neighborhood effects on individual health: integrating random and
#'   fixed effects in multilevel logistic regression. *American Journal of
#'   Epidemiology*, 161(1), 81-88. \doi{10.1093/aje/kwi017} (The median
#'   odds ratio.)
#'
#'   Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
#'   likelihood estimators and likelihood ratio tests under nonstandard
#'   conditions. *Journal of the American Statistical Association*,
#'   82(398), 605-610. \doi{10.1080/01621459.1987.10478472} (The boundary
#'   test.)
#' @seealso [cntmix()] for counts, [jdgdsp()] for the spread between
#'   decision makers, [mnlogt()] for more than two outcomes.
#' @examples
#' set.seed(6)
#' g <- rep(1:20, each = 25)
#' d <- data.frame(night = rbinom(500, 1, 0.4))
#' y <- rbinom(500, 1, plogis(-0.5 + 0.8 * d$night + rnorm(20, 0, 0.7)[g]))
#' r <- mlvlgt(y, d, g, nq = 7, at = data.frame(night = 0:1))
#' r
#' r$prob
#' head(r$re)
#' plot(r)
#' try(mlvlgt(y, d, rep(1, 500)))
#' @export
mlvlgt <- function(y, x, grp, w = NULL, nq = 12, at = NULL, level = 0.95) {
  f <- "mlvlgt"
  d <- .mlvdat(y, x, grp, w, f)
  nq <- .cknum(nq, "nq", f, min = 1, max = 100, whole = TRUE)
  level <- .xpopen(level, "level", f)
  xa <- if (!is.null(at)) .mdlat(at, d$ds, f)
  k0 <- .mlvst(d, f)
  k <- .mlvfit(c(k0$b, 0), d, .mlvgh(nq))
  z <- stats::qnorm(0.5 + 0.5 * level)
  if (k$bnd) return(.mlvbnd(d, k0, k, nq, xa, z, level))
  p <- ncol(d$X)
  v <- .mlvvc(k$H)
  k2 <- .mlvfit(k$par, d, .mlvgh(2 * nq))
  se <- sqrt(diag(v))
  dm <- max(abs(k2$par - k$par) / se)
  nt <- c(
    if (k$conv != 1) "the steps did not settle: the estimates are not final",
    if (!is.finite(dm) || dm > 0.01) sprintf(paste0(
      "with %d nodes an estimate moves by %.2g standard errors: ",
      "raise `nq`"
    ), 2 * nq, dm)
  )
  nm <- c(colnames(d$X), "log(sigma)")
  dimnames(v) <- list(nm, nm)
  lr <- max(2 * (k$ll - k0$ll), 0)
  s <- exp(k$par[[p + 1L]])
  out <- list(
    coef = .mlvcf(k$par[seq_len(p)], se[seq_len(p)], colnames(d$X), z),
    lr = c(stat = lr, df = 1,
           p = if (lr > 0) 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE)
           else 1),
    re = .mlvre(k, d, s, z),
    fit = c(loglik = k$ll, ll0 = k0$ll, aic = -2 * k$ll + 2 * (p + 1),
            bic = -2 * k$ll + (p + 1) * log(sum(d$w)), iter = k$iter,
            conv = k$conv),
    stab = c(nq = 2 * nq, loglik = k2$ll, dll = k2$ll - k$ll, dmax = dm),
    prob = if (!is.null(xa)) .mlvprb(xa, k$par, v, z),
    vcov = v
  )
  .mlvout(c(.mlvsig(s, se[[p + 1L]], z), out), d, nq, level, nt)
}

#' @rdname mlvlgt
#' @param ... Not used by `print()`; passed to the plot by `plot()`.
#' @export
print.mlvlgt <- function(x, ...) {
  f <- x[["fit"]]
  s <- x[["sigma"]]
  l <- x[["lr"]]
  cat("mlvlgt: logistic regression with a random intercept per group\n",
      x[["n"]], " rows in ", x[["ngrp"]], " groups; ", x[["nq"]],
      if (x[["nq"]] == 1) " node (Laplace)" else " quadrature nodes",
      "; log-likelihood ", format(signif(f[["loglik"]], 7)),
      if (f[["conv"]] != 1) " (not converged)", "\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  g <- function(v) format(signif(v, 4))
  cat("sigma ", g(s[["est"]]),
      if (!is.na(s[["lo"]])) {
        paste0(" (", g(s[["lo"]]), " to ", g(s[["hi"]]), ")")
      }, "; intraclass correlation ", g(x[["icc"]][["est"]]),
      "; median odds ratio ", g(x[["mor"]][["est"]]), "\n",
      "against sigma = 0: LR ", g(l[["stat"]]), ", p ",
      format(signif(l[["p"]], 3)), " (half chi-square on 1 df)\n", sep = "")
  if (length(x[["notes"]])) {
    cat(paste0("note: ", x[["notes"]], "\n"), sep = "")
  }
  invisible(x)
}

#' @rdname mlvlgt
#' @param main The title, or `NULL` for the default.
#' @param col,pal The colour, or a palette of the package to take it from.
#' @details `plot()` returns, invisibly, the rows drawn: the groups in
#'   order of their posterior mean, with `label`, `est`, `lo` and `hi`.
#' @export
plot.mlvlgt <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "mlvlgt", "re")
  r <- x$re[order(x$re$mean, decreasing = TRUE), ]
  .pdots(r$grp, r$mean, r$lo, r$hi,
         .pmain(main, "Group effects with their intervals"),
         "Random intercept (log odds)", col, pal, ref = 0, ...)
}

#' The data of mlvlgt(): y, the design, the group codes g (1..G) with
#' their labels, the weights; rows of weight 0 left out.
#' @noRd
.mlvdat <- function(y, x, grp, w, f) {
  y <- .cknum(y, "y", f, scalar = FALSE)
  n <- length(y)
  if (!all(y %in% c(0, 1))) .ckstop(f, "`y` must be 0 or 1")
  w <- .mdlw(w, n, f)
  if (!is.atomic(grp) || length(grp) != n || anyNA(grp)) {
    .ckstop(f, "`grp` must give a group for every row")
  }
  ds <- .mdlx(x, n, f)
  on <- w > 0
  if (!all(on)) {
    ds$X <- ds$X[on, , drop = FALSE]
    y <- y[on]
    grp <- grp[on]
    w <- w[on]
  }
  if (all(y == y[[1L]])) {
    .ckstop(f, "`y` is %g throughout: there is nothing to model", y[[1L]])
  }
  .mdlrk(ds$X, f)
  if (is.factor(grp)) grp <- as.character(grp)
  key <- .clkey(grp)
  o <- order(grp, method = "radix")
  lab <- as.character(grp[o])[!duplicated(key[o])]
  g <- match(key, key[o][!duplicated(key[o])])
  tb <- tabulate(g)
  if (length(tb) < 2L || all(tb < 2L)) {
    .ckstop(f, "`grp` needs two groups or more, one with two rows or more")
  }
  list(y = as.vector(y), X = ds$X, g = g, lab = lab, w = w, ds = ds,
       ng = tb)
}

#' The logistic regression without random intercepts, the start; refuses
#' a covariate that separates the outcome.
#' @noRd
.mlvst <- function(d, f) {
  k0 <- .mnlfit(d$X, d$y, d$w, 2L, 100)
  if (k0$conv != 1) {
    .ckstop(
      f, "%s: no finite estimate (the outcome is separated by the covariates)",
      toString(colnames(d$X)[if (length(k0$sep)) k0$sep else TRUE])
    )
  }
  k0
}

#' The nq Gauss-Hermite nodes z (weight exp(-z^2)) by the eigenvalues of
#' the Jacobi matrix, and lw, the log of each weight times exp(z^2), from
#' the orthonormal Hermite functions: 1 / sum_(j < nq) psi_j(z)^2.
#' @noRd
.mlvgh <- function(nq) {
  z <- 0
  if (nq > 1) {
    J <- matrix(0, nq, nq)
    i <- seq_len(nq - 1L)
    J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i / 2)
    z <- sort(eigen(J, symmetric = TRUE, only.values = TRUE)$values)
    # the rule is symmetric
    z <- (z - rev(z)) / 2
  }
  a <- pi^(-0.25) * exp(-z^2 / 2)
  b <- 0 * z
  s <- a^2
  for (j in seq_len(nq - 1L)) {
    cc <- z * sqrt(2 / j) * a - sqrt((j - 1) / j) * b
    b <- a
    a <- cc
    s <- s + a^2
  }
  list(z = z, lw = -log(s))
}

#' log(1 + exp(e)) without overflow.
#' @noRd
.mlvl1p <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))

#' The mode of each group's h(v) by Newton's method from 0 (h is concave;
#' steps capped at 2), at the linear predictors e0 and sigma s.
#' @noRd
.mlvmod <- function(e0, s, d) {
  v <- rep(0, length(d$ng))
  for (it in 1:200) {
    pr <- stats::plogis(e0 + s * v[d$g])
    gr <- s * drop(rowsum(d$w * (d$y - pr), d$g)) - v
    h <- -s^2 * drop(rowsum(d$w * pr * (1 - pr), d$g)) - 1
    st <- pmax(pmin(gr / h, 2), -2)
    v <- v - st
    if (max(abs(st)) < 1e-13) break
  }
  v
}

#' The adaptive Gauss-Hermite log-likelihood at par = (beta, log sigma)
#' and, with grad, its gradient; with post, the modes v, scales sh, node
#' positions vk and posterior node weights om of each group instead.
#' @noRd
.mlvev <- function(par, d, q, grad = TRUE, post = FALSE) {
  X <- d$X
  g <- d$g
  w <- d$w
  p <- ncol(X)
  s <- exp(par[[p + 1L]])
  e0 <- drop(X %*% par[seq_len(p)])
  v <- .mlvmod(e0, s, d)
  pr <- stats::plogis(e0 + s * v[g])
  pq <- w * pr * (1 - pr)
  S2 <- drop(rowsum(pq, g))
  sh <- 1 / sqrt(s^2 * S2 + 1)
  nq <- length(q$z)
  vk <- outer(sqrt(2) * sh, q$z) + v
  lk <- vapply(seq_len(nq), function(k) {
    e <- e0 + s * vk[g, k]
    drop(rowsum(w * (d$y * e - .mlvl1p(e)), g)) - vk[, k]^2 / 2 + q$lw[[k]]
  }, numeric(length(v)))
  lk <- matrix(lk - 0.5 * log(2 * pi), length(v))
  m <- do.call(pmax, as.data.frame(lk))
  sm <- rowSums(exp(lk - m))
  ll <- sum(log(sqrt(2) * sh) + m + log(sm))
  if (!is.finite(ll)) ll <- -1e300
  om <- exp(lk - m) / sm
  if (post) return(list(v = v, sh = sh, vk = vk, om = om))
  if (!grad) return(list(ll = ll))
  # the modes and scales move with the parameters th = (beta, tau):
  # dv = -h_vth / h_vv, dsh = sh^3 (h_vvth + h_vvv dv) / 2
  S3 <- drop(rowsum(pq * (1 - 2 * pr), g))
  hvv <- -1 / sh^2
  hvvv <- -s^3 * S3
  dvb <- (-s * rowsum(pq * X, g)) / -hvv
  dvt <- v * (1 - s^2 * S2) / -hvv
  dsb <- 0.5 * sh^3 * (-s^2 * rowsum(pq * (1 - 2 * pr) * X, g) + hvvv * dvb)
  dst <- 0.5 * sh^3 * (-2 * s^2 * S2 - s^3 * v * S3 + hvvv * dvt)
  gb <- colSums(dsb / sh)
  gt <- sum(dst / sh)
  for (k in seq_len(nq)) {
    r <- w * (d$y - stats::plogis(e0 + s * vk[g, k]))
    S1 <- drop(rowsum(r, g))
    hv <- s * S1 - vk[, k]
    o <- om[, k]
    gb <- gb + colSums(o * (rowsum(r * X, g) +
                              hv * (dvb + sqrt(2) * q$z[[k]] * dsb)))
    gt <- gt + sum(o * (s * vk[, k] * S1 +
                          hv * (dvt + sqrt(2) * q$z[[k]] * dst)))
  }
  list(ll = ll, g = c(gb, gt))
}

#' The Hessian of the log-likelihood by central differences of the
#' gradient with steps h (1 + |par|); with rich, Richardson's
#' extrapolation from h and h / 2.
#' @noRd
.mlvhs <- function(par, d, q, h, rich = FALSE) {
  n <- length(par)
  one <- function(h) {
    H <- matrix(0, n, n)
    for (i in seq_len(n)) {
      e <- replace(numeric(n), i, h * (1 + abs(par[[i]])))
      H[, i] <- (.mlvev(par + e, d, q)$g - .mlvev(par - e, d, q)$g) /
        (2 * e[[i]])
    }
    (H + t(H)) / 2
  }
  if (!rich) return(one(h))
  (4 * one(h / 2) - one(h)) / 3
}

#' Newton's method on (beta, log sigma) from par: the step solves (-H +
#' lam D) s = g, lam raised from 0 until the matrix is positive definite;
#' halved while it lowers the log-likelihood. bnd: sigma fell below 0.001.
#' @noRd
.mlvfit <- function(par, d, q) {
  n <- length(par)
  conv <- 0
  bnd <- FALSE
  it <- 0L
  f <- .mlvev(par, d, q)
  while (it < 200L && conv == 0 && !bnd) {
    it <- it + 1L
    s <- .mlvstp(-.mlvhs(par, d, q, 1e-5), f$g)
    h <- .mlvhlf(par, s, f, d, q)
    if (max(abs(h$par - par) / (1 + abs(par))) <= 1e-9) conv <- 1
    par <- h$par
    f <- h$f
    bnd <- par[[n]] < log(1e-3)
  }
  list(par = par, ll = f$ll, iter = it, conv = conv, bnd = bnd,
       H = if (!bnd) .mlvhs(par, d, q, 1e-3, rich = TRUE),
       post = .mlvev(par, d, q, post = TRUE))
}

#' The step s from par, halved while it lowers the log-likelihood (no
#' step when 30 halvings do not help).
#' @noRd
.mlvhlf <- function(par, s, f, d, q) {
  t <- 1
  for (k in 0:30) {
    f1 <- .mlvev(par + t * s, d, q)
    if (f1$ll >= f$ll - 1e-12 * (1 + abs(f$ll))) {
      return(list(par = par + t * s, f = f1))
    }
    t <- t / 2
  }
  list(par = par, f = f)
}

#' The Newton step for the negative Hessian A and gradient g, A's
#' diagonal inflated until it is positive definite.
#' @noRd
.mlvstp <- function(A, g) {
  lam <- 0
  D <- diag(pmax(abs(diag(A)), 1e-8), length(g))
  repeat {
    L <- tryCatch(chol(A + lam * D), error = function(e) NULL)
    if (!is.null(L)) break
    lam <- if (lam == 0) 1e-3 else 10 * lam
  }
  backsolve(L, backsolve(L, g, transpose = TRUE))
}

#' The covariance from the Hessian H; NA throughout when minus H is not
#' positive definite.
#' @noRd
.mlvvc <- function(H) {
  L <- tryCatch(chol(-H), error = function(e) NULL)
  if (is.null(L)) return(matrix(NA_real_, nrow(H), ncol(H)))
  chol2inv(L)
}

#' The table of coefficients with odds ratios.
#' @noRd
.mlvcf <- function(b, se, nm, z) {
  data.frame(term = nm, est = b, se = se, z = b / se,
             p = 2 * stats::pnorm(-abs(b / se)), or = exp(b),
             lo = exp(b - z * se), hi = exp(b + z * se))
}

#' sigma, the intraclass correlation and the median odds ratio, with the
#' intervals that follow from that of log sigma (st its standard error).
#' @noRd
.mlvsig <- function(s, st, z) {
  ci <- c(s, s * exp(-z * st), s * exp(z * st))
  ic <- ci^2 / (ci^2 + pi^2 / 3)
  mo <- exp(sqrt(2) * ci * stats::qnorm(0.75))
  nm <- c("est", "lo", "hi")
  list(sigma = c(est = s, se = s * st, lo = ci[[2L]], hi = ci[[3L]]),
       icc = stats::setNames(ic, nm), mor = stats::setNames(mo, nm))
}

#' The empirical-Bayes effects of the groups.
#' @noRd
.mlvre <- function(k, d, s, z) {
  po <- k$post
  mn <- rowSums(po$om * po$vk)
  sd <- sqrt(pmax(rowSums(po$om * po$vk^2) - mn^2, 0))
  if (ncol(po$vk) == 1L) sd <- po$sh
  data.frame(grp = d$lab, n = d$ng, mode = s * po$v, mean = s * mn,
             sd = s * sd, lo = s * (mn - z * sd), hi = s * (mn + z * sd))
}

#' The probabilities at the profiles xa: in the average group, and
#' averaged over the groups, the integral of F(a + s v) phi(v) by the
#' trapezoid rule on 2001 points of [-9, 9] (the integrand is analytic, so
#' the rule converges geometrically: exact to rounding for sigma below
#' 50), with the delta-method error of the latter.
#' @noRd
.mlvprb <- function(xa, par, v, z) {
  p <- ncol(xa)
  s <- exp(par[[p + 1L]])
  a <- drop(xa %*% par[seq_len(p)])
  u <- (-1000:1000) * 0.009
  wk <- stats::dnorm(u) * 0.009
  wk[c(1L, 2001L)] <- wk[c(1L, 2001L)] / 2
  r <- t(vapply(a, function(ai) {
    pk <- stats::plogis(ai + s * u)
    c(sum(wk * pk), sum(wk * pk * (1 - pk)), s * sum(wk * u * pk * (1 - pk)))
  }, numeric(3)))
  G <- cbind(r[, 2L] * xa, r[, 3L])
  se <- sqrt(pmax(rowSums((G %*% v) * G), 0))
  data.frame(prof = seq_along(a), cond = stats::plogis(a), p = r[, 1L],
             se = se, lo = pmax(0, r[, 1L] - z * se),
             hi = pmin(1, r[, 1L] + z * se))
}

#' The result when the maximum is at sigma = 0: the logistic regression.
#' @noRd
.mlvbnd <- function(d, k0, k, nq, xa, z, level) {
  p <- ncol(d$X)
  P <- .mnlp(d$X, k0$B)$p
  vb <- chol2inv(chol(.mnlinf(d$X, P, d$w)))
  v <- matrix(NA_real_, p + 1L, p + 1L)
  v[seq_len(p), seq_len(p)] <- vb
  nm <- c(colnames(d$X), "log(sigma)")
  dimnames(v) <- list(nm, nm)
  na <- c(est = 0, lo = NA_real_, hi = NA_real_)
  pa <- if (!is.null(xa)) {
    a <- drop(xa %*% k0$b)
    se <- sqrt(rowSums((xa %*% vb) * xa)) * stats::plogis(a) *
      (1 - stats::plogis(a))
    data.frame(prof = seq_along(a), cond = stats::plogis(a),
               p = stats::plogis(a), se = se,
               lo = pmax(0, stats::plogis(a) - z * se),
               hi = pmin(1, stats::plogis(a) + z * se))
  }
  G <- length(d$ng)
  out <- list(
    sigma = c(est = 0, se = NA_real_, lo = NA_real_, hi = NA_real_),
    icc = na, mor = replace(na, 1L, 1),
    coef = .mlvcf(k0$b, sqrt(diag(vb)), colnames(d$X), z),
    lr = c(stat = 0, df = 1, p = 1),
    re = data.frame(grp = d$lab, n = d$ng, mode = rep(0, G),
                    mean = rep(0, G), sd = rep(0, G), lo = rep(0, G),
                    hi = rep(0, G)),
    fit = c(loglik = k0$ll, ll0 = k0$ll, aic = -2 * k0$ll + 2 * (p + 1),
            bic = -2 * k0$ll + (p + 1) * log(sum(d$w)), iter = k$iter,
            conv = 1),
    stab = c(nq = 2 * nq, loglik = k0$ll, dll = 0, dmax = 0),
    prob = pa, vcov = v
  )
  .mlvout(out, d, nq, level, paste0(
    "the estimate of sigma is 0 (the groups differ no more than chance ",
    "allows): the logistic regression without random intercepts is reported"
  ))
}

#' The result object, its components in their documented order.
#' @noRd
.mlvout <- function(out, d, nq, level, notes) {
  out <- c(out, list(n = length(d$y), ngrp = length(d$ng), nq = nq,
                     level = level, notes = as.character(notes)))
  k <- c("coef", "sigma", "icc", "mor", "lr", "re", "fit", "stab", "prob",
         "vcov", "n", "ngrp", "nq", "level", "notes")
  structure(out[k], class = "mlvlgt")
}
