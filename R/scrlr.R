#' Likelihood ratios from comparison scores
#'
#' Converts the scores of a comparison system (a fingerprint, bullet, voice
#' or glass comparison algorithm) into likelihood ratios, using the scores
#' of same-source and different-source pairs of a calibration set: by
#' logistic regression with equal priors, by two normal distributions with a
#' common variance (linear discriminant analysis), or by the ratio of two
#' kernel density estimates. A score alone has no evidential meaning; the
#' calibration set gives it one, and only for cases like those in the set.
#'
#' @section Setting and notation:
#' Calibration scores \eqn{s_1, \dots, s_{N_s}}{s_1, ..., s_Ns} of
#' same-source pairs and \eqn{d_1, \dots, d_{N_d}}{d_1, ..., d_Nd} of
#' different-source pairs, \eqn{N = N_s + N_d}{N = Ns + Nd}; a case score
#' \eqn{x}. The ratio is \eqn{\mathrm{LR}(x) = f_s(x) / f_d(x)}{LR(x) =
#' f_s(x) / f_d(x)}, the densities of the score among same-source and
#' different-source pairs; `llr` is its natural logarithm.
#'
#' @section Estimators:
#' `"gauss"` (equations 20.19 to 20.22 of Morrison et al. 2020): the class
#' means \eqn{\hat\mu_s, \hat\mu_d}{mu_s, mu_d} and the pooled variance
#' \eqn{\hat\sigma^2 = \{\sum_i (s_i - \hat\mu_s)^2 + \sum_j (d_j -
#' \hat\mu_d)^2\} / (N - 2)}{sigma2 = (sum_i (s_i - mu_s)^2 + sum_j (d_j -
#' mu_d)^2) / (N - 2)} give
#' \deqn{\log \mathrm{LR}(x) = a + b x, \quad b = \frac{\hat\mu_s -
#' \hat\mu_d}{\hat\sigma^2}, \quad a = -b\,\frac{\hat\mu_s +
#' \hat\mu_d}{2}.}{log LR(x) = a + b x, b = (mu_s - mu_d) / sigma2, a = -b
#' (mu_s + mu_d) / 2.}
#'
#' `"logit"` (section 20.7 there): \eqn{(a, b)} maximise the weighted
#' log-likelihood of a logistic regression of the class (1 same, 0
#' different) on the score,
#' \deqn{\ell(a, b) = \sum_k w_k \{y_k \eta_k - \log(1 + e^{\eta_k})\},
#' \quad \eta_k = a + b z_k,}{l(a, b) = sum_k w_k (y_k eta_k - log(1 +
#' exp(eta_k))), eta_k = a + b z_k,}
#' with weights \eqn{w = N / (2 N_s)}{w = N / (2 Ns)} for same-source and
#' \eqn{N / (2 N_d)}{N / (2 Nd)} for different-source pairs, so that the
#' two classes weigh equally (prior odds 1) and the fitted log odds
#' \eqn{a + b x} is the log ratio.
#'
#' `"kde"` (section 16.6 of VanderPlas et al. 2020): \eqn{\hat f_s(x) =
#' N_s^{-1} \sum_i h_s^{-1} \phi((x - s_i)/h_s)}{f_s(x) = (1 / Ns) sum_i
#' phi((x - s_i) / h_s) / h_s}, likewise \eqn{\hat f_d}{f_d}, with
#' \eqn{\phi}{phi} the standard normal density and bandwidths `bw` (by
#' default [stats::bw.nrd0()] of each class), and \eqn{\mathrm{LR} = \hat
#' f_s / \hat f_d}{LR = f_s / f_d}. It need not be monotone in the score
#' and is unstable in the tails, where one density is estimated from few points.
#'
#' @section Variance and intervals:
#' The interval is \eqn{\exp(\widehat{\log\mathrm{LR}} \pm z_{(1 +
#' \mathrm{level})/2} \widehat{\mathrm{se}})}{exp(llr +/- z se)}, normal on
#' the log scale. For `"gauss"` the delta method with
#' \eqn{\mathrm{Var}(\hat\mu_s) = \sigma^2/N_s}{Var(mu_s) = sigma2 / Ns},
#' \eqn{\mathrm{Var}(\hat\mu_d) = \sigma^2/N_d}{Var(mu_d) = sigma2 / Nd} and
#' \eqn{\mathrm{Var}(\hat\sigma^2) = 2\sigma^4/(N - 2)}{Var(sigma2) = 2
#' sigma2^2 / (N - 2)}, independent, gives
#' \deqn{\widehat{\mathrm{se}}^2 = \frac{(x - \hat\mu_s)^2}{\hat\sigma^2
#' N_s} + \frac{(x - \hat\mu_d)^2}{\hat\sigma^2 N_d} + \frac{2
#' (a + b x)^2}{N - 2}.}{se^2 = (x - mu_s)^2 / (sigma2 Ns) + (x - mu_d)^2 /
#' (sigma2 Nd) + 2 (a + b x)^2 / (N - 2).}
#' For `"logit"`, \eqn{\widehat{\mathrm{se}}^2 = (1, x) V (1, x)^\top}{se^2
#' = (1, x) V (1, x)'} with the sandwich covariance \eqn{V = A^{-1} B
#' A^{-1}}{V = A^-1 B A^-1}, \eqn{A = \sum_k w_k p_k (1 - p_k) z_k
#' z_k^\top}{A = sum_k w_k p_k (1 - p_k) z_k z_k'}, \eqn{B = \sum_k w_k^2
#' (y_k - p_k)^2 z_k z_k^\top}{B = sum_k w_k^2 (y_k - p_k)^2 z_k z_k'},
#' \eqn{z_k = (1, s_k)^\top}{z_k = (1, s_k)'} (the weights are not
#' frequencies, so the model-based covariance does not apply). `"kde"` gives
#' no interval (`lo`, `hi` are `NA`).
#'
#' @section Algorithm:
#' `"logit"`: Newton-Raphson from \eqn{(0, 0)}, stopped when the largest
#' change of a coefficient is below \eqn{10^{-10}}{1e-10} (1 + its size), at
#' most 100 steps (a warning if not reached). Complete or quasi-complete
#' separation (every same-source score above every different-source score,
#' or the reverse, ties allowed) leaves no finite maximum and is refused.
#'
#' @section Assumptions:
#' The calibration pairs are independent and represent the conditions and
#' population of the case; `"gauss"` assumes normal scores with one
#' variance. Pairs sharing items are not independent and the intervals then
#' understate the uncertainty. `extrap` flags case scores outside the range
#' of the calibration scores, where every method extrapolates.
#'
#' @section Common-source and specific-source scores:
#' The function estimates the score densities from whatever calibration
#' pairs it is given, so the propositions it addresses are set by how
#' `same` and `diff` were sampled (Neumann et al. 2020, sec. 13.4.2).
#' Common source: `same` from one trace and one control of each of many
#' random individuals, `diff` from traces and controls of random pairs of
#' individuals; the result is \eqn{f(\delta \mid H_0^{CS}) / f(\delta \mid
#' H_1^{CS})}{f(delta | H0) / f(delta | H1)} (their equation 13.6). It does
#' not depend on the donor of the control and takes no account of the
#' rarity of the trace's features. Specific source (suspect-centred,
#' conditioned on the control \eqn{e_s}{e_s}, equation 13.7): `same` from
#' repeated traces of the suspect compared with the suspect's control,
#' `diff` from traces of individuals of the relevant population compared
#' with that same control. The second is not coherent when two suspects
#' are compared in turn (equation 13.10). Neither is the likelihood ratio
#' of the features themselves. There is no option for the scenario: the
#' estimator is the same, and an option would only label the data.
#'
#' Errors: non-finite scores; fewer than two scores in a class; scores
#' that do not vary; separated classes with `"logit"`.
#'
#' @param x The case scores: finite numbers, for `scrlr()`.
#' @param same,diff Calibration scores of same-source and different-source
#'   pairs: finite numbers, at least two each.
#' @param mthd `"logit"`, `"gauss"` or `"kde"` (default `"logit"`).
#' @param bw For `"kde"`: `NULL` (the default) for [stats::bw.nrd0()] of
#'   each class, or one or two positive bandwidths (same, different).
#' @inheritParams ncvgvf
#' @return A list: `tab`, a data frame with one row per case score: `x`,
#'   `llr` (natural log ratio), `log10lr`, `lr`, `lo`, `hi` and `extrap`;
#'   `par`, the named parameters (`a`, `b`, or `bws`, `bwd`); `mthd`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
#'   In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
#'   *Handbook of Forensic Statistics*, chapter 20, section 20.7. Chapman
#'   and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-20}
#'
#'   VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
#'   (2020). An introduction to firearms examination for researchers in
#'   statistics. In the same handbook, chapter 16, section 16.6.
#'   \doi{10.1201/9780367527709-16}
#'
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
#'   support for conclusions in fingerprint examinations. In the same
#'   handbook, chapter 13, section 13.4.2. \doi{10.1201/9780367527709-13}
#' @seealso [lrcal()], [cllr()], [lrperf()], [frstat()], [detcrv()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' s <- rnorm(40, 1)
#' d <- rnorm(60, -1)
#' scrlr(c(-1, 0, 1.5), s, d)$tab
#' scrlr(c(-1, 0, 1.5), s, d, "gauss")$tab
#' @export
scrlr <- function(x, same, diff, mthd = c("logit", "gauss", "kde"),
                  bw = NULL, level = 0.95) {
  nm <- "scrlr"
  mthd <- .ckmarg("mthd", nm)
  a <- .scrck(x, same, diff, level, mthd, nm)
  x <- a$x
  same <- a$same
  diff <- a$diff
  z <- stats::qnorm((1 + a$level) / 2)
  if (mthd == "kde") bw <- .sckbw(bw, same, diff, nm)
  k <- .Call(C_clab_r_svk, "scrl",
             list(x = as.vector(x), s = as.vector(same), d = as.vector(diff),
                  mthd = match(mthd, c("logit", "gauss", "kde")) - 1,
                  bw = if (mthd == "kde") bw))
  .scref(k, nm)
  l <- if (mthd == "kde") k$l - k$l2 else k$l
  se <- if (mthd == "kde") NA_real_ else sqrt(k$v)
  rg <- range(same, diff)
  tab <- data.frame(x = x, llr = l, log10lr = l / log(10),
                    lr = exp(l), lo = exp(l - z * se),
                    hi = exp(l + z * se),
                    extrap = x < rg[1L] | x > rg[2L])
  par <- stats::setNames(k$par, if (mthd == "kde") c("bws", "bwd") else
    c("a", "b"))
  list(tab = tab, par = par, mthd = mthd)
}

#' The refusals and the warning of the kernel of scrlr(), in R's words.
#' @noRd
.scref <- function(k, nm) {
  if (k$code == 1L) .ckstop(nm, "the scores do not vary within the classes")
  if (k$code == 2L) {
    stop("system is computationally singular: reciprocal condition number ",
         "= ", sprintf("%g", k$rc), call. = FALSE)
  }
  if (k$code == 3L) {
    stop(sprintf(paste0("Lapack routine dgesv: system is exactly singular: ",
                        "U[%d,%d] = 0"), k$rc, k$rc), call. = FALSE)
  }
  if (!k$conv) {
    warning(nm, ": the fit did not converge in 100 steps.", call. = FALSE)
  }
}

#' The two bandwidths of the kernel densities: bw.nrd0() of each class, or
#' `bw` (one or two numbers).
#' @noRd
.sckbw <- function(bw, s, d, fn) {
  if (is.null(bw)) {
    return(c(stats::bw.nrd0(s), stats::bw.nrd0(d)))
  }
  bw <- .cknum(bw, "bw", fn, scalar = FALSE, positive = TRUE)
  if (!length(bw) %in% 1:2) .ckstop(fn, "`bw` must be one or two numbers")
  rep_len(bw, 2L)
}

#' The arguments of scrlr() checked: x, the calibration scores same and
#' diff (two each, varying, not separated for the logistic fit) and level.
#' @noRd
.scrck <- function(x, same, diff, level, mthd, nm) {
  x <- .cknum(x, "x", nm, scalar = FALSE)
  same <- .cknum(same, "same", nm, scalar = FALSE)
  diff <- .cknum(diff, "diff", nm, scalar = FALSE)
  if (length(same) < 2L || length(diff) < 2L) {
    .ckstop(nm, "`same` and `diff` must have at least two scores each")
  }
  level <- .cknum(level, "level", nm, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(nm, "`level` must be in (0, 1)")
  if (stats::var(c(same, diff)) == 0) {
    .ckstop(nm, "the calibration scores do not vary")
  }
  if (mthd == "logit" && (min(same) >= max(diff) || max(same) <= min(diff))) {
    .ckstop(nm, paste0("the same-source and different-source scores are ",
                       "separated: logistic regression has no finite fit; ",
                       "use mthd = \"gauss\""))
  }
  list(x = x, same = same, diff = diff, level = level)
}
