#' Error rates of a black-box study, with inconclusives
#'
#' The false positive and false negative rates of examiners' conclusions on
#' pairs of known truth (fingerprints, firearms, handwriting, hair), under
#' the three ways of counting inconclusive conclusions that the literature
#' argues over, with exact two-sided intervals, the one-sided upper bound
#' PCAST (2016) asks for, the likelihood ratios of a positive and of a
#' negative conclusion (Kaye 2020, equation 10.1) with the intervals of
#' Simel et al. (1991), the likelihood ratio of every category of
#' conclusion, and, with examiners identified, intervals from resampling
#' examiners.
#'
#' Errors: lengths that differ; a truth that is not logical or 0/1; no
#' mated or no non-mated response; missing values without `narm`; `nboot`
#' above 0 without `examiner`.
#'
#' @section Setting and notation:
#' Each response has a truth (mated: same source, or non-mated) and a
#' conclusion: `pos` (identification), `neg` (exclusion) or anything else
#' (inconclusive). Among \eqn{n_m}{nm} mated responses \eqn{t_p}{tp} are
#' `pos`, \eqn{f_n}{fn} `neg` and \eqn{i_m}{im} inconclusive; among
#' \eqn{n_n}{nn} non-mated, \eqn{f_p}{fp} `pos`, \eqn{t_n}{tn} `neg` and
#' \eqn{i_n}{in} inconclusive.
#'
#' @section Estimators:
#' `inc = "exclude"` (conclusive responses only, Kaye 2020, Table 2.2):
#' \eqn{\mathrm{FPR} = f_p / (f_p + t_n)}{FPR = fp / (fp + tn)},
#' \eqn{\mathrm{FNR} = f_n / (f_n + t_p)}{FNR = fn / (fn + tp)};
#' `"include"` (inconclusives as correct non-errors): \eqn{f_p / n_n}{fp /
#' nn}, \eqn{f_n / n_m}{fn / nm}; `"error"` (inconclusives as errors):
#' \eqn{(f_p + i_n)/n_n}{(fp + in) / nn}, \eqn{(f_n + i_m)/n_m}{(fn + im) /
#' nm}. Each is \eqn{x / n} with \eqn{x} and \eqn{n} as listed in `rate`.
#' The likelihood ratios of a positive and of a negative conclusion are
#' \deqn{\mathrm{LR}^+ = \frac{1 - \mathrm{FNR}}{\mathrm{FPR}}, \qquad
#' \mathrm{LR}^- = \frac{\mathrm{FNR}}{1 - \mathrm{FPR}}}{LR+ = (1 - FNR) /
#' FPR, LR- = FNR / (1 - FPR)}
#' (equation 10.1 of Kaye 2020), and, for every category \eqn{c} of
#' conclusion (`cat`), \eqn{\mathrm{LR}_c = (x_{mc}/n_m)/(x_{nc}/n_n)}{LR_c
#' = (x_mc / nm) / (x_nc / nn)}, the chance of that conclusion for mated
#' over non-mated pairs, all responses counted.
#'
#' @section Intervals:
#' Rates: two-sided Clopper-Pearson, \eqn{[B^{-1}(\alpha/2; x, n - x + 1),
#' B^{-1}(1 - \alpha/2; x + 1, n - x)]}{[qbeta(alpha / 2, x, n - x + 1),
#' qbeta(1 - alpha / 2, x + 1, n - x)]}, \eqn{\alpha = 1 -
#' \mathrm{level}}{alpha = 1 - level}; `up` is the one-sided bound
#' \eqn{B^{-1}(\mathrm{level}; x + 1, n - x)}{qbeta(level, x + 1, n - x)}.
#' Ratios \eqn{(a/n_1)/(b/n_0)}{(a / n1) / (b / n0)}: Simel et al. (1991),
#' normal on the log scale with
#' \deqn{\widehat{\mathrm{se}}(\log \mathrm{LR}) = \sqrt{1/a - 1/n_1 + 1/b -
#' 1/n_0},}{se(log LR) = sqrt(1 / a - 1 / n1 + 1 / b - 1 / n0),}
#' (for \eqn{\mathrm{LR}^+}{LR+}, \eqn{a = n_1 - x_{\mathrm{FNR}}}{a = n1 -
#' x_FNR}, \eqn{b = x_{\mathrm{FPR}}}{b = x_FPR}; for
#' \eqn{\mathrm{LR}^-}{LR-}, \eqn{a = x_{\mathrm{FNR}}}{a = x_FNR}, \eqn{b =
#' n_0 - x_{\mathrm{FPR}}}{b = n0 - x_FPR}). When \eqn{b = 0} (no false
#' positive) \eqn{\mathrm{LR}^+ = \infty}{LR+ = Inf}: `lo` is then
#' \eqn{(1 - \mathrm{FNR})/\mathrm{up}}{(1 - FNR) / up} with `up` the
#' one-sided bound of the FPR, `hi` is `Inf` and `meth` says `"bound"`;
#' other zero cells give `NA` limits. With `examiner` and `nboot` above 0,
#' `blo` and `bhi` are percentile limits (quantiles of type 7) of the rates
#' over `nboot` resamples of whole examiners with replacement (draws from
#' [cunif()] at `seed`, so the command line gives the same numbers), which
#' respect the dependence of one examiner's responses that the binomial
#' intervals ignore.
#'
#' @section Algorithm:
#' Counts by truth and conclusion, then the closed forms above (beta
#' quantiles by `qbeta()`). The resampling: the \eqn{K}{K} examiners sorted
#' (byte order), \eqn{u}{u} = `cunif(nboot * K, seed)`, and in draw
#' \eqn{b}{b} examiner \eqn{\lfloor u_{(b-1)K + k} K \rfloor + 1}{floor(u[(b
#' - 1) K + k] K) + 1} taken for \eqn{k = 1, \dots, K}{k = 1, ..., K}, all
#' of that examiner's responses included; the rates of each draw (`NaN`
#' when a denominator is 0, left out of the quantiles), and the type-7
#' quantiles at \eqn{\alpha/2}{alpha / 2} and \eqn{1 - \alpha/2}{1 - alpha
#' / 2}. \eqn{O(n\,\mathrm{nboot})}{O(n nboot)}.
#'
#' @section Assumptions:
#' Responses independent for the binomial intervals; the study's pairs and
#' examiners represent casework. No choice of denominator is neutral: one
#' call reports one `inc`, so run the three side by side to see what the
#' choice does. A beta-binomial model of examiner heterogeneity is not fitted.
#'
#' @param truth Whether each pair is mated: `TRUE`/`FALSE` or 1/0.
#' @param call The conclusion of each response: labels.
#' @param examiner `NULL` (no resampling of examiners), or the examiner of
#'   each response: labels.
#' @param pos,neg The labels of an identification and of an exclusion.
#'   Defaults `pos = "id"`, `neg = "excl"`.
#' @param inc How inconclusives count: `"exclude"` (the default),
#'   `"include"` or `"error"`.
#' @param level The confidence level. Default `0.95`.
#' @param nboot The number of examiner resamples, 0 for none. Default `0`.
#' @inheritParams alfreq
#' @param narm `TRUE` to drop responses with a missing value. Default `FALSE`.
#' @return A list: `rate`, a data frame (`kind` `"fpr"`/`"fnr"`, `x`, `n`,
#'   `est`, `lo`, `hi`, `up`, and `blo`, `bhi` with resampling); `lr`, a data
#'   frame (`kind` `"lr+"`/`"lr-"`, `est`, `lo`, `hi`, `meth`); `cat`, a data
#'   frame (`call`, in byte order, `mated`, `nonmated`, `lr`, `lo`, `hi`);
#'   `inc`; `seed`, the seed of the resampling (drawn when `seed` is
#'   `NULL`; `NULL` without resampling).
#' @references
#'   Kaye, D. H. (2020). Frequentist methods for statistical inference. In
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 2, section 2.4, Tables 2.2 and 2.3.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-2}
#'
#'   Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same
#'   handbook, chapter 10, section 10.3.3, equation 10.1.
#'   \doi{10.1201/9780367527709-10}
#'
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
#'   support for conclusions in fingerprint examinations. In the same
#'   handbook, chapter 13, section 13.5. \doi{10.1201/9780367527709-13}
#'
#'   Simel, D. L., Samsa, G. P. and Matchar, D. B. (1991). Likelihood ratios
#'   with confidence: sample size estimation for diagnostic test studies.
#'   *Journal of Clinical Epidemiology*, 44(8), 763-770.
#'   \doi{10.1016/0895-4356(91)90128-v}
#' @seealso [smlci()], [lrfpp()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # the latent print responses of Ulery et al. (2011), value for ID
#' truth <- rep(c(TRUE, FALSE), c(3663 + 1856 + 450, 6 + 455 + 3622))
#' call <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
#'             c(3663, 1856, 450, 6, 455, 3622))
#' bbxerr(truth, call)$rate
#' bbxerr(truth, call, inc = "include")$lr
#' @export
bbxerr <- function(truth, call, examiner = NULL, pos = "id", neg = "excl",
                   inc = c("exclude", "include", "error"), level = 0.95,
                   nboot = 0, seed = NULL, narm = FALSE) {
  nm <- "bbxerr"
  inc <- .ckmarg("inc", nm)
  narm <- .ckflag(narm, "narm", nm)
  d <- .bbin(truth, call, examiner, narm, nm)
  k <- .bbck(level, nboot, pos, neg, d, nm)
  level <- k[["level"]]
  nboot <- k[["nboot"]]
  pos <- k[["pos"]]
  neg <- k[["neg"]]
  r <- .bbrt(d[["t"]], d[["c"]], pos, neg, inc)
  al <- 1 - level
  x <- r[["x"]]
  n <- r[["n"]]
  rate <- data.frame(kind = c("fpr", "fnr"), x = x, n = n, est = x / n,
                     lo = ifelse(x > 0, stats::qbeta(al / 2, x, n - x + 1), 0),
                     hi = ifelse(x < n, stats::qbeta(1 - al / 2, x + 1, n - x),
                                 1),
                     up = ifelse(x < n, stats::qbeta(level, x + 1, n - x), 1))
  z <- stats::qnorm(1 - al / 2)
  lp <- .bbsim(n[2L] - x[2L], n[2L], x[1L], n[1L], z)
  if (x[1L] == 0 && x[2L] < n[2L]) {
    lp <- c(Inf, (1 - x[2L] / n[2L]) / rate[["up"]][1L], Inf, 1)
  }
  ln <- .bbsim(x[2L], n[2L], n[1L] - x[1L], n[1L], z)
  lr <- data.frame(kind = c("lr+", "lr-"), est = c(lp[1L], ln[1L]),
                   lo = c(lp[2L], ln[2L]), hi = c(lp[3L], ln[3L]),
                   meth = c("simel", "bound")[c(lp[4L], ln[4L]) + 1])
  if (nboot > 0) {
    seed <- .xpseed(seed, nm)
    b <- .bbboot(d, pos, neg, inc, nboot, seed, al)
    rate[["blo"]] <- b[, 1L]
    rate[["bhi"]] <- b[, 2L]
  } else {
    seed <- NULL
  }
  list(rate = rate, lr = lr, cat = .bbcat(d[["t"]], d[["c"]], z), inc = inc,
       seed = seed)
}

#' The responses checked: truth as logical, call and examiner as text.
#' @noRd
.bbin <- function(truth, call, examiner, narm, fn) {
  if (is.numeric(truth) && all(truth %in% c(0, 1, NA))) truth <- truth == 1
  if (!is.logical(truth) || !length(truth)) {
    .ckstop(fn, "`truth` must be TRUE/FALSE or 1/0, one per response")
  }
  n <- length(truth)
  if (length(call) != n || (!is.null(examiner) && length(examiner) != n)) {
    .ckstop(fn, "`truth`, `call` and `examiner` must have one length")
  }
  if (is.factor(call)) call <- as.character(call)
  if (is.factor(examiner)) examiner <- as.character(examiner)
  miss <- is.na(truth) | is.na(call)
  if (!is.null(examiner)) miss <- miss | is.na(examiner)
  if (any(miss)) {
    if (!narm) .ckstop(fn, "missing values: drop them or set `narm = TRUE`")
    truth <- truth[!miss]
    call <- call[!miss]
    if (!is.null(examiner)) examiner <- examiner[!miss]
  }
  call <- .frlab(call, "call", fn)
  if (!any(truth) || all(truth)) {
    .ckstop(fn, "`truth` must have mated and non-mated responses")
  }
  list(t = truth, c = call,
       e = if (!is.null(examiner)) .frlab(examiner, "examiner", fn))
}

#' The scalar arguments checked.
#' @noRd
.bbck <- function(level, nboot, pos, neg, d, fn) {
  level <- .cknum(level, "level", fn, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(fn, "`level` must be in (0, 1)")
  nboot <- .cknum(nboot, "nboot", fn, min = 0, max = 1e6, whole = TRUE)
  pos <- .frlab(pos, "pos", fn)
  neg <- .frlab(neg, "neg", fn)
  if (length(pos) != 1L || length(neg) != 1L || pos == neg) {
    .ckstop(fn, "`pos` and `neg` must be two different labels")
  }
  if (nboot > 0 && is.null(d[["e"]])) {
    .ckstop(fn, "`nboot` above 0 needs `examiner`")
  }
  list(level = level, nboot = nboot, pos = pos, neg = neg)
}

#' Numerators and denominators of the FPR and the FNR.
#' @noRd
.bbrt <- function(t, cl, pos, neg, inc) {
  m <- cl[t]
  u <- cl[!t]
  fp <- sum(u == pos)
  tn <- sum(u == neg)
  fnn <- sum(m == neg)
  tp <- sum(m == pos)
  switch(inc,
         exclude = list(x = c(fp, fnn), n = c(fp + tn, fnn + tp)),
         include = list(x = c(fp, fnn), n = c(length(u), length(m))),
         error = list(x = c(length(u) - tn, length(m) - tp),
                      n = c(length(u), length(m))))
}

#' A ratio (a / n1) / (b / n0) with the log interval of Simel et al.:
#' estimate, lower, upper, 0 (method "simel").
#' @noRd
.bbsim <- function(a, n1, b, n0, z) {
  est <- (a / n1) / (b / n0)
  if (a == 0 || b == 0 || n1 == 0 || n0 == 0) {
    return(c(est, NA, NA, 0))
  }
  se <- sqrt(1 / a - 1 / n1 + 1 / b - 1 / n0)
  c(est, est * exp(-z * se), est * exp(z * se), 0)
}

#' The likelihood ratio of every category of conclusion.
#' @noRd
.bbcat <- function(t, cl, z) {
  lv <- sort(unique(cl), method = "radix")
  nm <- sum(t)
  nn <- sum(!t)
  r <- vapply(lv, function(k) {
    .bbsim(sum(cl[t] == k), nm, sum(cl[!t] == k), nn, z)[1:3]
  }, numeric(3))
  data.frame(call = lv, mated = vapply(lv, function(k) sum(cl[t] == k), 0L),
             nonmated = vapply(lv, function(k) sum(cl[!t] == k), 0L),
             lr = r[1L, ], lo = r[2L, ], hi = r[3L, ], row.names = NULL)
}

#' Percentile limits of the FPR and FNR over resamples of examiners.
#' @noRd
.bbboot <- function(d, pos, neg, inc, nboot, seed, al) {
  ex <- sort(unique(d[["e"]]), method = "radix")
  k <- length(ex)
  rows <- split(seq_along(d[["e"]]), factor(d[["e"]], ex))
  u <- cunif(nboot * k, seed)
  out <- matrix(NA_real_, nboot, 2L)
  for (b in seq_len(nboot)) {
    pick <- floor(u[(b - 1) * k + seq_len(k)] * k) + 1
    i <- unlist(rows[pick], use.names = FALSE)
    r <- .bbrt(d[["t"]][i], d[["c"]][i], pos, neg, inc)
    out[b, ] <- r[["x"]] / r[["n"]]
  }
  t(apply(out, 2L, stats::quantile, probs = c(al / 2, 1 - al / 2),
          na.rm = TRUE, names = FALSE, type = 7))
}
