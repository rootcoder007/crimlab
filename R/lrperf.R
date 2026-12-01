#' Validation metrics of a set of likelihood ratios
#'
#' The performance of a likelihood-ratio system on a validation set of
#' same-source and different-source comparisons, in the metrics of Ramos et
#' al. (2020): the log-likelihood-ratio cost and its split into
#' discrimination and calibration, the quadratic (Brier) score, the rates of
#' misleading evidence with exact intervals, the area under the ROC curve
#' with its DeLong interval, the equal error rate of the ROC convex hull,
#' the DET points, the observed rates of strong misleading evidence beside
#' the bound \eqn{1/k}, and the calibrated ratio of each reported one. The
#' metrics describe the validation set; they speak to a case only as far as
#' the set resembles it.
#'
#' @section Setting and notation:
#' \eqn{N_s}{Ns} same-source ratios \eqn{\mathrm{LR}_i}{LR_i} and \eqn{N_d}{Nd}
#' different-source ratios \eqn{\mathrm{LR}_j}{LR_j}; a prior \eqn{\pi_0}{p0}
#' for the same-source proposition and the posterior \eqn{P = \pi_0
#' \mathrm{LR} / (\pi_0 \mathrm{LR} + 1 - \pi_0)}{P = p0 LR / (p0 LR + 1 -
#' p0)}.
#'
#' @section Metrics:
#' `cllr`, `min`, `cal`: as [cllrmin()] (bits). `brier`: the quadratic rule
#' of equation 7.2 of Ramos et al. (2020), averaged within each class and
#' weighted by the prior,
#' \deqn{B = \frac{\pi_0}{N_s} \sum_i (1 - P_i)^2 + \frac{1 - \pi_0}{N_d}
#' \sum_j P_j^2.}{B = (p0 / Ns) sum_i (1 - P_i)^2 + ((1 - p0) / Nd) sum_j
#' P_j^2.}
#' Rates of misleading evidence (`rme`): \eqn{\#\{\mathrm{LR}_i < 1\} /
#' N_s}{#(LR_i < 1) / Ns} and \eqn{\#\{\mathrm{LR}_j > 1\} / N_d}{#(LR_j >
#' 1) / Nd}, with two-sided Clopper-Pearson intervals at `level`. `auc`:
#' \eqn{\hat A = (N_s N_d)^{-1} \sum_{i,j} \psi(\mathrm{LR}_i,
#' \mathrm{LR}_j)}{A = (1 / (Ns Nd)) sum_ij psi(LR_i, LR_j)}, \eqn{\psi}{psi}
#' 1 when the first is larger, 1/2 when equal, 0 otherwise. `eer`: on the
#' DET points \eqn{(F_t, M_t) = (\#\{\mathrm{LR}_j \ge t\}/N_d,
#' \#\{\mathrm{LR}_i < t\}/N_s)}{(F_t, M_t) = (#(LR_j >= t) / Nd, #(LR_i <
#' t) / Ns)} for every threshold \eqn{t}, with \eqn{(1, 0)} and \eqn{(0,
#' 1)}, the lower convex hull is taken and `eer` is the false-alarm rate
#' where the hull meets \eqn{F = M}; it equals \eqn{\max_\pi \min_t \{\pi
#' M_t + (1 - \pi) F_t\}}{max over pi of min over t of (pi M_t + (1 - pi)
#' F_t)} (the ROCCH-EER of Brummer and du Preez 2006). `bound`: for each
#' \eqn{k}, the observed \eqn{\#\{\mathrm{LR}_j \ge k\}/N_d}{#(LR_j >= k) /
#' Nd} and \eqn{\#\{\mathrm{LR}_i \le 1/k\}/N_s}{#(LR_i <= 1/k) / Ns} beside
#' \eqn{1/k}, which bounds both for ratios that are calibrated (Royall's
#' bound, as Kaye 2020 gives it). `cal`: each ratio and its value after
#' [lrcal()].
#'
#' @section Variance and intervals:
#' The DeLong variance of \eqn{\hat A}{A}: with \eqn{V_i = N_d^{-1}
#' \sum_j \psi(\mathrm{LR}_i, \mathrm{LR}_j)}{V_i = (1 / Nd) sum_j psi(LR_i,
#' LR_j)} and \eqn{W_j = N_s^{-1} \sum_i \psi(\mathrm{LR}_i,
#' \mathrm{LR}_j)}{W_j = (1 / Ns) sum_i psi(LR_i, LR_j)},
#' \deqn{\widehat{\mathrm{Var}}(\hat A) = \frac{s_V^2}{N_s} +
#' \frac{s_W^2}{N_d},}{Var(A) = s_V^2 / Ns + s_W^2 / Nd,}
#' \eqn{s^2} the sample variances (divisor \eqn{n - 1}; a term is 0 when
#' its set holds one ratio); the interval is
#' \eqn{\hat A \pm z \widehat{\mathrm{se}}}{A +/- z se}, cut to \eqn{[0,
#' 1]}. The other metrics have no interval here.
#'
#' @section Assumptions:
#' Independent comparisons whose ground truth is known. Comparisons
#' sharing items (the usual design of a validation set) are dependent and
#' the intervals understate the uncertainty. The intervals are for the
#' validation set's sampling, not for its relevance to a case. `min` and
#' `cal` use calibration fitted to the same data, so `min` flatters the system.
#'
#' @section Algorithm:
#' Closed forms for the costs and rates; the calibration by the
#' pool-adjacent-violators fit of [lrcal()]; the AUC over all pairs of
#' ratios (the Mann-Whitney statistic) with DeLong's variance; the ROC
#' convex hull of the sorted ratios for the
#' equal error rate; exact (Clopper-Pearson) intervals by the beta quantiles.
#'
#' @param same,diff Likelihood ratios from same-source and different-source
#'   comparisons: positive finite numbers.
#' @param p0 The prior of the same-source proposition for `brier`, in (0,
#'   1). Default `0.5`.
#' @param k The thresholds of `bound`: numbers from 1.
#'   Default `c(10, 100, 1000)`.
#' @inheritParams ppmlfe
#' @return A list: `stat`, a named vector (`cllr`, `min`, `cal`, `brier`,
#'   `auc`, `auclo`, `auchi`, `eer`); `rme`, a data frame (`kind`, `n`, `x`,
#'   `rate`, `lo`, `hi`); `det`, a data frame (`log10lr`, the threshold;
#'   `fpr`; `fnr`); `bound`, a data frame (`k`, `diff`, `same`, `bound`);
#'   `cal`, a data frame (`src`, `lr`, `cal`).
#'
#'   Errors: either set empty or not positive finite numbers; `p0`, `k` or
#'   `level` out of range.
#' @references
#'   Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
#'   Validation of forensic automatic likelihood ratio methods. In Banks,
#'   D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 7, section 7.3. Chapman and Hall/CRC,
#'   Boca Raton. \doi{10.1201/9780367527709-7}
#'
#'   Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same
#'   handbook, chapter 10, section 10.3.3. \doi{10.1201/9780367527709-10}
#'
#'   Brummer, N. and du Preez, J. (2006). Application-independent
#'   evaluation of speaker detection. *Computer Speech and Language*, 20(2-3),
#'   230-275. \doi{10.1016/j.csl.2005.08.001}
#'
#'   DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988).
#'   Comparing the areas under two or more correlated receiver operating
#'   characteristic curves: a nonparametric approach. *Biometrics*, 44(3),
#'   837-845. \doi{10.2307/2531595}
#' @seealso [cllr()], [cllrmin()], [lrcal()], [tipplt()], [eceplt()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' r <- lrperf(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
#' r$stat
#' r$rme
#' @export
lrperf <- function(same, diff, p0 = 0.5, k = c(10, 100, 1000),
                   level = 0.95) {
  nm <- "lrperf"
  same <- .frlr(same, "same", nm, pos = TRUE)
  diff <- .frlr(diff, "diff", nm, pos = TRUE)
  p0 <- .cknum(p0, "p0", nm, min = 0, max = 1)
  if (p0 == 0 || p0 == 1) .ckstop(nm, "`p0` must be in (0, 1)")
  k <- .cknum(k, "k", nm, scalar = FALSE, min = 1)
  level <- .cknum(level, "level", nm, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(nm, "`level` must be in (0, 1)")
  ns <- length(same)
  nd <- length(diff)
  cm <- cllrmin(same, diff)
  ps <- p0 * same / (p0 * same + 1 - p0)
  pd <- p0 * diff / (p0 * diff + 1 - p0)
  br <- p0 * mean((1 - ps)^2) + (1 - p0) * mean(pd^2)
  a <- .lpauc(same, diff, stats::qnorm((1 + level) / 2))
  det <- .lpdet(same, diff)
  x <- c(sum(same < 1), sum(diff > 1))
  n <- c(ns, nd)
  al <- 1 - level
  rme <- data.frame(kind = c("same", "diff"), n = n, x = x, rate = x / n,
                    lo = ifelse(x > 0, stats::qbeta(al / 2, x, n - x + 1), 0),
                    hi = ifelse(x < n, stats::qbeta(1 - al / 2, x + 1, n - x),
                                1))
  bound <- data.frame(k = k, diff = vapply(k, function(t) mean(diff >= t), 0),
                      same = vapply(k, function(t) mean(same <= 1 / t), 0),
                      bound = 1 / k)
  lc <- lrcal(same, diff)
  cal <- data.frame(src = rep(c("same", "diff"), c(ns, nd)),
                    lr = c(same, diff), cal = c(lc[["same"]], lc[["diff"]]))
  stat <- c(cm[c("cllr", "min", "cal")], brier = br, auc = a[[1L]],
            auclo = a[[2L]], auchi = a[[3L]], eer = .lpeer(det))
  list(stat = stat, rme = rme, det = det, bound = bound, cal = cal)
}

#' AUC by Mann-Whitney and its DeLong interval.
#' @noRd
.lpauc <- function(s, d, z) {
  psi <- outer(s, d, ">") + 0.5 * outer(s, d, "==")
  a <- mean(psi)
  v <- rowMeans(psi)
  w <- colMeans(psi)
  vs <- if (length(v) > 1L) stats::var(v) / length(v) else 0
  vd <- if (length(w) > 1L) stats::var(w) / length(w) else 0
  se <- sqrt(vs + vd)
  c(a, max(0, a - z * se), min(1, a + z * se))
}

#' DET points at every threshold, from (1, 0) to (0, 1).
#' @noRd
.lpdet <- function(s, d) {
  t <- sort(unique(c(s, d)))
  data.frame(
    log10lr = c(-Inf, log10(t), Inf),
    fpr = c(1, vapply(t, function(u) mean(d >= u), 0), 0),
    fnr = c(0, vapply(t, function(u) mean(s < u), 0), 1)
  )
}

#' The equal error rate of the lower convex hull of the DET points.
#' @noRd
.lpeer <- function(det) {
  o <- order(det[["fpr"]], -det[["fnr"]])
  x <- det[["fpr"]][o]
  y <- det[["fnr"]][o]
  h <- integer(0)
  for (i in seq_along(x)) {
    while (length(h) >= 2L) {
      a <- h[length(h) - 1L]
      b <- h[length(h)]
      cr <- (x[b] - x[a]) * (y[i] - y[a]) - (y[b] - y[a]) * (x[i] - x[a])
      if (cr <= 0) h <- h[-length(h)] else break
    }
    h <- c(h, i)
  }
  x <- x[h]
  y <- y[h]
  f <- y - x
  j <- which(f <= 0)[1L]
  if (j == 1L) {
    return(x[1L])
  }
  t <- f[j - 1L] / (f[j - 1L] - f[j])
  x[j - 1L] + t * (x[j] - x[j - 1L])
}
