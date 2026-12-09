#' Detection error trade-off (DET) curve and equal error rate
#'
#' The miss and false-alarm rates of a comparison system at every
#' threshold of its scores (or log likelihood ratios), the equal error rate
#' of the ROC convex hull, and precision and recall at each threshold;
#' plots of the DET curve, of the histograms of the scores by class (the
#' four panels of Ramos et al. 2020, Figure 7.3, without ROC and
#' calibration, which [lrperf()] and [eceplt()] cover) and of precision
#' and recall against the threshold (VanderPlas et al. 2020, Figure 16.8).
#'
#' @section Setting and notation:
#' Scores \eqn{s_1, \dots, s_{N_s}}{s_1, ..., s_Ns} of same-source
#' (target) and \eqn{d_1, \dots, d_{N_d}}{d_1, ..., d_Nd} of
#' different-source (non-target) comparisons; a larger score supports the
#' same source. At threshold \eqn{t} the system decides "same source" when
#' the score exceeds \eqn{t}.
#'
#' @section Estimators:
#' \deqn{P_\mathrm{miss}(t) = \frac{1}{N_s} \sum_i 1(s_i \le t), \qquad
#' P_\mathrm{fa}(t) = \frac{1}{N_d} \sum_j 1(d_j > t),}{Pmiss(t) = (1/Ns)
#' sum_i 1(s_i <= t), Pfa(t) = (1/Nd) sum_j 1(d_j > t),}
#' for \eqn{t = -\infty}{t = -Inf} and every distinct score, so the
#' points run from \eqn{(P_\mathrm{fa}, P_\mathrm{miss}) = (1, 0)}{(Pfa,
#' Pmiss) = (1, 0)} to \eqn{(0, 1)}. Recall is \eqn{1 -
#' P_\mathrm{miss}}{1 - Pmiss} and precision \eqn{\mathrm{TP} /
#' (\mathrm{TP} + \mathrm{FP})}{TP / (TP + FP)} with \eqn{\mathrm{TP} = N_s
#' (1 - P_\mathrm{miss})}{TP = Ns (1 - Pmiss)}, \eqn{\mathrm{FP} = N_d
#' P_\mathrm{fa}}{FP = Nd Pfa} (`NA` where nothing is called same source);
#' precision depends on the ratio \eqn{N_s / N_d}{Ns / Nd} of the set, so
#' it describes casework only where that ratio is the casework one.
#'
#' The equal error rate is that of the ROC convex hull (ROCCH-EER;
#' Brummer and du Preez 2006):
#' \deqn{\mathrm{EER} = \max_{w \in [0, 1]} \min_t \{w\,P_\mathrm{fa}(t) +
#' (1 - w)\,P_\mathrm{miss}(t)\},}{EER = max over w in [0, 1] of min over t
#' of (w Pfa(t) + (1 - w) Pmiss(t)),}
#' the point where the lower convex hull of the points crosses
#' \eqn{P_\mathrm{fa} = P_\mathrm{miss}}{Pfa = Pmiss}. It is the largest
#' error a threshold set for the worst prior can be held to, and is
#' defined for ties and for few scores, unlike the crossing of the step
#' curves (Martin et al. 1997). The hull holds the two trivial decisions
#' (always or never same source), so the EER is at most 1/2.
#'
#' @section Algorithm:
#' Sort the pooled scores once, \eqn{O((N_s + N_d)\log(N_s + N_d))}{O(N
#' log N)}; the lower hull by Andrew's monotone chain over the points in
#' increasing \eqn{P_\mathrm{fa}}{Pfa}; the EER by linear interpolation on
#' the hull edge where \eqn{P_\mathrm{miss} - P_\mathrm{fa}}{Pmiss - Pfa}
#' changes sign.
#'
#' @section Assumptions:
#' Comparisons independent and representative of casework; the curve
#' measures discrimination only: a set of likelihood ratios with a good
#' DET curve can be badly calibrated (Ramos et al. 2020, sec. 7.4). No
#' interval is computed.
#'
#' @param same,diff Scores (or log likelihood ratios) of same-source and
#'   different-source comparisons: finite numbers, at least one each.
#' @return A list of class `detcrv`: `tab`, a data frame with one row per
#'   threshold: `thr`, `pfa`, `pmiss`, `prec`, `rec`; `eer`; `hull`, a data
#'   frame `pfa`, `pmiss` of the hull vertices; `same`, `diff`.
#'
#'   Errors: non-finite scores; an empty class.
#' @references
#'   Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
#'   Validation of forensic automatic likelihood ratio methods. In Banks,
#'   D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 7, section 7.4, Figure 7.3. Chapman and
#'   Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7. \doi{10.1201/9780367527709-7}
#'
#'   VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
#'   (2020). An introduction to firearms examination for researchers in
#'   statistics. In the same handbook, chapter 16, section 16.4, Figure
#'   16.8. \doi{10.1201/9780367527709-16}
#'
#'   Martin, A., Doddington, G., Kamm, T., Ordowski, M. and Przybocki, M.
#'   (1997). The DET curve in assessment of detection task performance.
#'   *Proceedings of Eurospeech 1997*, 1895-1898.
#'   \doi{10.21437/eurospeech.1997-504}
#'
#'   Brummer, N. and du Preez, J. (2006). Application-independent evaluation
#'   of speaker detection. *Computer Speech and Language*, 20(2-3),
#'   230-275. \doi{10.1016/j.csl.2005.08.001}
#' @seealso [cllr()], [tipplt()], [eceplt()], [lrperf()], [cmcnt()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' r <- detcrv(rnorm(200, 2), rnorm(300))
#' r$eer
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' plot(r, type = "hist")
#' plot(r, type = "pr")
#' par(op)
#' @export
detcrv <- function(same, diff) {
  fn <- "detcrv"
  same <- .cknum(same, "same", fn, scalar = FALSE)
  diff <- .cknum(diff, "diff", fn, scalar = FALSE)
  k <- .Call(C_clab_r_detcrv, as.double(same), as.double(diff))
  r <- list(tab = data.frame(thr = k$thr, pfa = k$pfa, pmiss = k$pmiss,
                             prec = k$prec, rec = k$rec),
            eer = k$eer,
            hull = data.frame(pfa = k$hpfa, pmiss = k$hpmiss), same = same,
            diff = diff)
  structure(r, class = "detcrv")
}

#' @rdname detcrv
#' @param x A `detcrv` result.
#' @param type `"det"` (the default: miss against false-alarm rate on
#'   normal-deviate scales, with the EER marked), `"hist"` (histograms of
#'   the scores of
#'   the two classes) or `"pr"` (precision and recall against the threshold).
#' @inheritParams plot.cjpost
#' @export
plot.detcrv <- function(x, type = c("det", "hist", "pr"), ..., main = NULL,
                        col = NULL, pal = NULL) {
  .pck(x, "detcrv", c("tab", "eer", "same", "diff"))
  type <- .ckmarg("type", "plot")
  tb <- x$tab
  if (type == "pr") {
    w <- is.finite(tb$thr)
    d <- .plines(tb$thr[w], list(precision = tb$prec[w], recall = tb$rec[w]),
                 .pmain(main, "Precision and recall against the threshold"),
                 "Threshold", "Rate", col, pal, type = "s",
                 where = "bottomleft", ...)
    return(invisible(d))
  }
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  if (type == "hist") {
    br <- pretty(range(x$same, x$diff), 30L)
    hs <- graphics::hist(x$same, br, plot = FALSE)
    hd <- graphics::hist(x$diff, br, plot = FALSE)
    .pfrm(range(br), c(0, max(hs$density, hd$density)),
          .pmain(main, "Scores by class"), "Score", "Density", ...)
    graphics::rect(br[-length(br)], 0, br[-1L], hd$density,
                   col = grDevices::adjustcolor(cl[2L], 0.45), border = NA)
    graphics::rect(br[-length(br)], 0, br[-1L], hs$density,
                   col = grDevices::adjustcolor(cl[1L], 0.45), border = NA)
    .pkey("topright", c("same source", "different source"), cl, pch = 15)
    return(invisible(data.frame(lo = br[-length(br)], hi = br[-1L],
                                same = hs$density, diff = hd$density)))
  }
  w <- tb$pfa > 0 & tb$pfa < 1 & tb$pmiss > 0 & tb$pmiss < 1
  at <- c(0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.9)
  lim <- stats::qnorm(range(at, tb$pfa[w], tb$pmiss[w]))
  .pfrm(lim, lim, .pmain(main, sprintf("DET curve (EER %.3f)", x$eer)),
        "False alarm rate (%)", "Miss rate (%)", xaxt = "n", yaxt = "n", ...)
  graphics::axis(1, stats::qnorm(at), 100 * at)
  graphics::axis(2, stats::qnorm(at), 100 * at)
  graphics::abline(0, 1, lty = 3, col = "#636363")
  graphics::lines(stats::qnorm(tb$pfa[w]), stats::qnorm(tb$pmiss[w]),
                  type = "s", col = cl[1L], lwd = 2)
  if (x$eer > 0 && x$eer < 1) {
    graphics::points(stats::qnorm(x$eer), stats::qnorm(x$eer), pch = 19,
                     col = cl[2L])
  }
  invisible(data.frame(pfa = tb$pfa[w], pmiss = tb$pmiss[w]))
}
