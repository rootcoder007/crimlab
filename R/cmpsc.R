#' Congruent matching profile segments (CMPS) of two bullet signatures
#'
#' How many pieces of one land engraved area's signature line up, at one
#' common shift, with another's: the CMPS score of Chen et al. (2019), the
#' count of congruent matching profile segments, with its share of the
#' segments. A high score points to the same barrel, a low one to
#' different barrels; no threshold is implied, since the scores of same-
#' and different-source pairs depend on the data and the settings (Ju and
#' Hofmann 2022).
#'
#' The comparison signature `a`, from its first value to its last, is cut
#' into consecutive basis segments of `len` points (a shorter remainder at
#' the end is dropped). Each segment is taken at the lengths `len`, `2 len`,
#' `4 len`, ... (one per element of `npeaks`), widened about its centre and
#' cut at the ends of `a`. At each length its cross-correlation with the
#' reference `b` (Pearson correlation over the pairs with neither value
#' missing) is computed at every lag that leaves enough pairs in common:
#' the smaller of 0.9 times the segment's values and a tenth of the values
#' of `b`, rounded, so a segment may hang over the end of `b`. The lags of
#' its `npeaks` highest local maxima are its peaks there. A segment's
#' candidates are the peaks of its longest length that lie within `tx`
#' points of a peak at every shorter length (with one element of `npeaks`,
#' all its peaks). The congruent lag is, of all the candidates in ascending
#' order with repeats kept, the middle one (rounded up) of those that the
#' most segments have a candidate within `tx` of; those segments are the
#' congruent matching profile segments, and their number is the score.
#' These are the rules of cmpsR (Ju and Hofmann 2022), which `cmpsc()`
#' reproduces exactly, including a lag that falls on a half point when the
#' overlap needed is not a whole number of points.
#'
#' With `full = TRUE` a lag is used only when the widened segment lies
#' wholly inside `b`: correlations from a few points at the ends are left
#' out, at the price of segments near the ends that cannot reach their lag
#' (and a reference shorter than a widened segment gives no peaks, where
#' the default refuses it). The scores then differ from cmpsR's by about
#' one segment on simulated pairs.
#'
#' Signatures are taken as they come (detrended profiles, as `bulletxtrctr`
#' extracts them; Hare et al. 2017), in points of one spacing; [chmb()]
#' compares the raw profiles of tool marks instead.
#'
#' @section Setting and notation:
#' Signatures \eqn{a}{a} (comparison) and \eqn{b}{b} (reference) at one
#' spacing; basis segments \eqn{s = 1, \dots, S}{s = 1, ..., S} of
#' \eqn{\lambda}{len} points; levels \eqn{h = 1, \dots, H}{h = 1, ..., H}
#' (the elements of `npeaks`, \eqn{k_h}{k_h} peaks at level \eqn{h}{h},
#' the segment widened to \eqn{2^{h-1} \lambda}{2^(h-1) len} points);
#' \eqn{t_x}{tx} the tolerance in points.
#'
#' In symbols: the cross-correlation of segment \eqn{s} (points
#' \eqn{t \in s}{t in s} of `a`) with `b` at lag \eqn{\ell}{l} is
#' \deqn{r_s(\ell) = \mathrm{cor}\{(a_t, b_{t + \ell}) : t \in s,\ a_t,
#'   b_{t + \ell} \mbox{ not missing}\},}{r_s(l) = cor(a_t, b_(t + l)) over
#'   t in s with neither missing,}
#' and with \eqn{C_s} the candidate lags of segment \eqn{s} and
#' \eqn{\ell^*}{l*} the congruent lag, the score is
#' \deqn{\mathrm{CMPS} = \#\{s : \min_{c \in C_s} |c - \ell^*| \le
#'   t_x\},}{CMPS = #{s : min over c in C_s of |c - l*| <= tx},}
#' \eqn{t_x} = `tx`, and `scaled` is CMPS over the number of basis
#' segments.
#'
#' @section Algorithm:
#' For every segment and level: the correlations \eqn{r_s(\ell)}{r_s(l)}
#' at every admissible lag (two-pass means and sums over the pairs
#' present); the local maxima (a value above its left neighbour and not
#' below its right, after missing correlations are dropped), the
#' \eqn{k_h}{k_h} highest kept. The candidates of a segment are filtered
#' from the coarsest level down, as above. All candidates are pooled and
#' sorted; for each the number of segments with a candidate within
#' \eqn{t_x}{tx} is counted, the maximum taken, and \eqn{\ell^*}{l*} the
#' middle of the candidates attaining it. Cost \eqn{O(S H n_b \lambda
#' 2^H)}{O(S H n_b len 2^H)} for the correlations.
#'
#' @section Assumptions:
#' The two signatures are of comparable land engraved areas, sampled at
#' the same resolution and orientation, with the curvature removed; a
#' single shift is assumed to align them (no stretch). The score has no
#' sampling distribution here: its meaning comes from reference scores.
#'
#' The score measures how far two signatures agree; it is evidence about
#' a source only through the scores of known same- and different-source
#' pairs of the same kind, measured the same way, and it is never by
#' itself an identification.
#'
#' Errors: `a` or `b` not numbers, or holding an infinite value; `len` not
#' a whole number from 2, or longer than `a` from its first value to its
#' last; `npeaks` not one to eight whole numbers from 1; `tx` not a whole
#' number from 0; `full` not `TRUE` or `FALSE`; with `full = FALSE`, `b`
#' shorter than a widened segment.
#'
#' VanderPlas et al. (2020, ch. 16, sec. 16.5) describe the signature-based
#' comparison of the land engraved areas of bullets, the setting of this score.
#'
#' @param a The comparison signature: numbers, `NA` for a missing point.
#' @param b The reference signature, the same way.
#' @param len The length of a basis segment in points: one whole number
#'   from 2, at most the points of `a` from its first value to its last.
#'   Default `50`.
#' @param npeaks The number of peaks at each segment length: one to eight
#'   whole numbers from 1 (`c(5, 3, 1)`, Chen et al.'s choice).
#' @param tx The tolerance in points: one whole number from 0. Default `25`.
#' @param full `FALSE` for the overlaps of cmpsR; `TRUE` for lags that keep
#'   a widened segment wholly inside `b`. Default `FALSE`.
#' @return An object of class `cmpsc`, a list: `score`, the number of
#'   congruent matching profile segments; `nseg`, the number of basis
#'   segments (the highest score possible); `scaled`, `score / nseg`;
#'   `pos`, the congruent lag (`b[t + pos]` lines up with `a[t]`; `NA`
#'   when no segment has a candidate); and `segs`, a data frame with one
#'   row per basis segment: `seg`, `start` (its first point in `a`),
#'   `ccp` (its candidate lag nearest `pos`, `NA` for none) and `cmps`.
#' @references
#'   Chen, Z., Chu, W., Soons, J. A., Thompson, R. M., Song, J. and Zhao,
#'   X. (2019). Fired bullet signature correlation using the Congruent
#'   Matching Profile Segments (CMPS) method. *Forensic Science
#'   International*, 305, 109964. \doi{10.1016/j.forsciint.2019.109964}
#'
#'   Ju, W. and Hofmann, H. (2022). An open-source implementation of the
#'   CMPS algorithm for assessing similarity of bullets. *The R Journal*,
#'   14(2), 268-287. \doi{10.32614/RJ-2022-035}
#'
#'   Hare, E., Hofmann, H. and Carriquiry, A. (2017). Automatic matching of
#'   bullet land impressions. *The Annals of Applied Statistics*, 11(4),
#'   2332-2356. \doi{10.1214/17-AOAS1080}
#'
#'   VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
#'   (2020). An introduction to firearms examination for researchers in
#'   statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
#'   *Handbook of Forensic Statistics*, chapter 16. Chapman and Hall/CRC, Boca
#'   Raton. \doi{10.1201/9780367527709-16}
#' @seealso [chmb()] for raw tool-mark profiles.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' a <- cumsum(rnorm(600, sd = 0.5)) + sin(seq_len(600) / 9)
#' b <- a[31:600] + rnorm(570, sd = 0.1)
#' cmpsc(a, b)
#' cmpsc(a, cumsum(rnorm(570, sd = 0.5)))$score
#' @export
cmpsc <- function(a, b, len = 50, npeaks = c(5, 3, 1), tx = 25,
                  full = FALSE) {
  .Call(C_clab_r_cmpsc, a, b, len, npeaks, tx, full)
}

#' @export
print.cmpsc <- function(x, ...) {
  cat(
    "cmpsc: ",
    x[["score"]],
    " of ",
    x[["nseg"]],
    " segments congruent (",
    format(x[["scaled"]]),
    ") at lag ",
    x[["pos"]],
    "\n",
    sep = ""
  )
  invisible(x)
}
