#' Bullet signatures: cross-correlation, distance and the sequence average
#' maximum
#'
#' Compares two bullet land signatures (striation heights along the land
#' engraved area, already extracted and detrended) by their largest
#' cross-correlation over relative shifts, the shift where it is reached
#' and the root-mean-square height difference there; and summarises a
#' land-by-land matrix of similarity scores between two bullets by its
#' sequence averages and their maximum, SAM (VanderPlas, Carriquiry,
#' Hofmann, Hamby and Tai 2020, sec. 16.5.1).
#'
#' Errors: non-numeric signatures; fewer than three overlapping present
#' pairs at every shift; a signature with no variation over every overlap;
#' `scr` not square or with missing values.
#'
#' @section Setting and notation:
#' Signatures \eqn{a_1, \dots, a_{n_a}}{a_1, ..., a_n_a} and \eqn{b_1, \dots,
#' b_{n_b}}{b_1, ..., b_n_b}: heights at equally spaced positions (the same
#' spacing for both), missing values allowed (`NA`, typically at the ends).
#' At the shift \eqn{\ell}{l} the pairs compared are \eqn{(a_i, b_{i -
#' \ell})}{(a_i, b_(i - l))} for every \eqn{i}{i} where both are present;
#' \eqn{O_\ell}{O_l} is that set of indices and \eqn{m_\ell = |O_\ell|}{m_l =
#' |O_l|}. A positive \eqn{\ell}{l} moves \eqn{b}{b} to the right.
#'
#' @section Signature features:
#' \deqn{r_\ell = \frac{\sum_{O_\ell} (a_i - \bar a_\ell)(b_{i-\ell} - \bar
#' b_\ell)}{\sqrt{\sum_{O_\ell} (a_i - \bar a_\ell)^2 \sum_{O_\ell}
#' (b_{i-\ell} - \bar b_\ell)^2}},}{r_l = sum over O_l of (a_i - abar_l)
#' (b_(i-l) - bbar_l) / sqrt(sum (a_i - abar_l)^2 sum (b_(i-l) -
#' bbar_l)^2),}
#' the Pearson correlation of the overlapping pairs (means over
#' \eqn{O_\ell}{O_l}), for \eqn{|\ell| \le L}{|l| <= L} (`maxlag`) and
#' \eqn{m_\ell \ge 3}{m_l >= 3}. `ccf` is \eqn{\max_\ell r_\ell}{max over l
#' of r_l}, `lag` the \eqn{\ell}{l} attaining it (the smallest
#' \eqn{|\ell|}{|l|}, then the smaller \eqn{\ell}{l}, on ties), and
#' \deqn{D = \Big(\frac{1}{m_\ell} \sum_{O_\ell} (a_i -
#' b_{i-\ell})^2\Big)^{1/2}}{D = sqrt((1 / m_l) sum over O_l of (a_i -
#' b_(i-l))^2)}
#' at that shift, in the units of the heights. The default \eqn{L}{L} is
#' half the shorter signature, so that a correlation rests on at least about
#' half of it; correlations over short overlaps are large by chance.
#'
#' These are the cross-correlation and distance features in the form
#' stated here. Hare, Hofmann and Carriquiry (2017) define seven features
#' (including consecutive matching striae and counts of matching and
#' non-matching striae, from peaks and valleys of smoothed signatures); the
#' handbook names them without their definitions, and the striae features
#' are not computed here. Their random-forest score is not provided either
#' ([rfcls()] fits a random forest to features the user supplies).
#'
#' @section Sequence average maximum:
#' For a \eqn{p \times p}{p x p} matrix \eqn{A}{A} of land-to-land scores
#' (rows the lands of bullet 1 in scan order, columns those of bullet 2),
#' \deqn{\mathrm{SA}(A, k) = \frac{1}{p} \sum_{i=1}^{p} a_{i, ((i - 1 + k)
#' \bmod p) + 1}, \quad k = 0, \dots, p - 1, \qquad \mathrm{SAM}(A) =
#' \max_k \mathrm{SA}(A, k):}{SA(A, k) = (1 / p) sum_i a_(i, ((i - 1 + k)
#' mod p) + 1), k = 0, ..., p - 1, SAM(A) = max over k of SA(A, k):}
#' the mean score along each of the \eqn{p}{p} cyclic land alignments.
#' (The handbook writes the index as \eqn{(i + k) \bmod p + 1}{(i + k) mod
#' p + 1}, which shifts \eqn{k}{k} by one; the set of alignments, and so
#' SAM, is the same.) Hare et al. (2017) declared bullets from the same
#' barrel when the SAM of random-forest scores exceeded 0.5; no threshold
#' is applied here. `kmax` is the alignment attaining SAM (the first on
#' ties).
#'
#' @section Algorithm:
#' For each shift \eqn{\ell = -L, \dots, L}{l = -L, ..., L}, the index set
#' \eqn{O_\ell}{O_l} is formed, the means and sums of squares and
#' products computed over it (two passes), and \eqn{r_\ell}{r_l} kept
#' when \eqn{m_\ell \ge 3}{m_l >= 3} and both sums of squares are
#' positive; the maximum is found with the tie rule above, and \eqn{D}{D}
#' computed at that shift. \eqn{O((2L + 1) \min(n_a, n_b))}{O((2L + 1)
#' min(n_a, n_b))}. SAM: the \eqn{p}{p} cyclic diagonal means, then their
#' maximum, \eqn{O(p^2)}{O(p^2)}; missing scores are not allowed.
#'
#' @section Assumptions:
#' The two signatures are sampled at the same spacing and in the same
#' direction along the land, and were detrended alike; the features
#' compare shapes, so a difference in scale (calibration) lowers \eqn{D}{D}'s
#' meaning but not \eqn{r}{r}. The lands of both bullets are in scan order,
#' so that the true alignment is one of the cyclic ones. The features
#' carry no error rates by themselves: their distribution under same and
#' different sources must come from reference studies.
#'
#' @section What is not done:
#' Extraction of signatures from 3D scans (choice of the stable
#' cross-section, groove removal, loess detrending) is not done; see
#' [chmb()] for detrending and [cmpsc()] for the CMPS score of two
#' signatures.
#'
#' @param a,b Two signatures: numeric vectors (missing values allowed), or
#'   both `NULL` when only `scr` is given.
#' @param scr `NULL` (no sequence averages), or a square numeric matrix of
#'   land-to-land scores.
#' @param maxlag Largest shift \eqn{L}{L} in positions: a whole number at
#'   least 0; `NULL` for half the shorter signature.
#' @return A list with, when `a` and `b` are given, `ccf`, `lag`, `d`, `n`
#'   (\eqn{m_\ell}{m_l} at `lag`) and `prof`, a data frame of `lag`, `ccf`
#'   and `n` over the shifts tried; and, when `scr` is given, `sa` (named by
#'   `k`), `sam` and `kmax`.
#' @references
#'   VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
#'   (2020). An introduction to firearms examination for researchers in
#'   statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 365-390. Chapman and
#'   Hall/CRC, Boca Raton. Section 16.5.1. \doi{10.1201/9780367527709-16}
#'
#'   Hare, E., Hofmann, H. and Carriquiry, A. (2017). Automatic matching of
#'   bullet land impressions. *Annals of Applied Statistics*, 11(4),
#'   2332-2356. \doi{10.1214/17-AOAS1080}
#' @seealso [cmpsc()], [chmb()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' s <- cumsum(rnorm(300))
#' a <- s[21:280] + rnorm(260, 0, 0.3)
#' b <- s[31:290] + rnorm(260, 0, 0.3)
#' r <- blfeat(a, b)
#' r[c("ccf", "lag", "d")]
#' scr <- matrix(0.1, 6, 6)
#' scr[cbind(1:6, c(3:6, 1:2))] <- 0.8
#' blfeat(scr = scr)[c("sam", "kmax")]
#' @export
blfeat <- function(a = NULL, b = NULL, scr = NULL, maxlag = NULL) {
  fn <- "blfeat"
  out <- list()
  if (!is.null(a) || !is.null(b)) {
    out <- .blsig(a, b, maxlag, fn)
  }
  if (!is.null(scr)) out <- c(out, .blsam(scr, fn))
  if (!length(out)) .ckstop(fn, "give two signatures `a` and `b`, or `scr`")
  out
}

#' Cross-correlation profile of two signatures and its maximum.
#' @noRd
.blsig <- function(a, b, maxlag, fn) {
  ck <- function(x, w) {
    if (!is.numeric(x) || !length(x) || any(is.infinite(x))) {
      .ckstop(fn, "`%s` must be numbers (missing values allowed)", w)
    }
    as.numeric(x)
  }
  a <- ck(a, "a")
  b <- ck(b, "b")
  na <- length(a)
  nb <- length(b)
  if (is.null(maxlag)) {
    maxlag <- floor(min(na, nb) / 2)
  } else {
    maxlag <- .cknum(maxlag, "maxlag", fn, min = 0, whole = TRUE)
  }
  ls <- seq.int(-maxlag, maxlag)
  st <- vapply(ls, function(l) {
    i <- seq_len(na)
    j <- i - l
    ok <- j >= 1L & j <= nb
    i <- i[ok]
    j <- j[ok]
    ok <- !is.na(a[i]) & !is.na(b[j])
    x <- a[i[ok]]
    y <- b[j[ok]]
    m <- length(x)
    if (m < 3L) {
      return(c(NA, m, NA))
    }
    dx <- x - mean(x)
    dy <- y - mean(y)
    den <- sqrt(sum(dx^2) * sum(dy^2))
    c(if (den > 0) sum(dx * dy) / den else NA, m, sqrt(mean((x - y)^2)))
  }, numeric(3))
  r <- st[1L, ]
  if (all(is.na(r))) {
    .ckstop(fn, paste("no shift has three overlapping present pairs with",
                      "variation in both signatures"))
  }
  best <- which(r == max(r, na.rm = TRUE))
  best <- best[order(abs(ls[best]), ls[best])][1L]
  list(ccf = r[best], lag = ls[best], d = st[3L, best],
       n = as.integer(st[2L, best]),
       prof = data.frame(lag = ls, ccf = r, n = as.integer(st[2L, ])))
}

#' Sequence averages of a land-by-land score matrix and their maximum.
#' @noRd
.blsam <- function(scr, fn) {
  if (!is.matrix(scr) || !is.numeric(scr) || nrow(scr) != ncol(scr) ||
        anyNA(scr) || !nrow(scr)) {
    .ckstop(fn, paste("`scr` must be a square numeric matrix with no",
                      "missing values"))
  }
  p <- nrow(scr)
  i <- seq_len(p)
  sa <- vapply(0:(p - 1L), function(k) {
    mean(scr[cbind(i, (i - 1L + k) %% p + 1L)])
  }, 0)
  names(sa) <- 0:(p - 1L)
  list(sa = sa, sam = max(sa), kmax = unname(which.max(sa)) - 1L)
}
