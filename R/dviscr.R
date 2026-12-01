#' Screen unidentified remains against relatives' reference profiles
#'
#' For disaster victim identification, missing-person work or familial
#' searching: every profile of `rem` (remains, or a crime-scene profile) is
#' compared with every reference profile, each reference standing in a
#' stated relationship to the person sought (the person's own sample, a
#' parent, a full or half sibling, a cousin), and the pairs are ranked by
#' the kinship index of that relationship against no relationship (Weir
#' 2020, sections 12.2.2.3 and 12.3; Brenner and Weir 2003). Each index is
#' that of [kinidx()] at the markers both profiles have.
#'
#' @section Setting and notation:
#' For remains profile \eqn{G_2} and reference \eqn{G_1} whose relationship
#' to the person sought has identity-by-descent probabilities \eqn{(k_0,
#' k_1, k_2)}{(k0, k1, k2)}: (0, 0, 1) for `"self"`, (0, 1, 0) `"parent"`
#' (or child), (1/4, 1/2, 1/4) `"sibling"`, (1/2, 1/2, 0) `"half"` (half
#' sibling, grandparent, uncle) and (3/4, 1/4, 0) `"cousin"`.
#'
#' @section Estimator:
#' At a marker, with \eqn{P(G_2)} the product-rule probability of \eqn{G_2},
#' \deqn{\mathrm{KI} = k_0 + k_1 \frac{\tfrac12 \sum_{x \in G_1}
#' q_x(G_2)}{P(G_2)} + k_2 \frac{1\{G_2 = G_1\}}{P(G_2)},}{KI = k0 + k1
#' ((1/2) sum_(x in G1) q_x(G2)) / P(G2) + k2 1(G2 = G1) / P(G2),}
#' the sum over the two alleles of \eqn{G_1}, with \eqn{q_x(G_2)} the
#' chance that a person given \eqn{x} by descent and another allele at
#' random has \eqn{G_2}: \eqn{p_x} if \eqn{G_2 = xx}, \eqn{p_y} if \eqn{G_2 =
#' xy}, 0 if \eqn{G_2} lacks \eqn{x}. The pair's index is the product over
#' the markers typed in both; `nloc` counts them.
#'
#' @section Error rates:
#' For any relationship the index is a likelihood ratio, so its mean over
#' unrelated pairs is 1 and, by Markov's inequality, an unrelated pair
#' reaches an index \eqn{t} with chance at most \eqn{\min(1, 1/t)}{min(1,
#' 1/t)} (a chance is at most 1): among \eqn{N} unrelated pairs at most
#' \eqn{\min(N, N/t)}{min(N, N/t)} are expected at or above \eqn{t}.
#' `nfp` gives that bound for each pair's index (\eqn{N} the number of
#' pairs screened, an upper bound on the unrelated ones), so an index below
#' 1 gives \eqn{N}.
#'
#' @section Algorithm:
#' For every pair of a remains profile and a reference: the markers typed
#' in both, the marker index above from `freq` (an allele absent from
#' `freq` is refused), their product, and `nfp` \eqn{= \min(N, N /
#' KI)}{= min(N, N / KI)};
#' the pairs sorted by index, largest first (ties by `rem`, then `ref`).
#' \eqn{O(n_{rem}\, n_{ref}\, L)}{O(n_rem n_ref L)} for \eqn{L}{L} markers.
#'
#' @section Assumptions and limits:
#' Unrelated founders, Hardy-Weinberg and independent markers, no mutation
#' (one inconsistent marker gives an index of 0 for parent and self), no
#' coancestry, and frequencies from the relevant population. A pair is
#' compared at the markers both profiles have, so pairs with fewer markers
#' carry less weight. A high index is a lead, not an identification.
#'
#' @param rem The profiles to identify: a data frame with columns `id`,
#'   `locus`, `a1` and `a2`.
#' @param refs The reference profiles, same form.
#' @param freq The allele frequencies: a data frame with columns `locus`,
#'   `allele` and `freq`; every allele of `rem` must be listed.
#' @param rel The relationship of each reference to the person sought:
#'   `"self"`, `"parent"`, `"sibling"`, `"half"` or `"cousin"`, as a
#'   character vector named by the ids of `refs`, or one value for all.
#' @return A data frame, one row per pair, by decreasing index (ties
#'   by `rem`, then `ref`, in byte order): `rem`,
#'   `ref`, `rel`, `nloc`, `log10lr`, `lr` and `nfp`.
#'
#'   Errors: profiles not in that form; an unknown relationship or a
#'   reference without one; an allele of `rem` not in `freq`.
#' @references
#'   Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
#'   Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 12,
#'   sections 12.2.2.3 and 12.3. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-12}
#'
#'   Brenner, C. H. and Weir, B. S. (2003). Issues and strategies in the DNA
#'   identification of World Trade Center victims. *Theoretical Population
#'   Biology*, 63(3), 173-178. \doi{10.1016/S0040-5809(03)00008-X}
#' @seealso [kinidx()], [pedlr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' freq <- data.frame(locus = rep(c("L", "M"), each = 3),
#'                    allele = c("a", "b", "c", "x", "y", "z"),
#'                    freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
#' rem <- data.frame(id = rep(c("R1", "R2"), each = 2), locus = c("L", "M"),
#'                   a1 = c("a", "x", "b", "z"), a2 = c("b", "y", "c", "z"))
#' refs <- data.frame(id = rep(c("F1", "F2"), each = 2), locus = c("L", "M"),
#'                    a1 = c("a", "x", "c", "y"), a2 = c("c", "x", "c", "z"))
#' dviscr(rem, refs, freq, rel = c(F1 = "parent", F2 = "sibling"))
#' @export
dviscr <- function(rem, refs, freq, rel) {
  nm <- "dviscr"
  rm <- .frref(.frdf(rem, c("id", "locus", "a1", "a2"), "rem", nm), nm, "rem")
  rf <- .frref(.frdf(refs, c("id", "locus", "a1", "a2"), "refs", nm), nm,
               "refs")
  f <- .frfq(freq, nm)
  ks <- list(self = c(0, 0, 1), parent = c(0, 1, 0),
             sibling = c(0.25, 0.5, 0.25), half = c(0.5, 0.5, 0),
             cousin = c(0.75, 0.25, 0))
  if (is.factor(rel)) rel <- as.character(rel)
  if (!is.character(rel) || anyNA(rel) || !all(rel %in% names(ks))) {
    .ckstop(nm, "`rel` must be among %s", .frand(dQuote(names(ks), FALSE)))
  }
  if (length(rel) == 1L && is.null(names(rel))) {
    rel <- stats::setNames(rep(rel, length(rf)), names(rf))
  }
  if (is.null(names(rel)) || !all(names(rf) %in% names(rel))) {
    .ckstop(nm, "`rel` must name the relationship of every reference")
  }
  pr <- expand.grid(i = seq_along(rm), j = seq_along(rf))
  out <- lapply(seq_len(nrow(pr)), function(r) {
    a <- names(rm)[pr$i[r]]
    b <- names(rf)[pr$j[r]]
    ls <- intersect(names(rm[[a]]), names(rf[[b]]))
    k <- ks[[rel[[b]]]]
    v <- vapply(ls, function(l) {
      .dvki(rf[[b]][[l]], rm[[a]][[l]], f[[l]], k, l, nm)
    }, 0)
    c(length(ls), sum(log10(v)))
  })
  m <- do.call(rbind, out)
  d <- data.frame(rem = names(rm)[pr$i], ref = names(rf)[pr$j],
                  rel = unname(rel[names(rf)[pr$j]]), nloc = m[, 1L],
                  log10lr = m[, 2L], lr = 10^m[, 2L])
  d[["nfp"]] <- pmin(nrow(d), nrow(d) / d[["lr"]])
  d <- d[order(-d[["log10lr"]], d[["rem"]], d[["ref"]], method = "radix"),
         ]
  rownames(d) <- NULL
  d
}

#' The kinship index of one marker: reference g1, remains g2.
#' @noRd
.dvki <- function(g1, g2, f, k, l, fn) {
  if (is.null(f) || !all(g2 %in% names(f))) {
    .ckstop(fn, "an allele of `rem` at marker %s is not in `freq`", l)
  }
  pg <- if (g2[1L] == g2[2L]) f[[g2[1L]]]^2 else 2 * f[[g2[1L]]] * f[[g2[2L]]]
  qx <- function(x) {
    if (!x %in% g2) {
      return(0)
    }
    o <- g2[-match(x, g2)]
    f[[o]]
  }
  r1 <- 0.5 * (qx(g1[1L]) + qx(g1[2L])) / pg
  r2 <- if (setequal(g1, g2) && (g1[1L] == g1[2L]) == (g2[1L] == g2[2L])) {
    1 / pg
  } else {
    0
  }
  k[1L] + k[2L] * r1 + k[3L] * r2
}
