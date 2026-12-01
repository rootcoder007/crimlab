#' Verbal equivalents of likelihood ratios
#'
#' Puts each likelihood ratio into the band of a published verbal scale and
#' gives its words: the ENFSI (2015) scale, the scale of Nordgaard et al.
#' (2012) used by the Swedish National Forensic Centre, or the grades of
#' Jeffreys. A verbal scale is a convention for reporting a number; it says
#' nothing the number does not, and a band cannot be read back as a number.
#'
#' @section Setting and notation:
#' \eqn{\mathrm{LR} = P(E \mid H_1) / P(E \mid H_2)}{LR = P(E | H1) / P(E |
#' H2)}, the ratio of the probabilities of the findings under the first and
#' the second proposition; \eqn{a = |\log_{10}\mathrm{LR}|}{a = |log10 LR|}.
#' A ratio above 1 supports the first proposition, below 1 the second.
#' @section Scales:
#' `"enfsi"` (as given by Aitken and Taroni 2020, section 1.11, and as
#' [preslr()] bands it): no support at \eqn{a = 0}{a = 0}; weak for \eqn{0 <
#' a \le 1}{0 < a <= 1}; moderate for \eqn{1 < a \le 2}{1 < a <= 2};
#' moderately strong to 3; strong to 4; very strong to 6; extremely strong
#' above 6. `grade` is 0 to 6, negative when the second proposition is
#' supported.
#'
#' `"nordgaard"` (Table 1.2 of Aitken and Taroni 2020): +4 for
#' \eqn{\mathrm{LR} \ge 10^6}{LR >= 1e6}, +3 for \eqn{6000 \le \mathrm{LR} <
#' 10^6}{6000 <= LR < 1e6}, +2 for \eqn{100 \le \mathrm{LR} < 6000}{100 <= LR
#' < 6000}, +1 for \eqn{6 \le \mathrm{LR} < 100}{6 <= LR < 100}, 0 for
#' \eqn{1/6 \le \mathrm{LR} < 6}{1/6 <= LR < 6}, \eqn{-1} for \eqn{1/100 <
#' \mathrm{LR} < 1/6}{1/100 < LR < 1/6}, \eqn{-2} for \eqn{1/6000 <
#' \mathrm{LR} \le 1/100}{1/6000 < LR <= 1/100}, \eqn{-3} for \eqn{10^{-6} <
#' \mathrm{LR} \le 1/6000}{1e-6 < LR <= 1/6000} and \eqn{-4} for
#' \eqn{\mathrm{LR} \le 10^{-6}}{LR <= 1e-6}. The printed table puts
#' \eqn{\mathrm{LR} = 1/100}{LR = 1/100} in both \eqn{-1} and \eqn{-2}; it
#' is given \eqn{-2} here, the reciprocal of the band of 100.
#'
#' `"jeffreys"` (Table 1.1 of Aitken and Taroni 2020, from Jeffreys 1983),
#' with Jeffreys's \eqn{K} the ratio for the second proposition, \eqn{K =
#' 1/\mathrm{LR}}{K = 1 / LR}: grade 0 (second proposition supported) for
#' \eqn{\mathrm{LR} \le 1}{LR <= 1}; grade \eqn{g = 1, \dots, 4}{g = 1, ...,
#' 4} for \eqn{10^{(g - 1)/2} < \mathrm{LR} \le 10^{g/2}}{10^((g - 1) / 2) <
#' LR <= 10^(g / 2)} (not worth more than a bare mention, substantial,
#' strong, very strong); grade 5 (decisive) above 100. The printed table
#' uses strict inequalities and leaves the bounds unassigned; each bound
#' goes to the lower grade here. The scale grades support for the first
#' proposition only.
#' @section Edge cases:
#' A ratio of 0 or `Inf` takes the extreme band; `NA` gives `NA`.
#'
#' @section Algorithm:
#' \eqn{a} computed for each ratio and its band looked up in the scale's
#' table (closed intervals as stated above).
#'
#' @section Assumptions:
#' None: the words are a convention attached to the number.
#'
#' @param lr Likelihood ratios: numbers from 0 (`Inf` allowed, `NA` kept).
#' @param scale `"enfsi"` (the default), `"nordgaard"` or `"jeffreys"`.
#' @return A data frame, one row per ratio: `lr`, `log10lr`, `grade` (the
#'   band, signed by direction where the scale is), `words` (the verbal
#'   expression) and `favours` (`"first"`, `"second"` or `"neither"`).
#'
#'   Errors: `lr` not numbers from 0; an unknown `scale`.
#' @references
#'   Aitken, C. and Taroni, F. (2020). The history of forensic inference and
#'   statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
#'   H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1,
#'   section 1.11, Tables 1.1 and 1.2. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-1}
#'
#'   ENFSI (2015). *ENFSI Guideline for Evaluative Reporting in Forensic
#'   Science*. European Network of Forensic Science Institutes.
#'
#'   Nordgaard, A., Ansell, R., Drotz, W. and Jaeger, L. (2012). Scale of
#'   conclusions for the value of evidence. *Law, Probability and Risk*,
#'   11(1), 1-24. \doi{10.1093/lpr/mgr020}
#'
#'   Jeffreys, H. (1983). *Theory of Probability* (3rd ed.). Clarendon
#'   Press, Oxford.
#' @seealso [preslr()], [lrpost()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lrverb(c(0.002, 1, 50, 2e4, 1e7))
#' lrverb(c(0.002, 1, 50, 2e4, 1e7), "nordgaard")
#' @export
lrverb <- function(lr, scale = c("enfsi", "nordgaard", "jeffreys")) {
  nm <- "lrverb"
  scale <- .ckmarg("scale", nm)
  if (!is.numeric(lr) || !length(lr) || any(lr < 0, na.rm = TRUE)) {
    .ckstop(nm, "`lr` must be numbers from 0, at least one")
  }
  lr <- as.numeric(lr)
  l10 <- log10(lr)
  g <- switch(scale, enfsi = .lvenf(l10), nordgaard = .lvnor(lr),
              jeffreys = .lvjef(lr))
  w <- switch(
    scale,
    enfsi = c("no support", "weak support", "moderate support",
              "moderately strong support", "strong support",
              "very strong support", "extremely strong support")[abs(g) + 1L],
    nordgaard = c("support neither one nor the other", "support to some extent",
                  "support", "strong support",
                  "extremely strong support")[abs(g) + 1L],
    jeffreys = c("second proposition supported",
                 "not worth more than a bare mention", "substantial", "strong",
                 "very strong", "decisive")[g + 1L]
  )
  fav <- ifelse(g < 0, "second", "neither")
  fav <- ifelse(g > 0, "first", fav)
  if (scale == "jeffreys") fav <- ifelse(g > 0, "first", "second")
  fav[is.na(g)] <- NA
  data.frame(lr = lr, log10lr = l10, grade = g, words = w, favours = fav)
}

#' ENFSI band of log10 ratios, signed.
#' @noRd
.lvenf <- function(l10) {
  a <- abs(l10)
  b <- findInterval(a, c(0, 1, 2, 3, 4, 6), left.open = TRUE)
  b[!is.na(a) & a == 0] <- 0L
  as.integer(sign(l10) * b)
}

#' Nordgaard scale of ratios.
#' @noRd
.lvnor <- function(lr) {
  g <- findInterval(lr, c(1 / 6, 6, 100, 6000, 1e6)) - 1L
  lo <- !is.na(lr) & lr < 1 / 6
  g[lo] <- -1L - findInterval(-lr[lo], -c(1 / 100, 1 / 6000, 1e-6))
  as.integer(g)
}

#' Jeffreys grade of ratios.
#' @noRd
.lvjef <- function(lr) {
  as.integer(findInterval(lr, 10^(c(0, 1, 2, 3, 4) / 2), left.open = TRUE))
}
