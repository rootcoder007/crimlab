#' Credit for pre-sentence custody
#'
#' The credit a Canadian court gives for time held in custody before
#' sentence: each day held counts for at most one day of the sentence
#' (Criminal Code s. 719(3)) or, where the circumstances justify it, for
#' at most one and a half days (s. 719(3.1)). With the sentence imposed,
#' the time left to serve after the credit is given too.
#'
#' With \eqn{d} the days held, \eqn{\rho}{ratio} the credit per day and
#' \eqn{S} the sentence in days, \deqn{\mathrm{credit} = \rho\, d, \quad
#' \mathrm{remain} = \max(S - \rho\, d, 0), \quad 0 \le \rho \le
#' 1.5,}{credit = ratio d, remain = max(S - ratio d, 0), 0 <= ratio <=
#' 1.5,} in days, unrounded: courts give reasons for the credit
#' (s. 719(3.2)), state it in the record (s. 719(3.3)) and round it in
#' their own way. A ratio
#' of 1.5 is the enhanced credit that R v. Summers (2014) holds is
#' generally available to an offender denied bail, because time held
#' before sentence earns no remission and no parole eligibility; a ratio
#' below 1 is a court's choice to give less than the maximum. Any further
#' mitigation for harsh conditions of custody is a matter of the sentence,
#' not of this arithmetic. The time left is the sentence less the credit,
#' and nothing when the credit is the larger.
#'
#' Notation: \eqn{d_i}, \eqn{\rho_i}{ratio_i} and \eqn{S_i} as above,
#' one row per value of `days` (`ratio` and `sentence` recycled from one
#' value). Algorithm: the closed form, element by element; no rounding.
#' Assumptions: the user's ratio is the one the court gives, and every
#' day of `days` is a day of custody for the offence sentenced. The
#' sources are statute and case law, which have no DOI.
#'
#' The function does the arithmetic of the statute for a ratio the user
#' supplies; whether enhanced credit is justified in a case is for the
#' court, and the result is not legal advice. It does not model remission,
#' parole or statutory release on the time left.
#'
#' Errors: `days` or `sentence` below 0 or not finite, `ratio` outside 0
#' to 1.5, `ratio` or `sentence` neither one value nor one per value of
#' `days`.
#'
#' @param days The days held in custody before sentence: numbers from 0.
#' @param ratio The credit for each day: one number, or one per value of
#'   `days`, from 0 to 1.5. Default 1.5.
#' @param sentence `NULL`, or the sentence imposed, in days: one number, or
#'   one per value of `days`, from 0.
#' @return A data frame with one row per value of `days`: `days`, `ratio`,
#'   `credit` and, with `sentence`, `sentence` and `remain` (the days left
#'   to serve).
#' @references
#'   Criminal Code, R.S.C. 1985, c. C-46, s. 719(3), (3.1), (3.2) and (3.3).
#'
#'   R. v. Summers, 2014 SCC 26, \[2014\] 1 S.C.R. 575.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' pscred(c(10, 30, 45))
#' pscred(c(10, 30, 45), ratio = c(1, 1.5, 1.5), sentence = 60)
#' @export
pscred <- function(days, ratio = 1.5, sentence = NULL) {
  f <- "pscred"
  days <- as.vector(.cknum(days, "days", f, scalar = FALSE, min = 0))
  ratio <- as.vector(.cknum(ratio, "ratio", f, scalar = FALSE, min = 0,
                            max = 1.5))
  n <- length(days)
  .pscone(ratio, n, "ratio", f)
  if (!is.null(sentence)) {
    sentence <- as.vector(.cknum(sentence, "sentence", f, scalar = FALSE,
                                 min = 0))
    .pscone(sentence, n, "sentence", f)
  }
  k <- .Call(C_clab_r_pscred, days, ratio, sentence)
  out <- data.frame(days = days, ratio = rep_len(ratio, n),
                    credit = k$credit)
  if (!is.null(sentence)) {
    out$sentence <- rep_len(sentence, n)
    out$remain <- k$remain
  }
  out
}

#' One value, or one per value of `days`.
#' @noRd
.pscone <- function(x, n, what, f) {
  if (length(x) != 1L && length(x) != n) {
    .ckstop(f, "`%s` must have one value or one per value of `days`", what)
  }
  invisible(x)
}
