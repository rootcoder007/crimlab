#' Which labelling reproduces a reported contrast?
#'
#' A reported odds ratio, risk ratio or risk difference depends on which
#' group is the reference, which outcome is the event and which margin of
#' the table holds the groups. `relchk()` recomputes the contrast from the
#' table under every such reading and says which ones reproduce the
#' reported value: the labelling the report states, another one, or none.
#' Use it to check a figure in a report, a paper or a briefing note against
#' the table it came from. A value that no reading reproduces is a reason
#' to ask the author, not proof of an error: the table may be a different
#' one, or the figure adjusted.
#'
#' A reading compares group `group` with group `ref` for outcome `event`,
#' the other outcomes pooled as non-events. With \eqn{a} and \eqn{b} the
#' events and non-events of `group`, and \eqn{c} and \eqn{d} those of
#' `ref`, the three contrasts are
#' \deqn{\mathrm{OR} = \frac{a d}{b c}, \qquad
#'   \mathrm{RR} = \frac{a / (a + b)}{c / (c + d)}, \qquad
#'   \mathrm{RD} = \frac{a}{a + b} - \frac{c}{c + d}.}{OR = a d / (b c),
#'   RR = (a / (a + b)) / (c / (c + d)), RD = a / (a + b) - c / (c + d).}
#' The odds ratio and the risk ratio are above 1 when the event is more
#' common in `group` than in `ref`; the risk difference is then above 0
#' and is on the scale of a proportion. Every ordered pair of
#' groups and every outcome is read, with the groups in the rows and, the
#' table transposed, in the columns, and all three kinds of contrast: an
#' \eqn{r \times c}{r x c} table gives \eqn{3 r c (r + c - 2)} readings.
#'
#' A reading matches when \eqn{|y - v| \le t + 4 \epsilon m}{|y - v| <=
#' t + 4 eps m}, with \eqn{y} the reading, \eqn{v} the reported `value`,
#' \eqn{m = \max(|y|, |v|)}{m = max(|y|, |v|)}, \eqn{t} the tolerance
#' (half a unit of the last decimal, \eqn{0.5 \times 10^{-k}}{0.5 * 10^-k}
#' for \eqn{k} = `digits`, or `tol`) and \eqn{\epsilon}{epsilon} the machine
#' epsilon.
#'
#' Notation: an \eqn{r \times c}{r x c} table of counts \eqn{n_{jk}}{n_jk};
#' for a reading, \eqn{a = n_{gE}}{a = n_gE}, \eqn{b = \sum_{k \ne E}
#' n_{gk}}{b = sum_(k != E) n_gk}, and \eqn{c}, \eqn{d} likewise for the
#' reference row (the transposed table for the column readings).
#' Algorithm: every reading enumerated, closed forms, \eqn{O(r c (r +
#' c))}{O(r c (r + c))}. Assumptions: the reported figure is an
#' unadjusted contrast of this very table; nothing is estimated and no
#' sampling error is involved.
#'
#' No correction is made for zero cells: a reading whose denominator is 0
#' is `Inf` (a positive numerator) or `NaN` (0 over 0) and matches nothing.
#' Counts need not be whole numbers (weighted totals are read as they are).
#'
#' For a 2 x 2 table the odds ratio inverts when the reference group or the
#' event changes and is unchanged when both change or the table is
#' transposed; the risk ratio inverts with the reference group, and the
#' risk difference changes sign with either; `proof("relchk")` names the
#' Lean theorems.
#'
#' Errors: `x` not a table of counts in one of the forms below, smaller
#' than 2 x 2, with a missing, infinite or negative count, a row or a
#' column all 0, or a label missing or given twice; `value` not one finite
#' number; `type` not one of `"or"`, `"rr"`, `"rd"`; both `digits` and
#' `tol` given; `digits` not a whole number from 0 to 15; `tol` negative;
#' `group`, `ref` or `event` naming no row or column; `group` and `ref` the
#' same row.
#'
#' @param x The table of counts, groups in rows and outcomes in columns: a
#'   matrix, a 2-d table, a data frame of numeric columns, or a list of
#'   numeric vectors of one length (the columns). At least 2 x 2; counts
#'   finite and at least 0 with no NA, no row or column all 0, and no label
#'   missing or given twice. Rows and columns without names are labelled
#'   "1", "2", ... .
#' @param value The reported value: one finite number.
#' @param type The kind of contrast the report claims: `"or"` (odds ratio),
#'   `"rr"` (risk ratio) or `"rd"` (risk difference). Default `"or"`.
#' @param group,ref,event The labelling the report claims, each `NULL` (not
#'   stated) or a label (matched exactly, case included; a factor by its
#'   label) or a position: `group` and `ref` name rows of `x`, `event` a column.
#' @param digits The decimals `value` was rounded to: a reading matches
#'   when it lies within half a unit of the last decimal, at either end, so
#'   that both rounding conventions at the half are accepted. By default
#'   the fewest decimals that print `value` exactly (give `digits = 2` for
#'   a value reported as 2.30). Give `digits` or `tol`, not both.
#' @param tol Instead of `digits`, the largest difference allowed: one
#'   number from 0. Either way, a reading also matches when it differs only
#'   in the last few bits.
#' @return An object of class `relchk`, a list: `verdict` (`"holds"`: a
#'   reading the claim allows matches; `"other"`: only readings it does not
#'   allow match; `"none"`), `ok` (`TRUE` when the claim holds), `value`,
#'   `tol` (the difference allowed), `digits` (`NA` when `tol` was given or
#'   no decimals print `value` exactly; then `tol` is 0), `type`, `claim`
#'   (the stated `group`, `ref` and `event`, `NA` where not stated) and
#'   `reads`, a data frame with one row per reading: `grp` (`"rows"` or
#'   `"cols"`: the margin holding the groups), `type`, `group`, `ref`,
#'   `event`, `value`, `match` and `claim` (`TRUE` for the readings the
#'   claim allows: groups in rows, the kind `type`, and the stated labels).
#' @references
#'   Agresti, A. (2013). *Categorical Data Analysis* (3rd ed.). Wiley.
#'   Sections 2.2 and 2.3, the difference of proportions, the relative
#'   risk and the odds ratio.
#'
#'   Sinclair, J. C. and Bracken, M. B. (1994). Clinically useful measures
#'   of effect in binary analyses of randomized trials. *Journal of
#'   Clinical Epidemiology*, 47(8), 881-889.
#'   \doi{10.1016/0895-4356(94)90191-0}
#'
#'   Altman, D. G., Deeks, J. J. and Sackett, D. L. (1998). Odds ratios
#'   should be avoided when events are common. *BMJ*, 317(7168), 1318.
#'   \doi{10.1136/bmj.317.7168.1318}
#' @seealso [catchk()] for a reported category table; [proof()] for the
#'   theorems.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' tab <- matrix(c(20, 10, 80, 90), 2,
#'               dimnames = list(c("A", "B"), c("yes", "no")))
#' # 2.25 is the odds ratio of A against B for "yes"
#' relchk(tab, 2.25, ref = "B", event = "yes")
#' # 0.44 is the same contrast read with the reference group swapped
#' relchk(tab, 0.44, ref = "B", event = "yes")
#' # a risk ratio reported as an odds ratio
#' relchk(tab, 2.0, type = "or", digits = 1)
#' @export
relchk <- function(x, value, type = "or", group = NULL, ref = NULL,
                   event = NULL, digits = NULL, tol = NULL) {
  .Call(C_clab_r_relchk, x, value, type, group, ref, event, digits, tol)
}

#' @srrstats {EA4.1} The print methods show reported values with
#'   format(), at full precision unless options(digits) says otherwise;
#'   the numbers in the result are unrounded.
#' @srrstats {EA5.2} print.relchk() and print.catchk() print the verdict
#'   and the readings or problems that explain it; the result holds all
#'   of it.
#' @export
print.relchk <- function(x, ...) {
  r <- x[["reads"]]
  cl <- x[["claim"]]
  st <- !is.na(cl)
  d <- x[["digits"]]
  cat("relchk: reported ", format(x[["value"]]), ", ",
      if (is.na(d)) {
        paste("within", format(x[["tol"]]))
      } else {
        paste("to", d, if (d == 1L) "decimal" else "decimals")
      }, "\n", sep = "")
  cat("claim: ", x[["type"]],
      if (any(st)) paste0(", ", names(cl)[st], " ", cl[st], collapse = ""),
      "\n", sep = "")
  cat("verdict: ",
      switch(x[["verdict"]],
             holds = "the claim holds",
             other = "only readings the claim does not allow match",
             none = "no reading matches"), "\n", sep = "")
  m <- r[r[["match"]], c("grp", "type", "group", "ref", "event", "value",
                         "claim")]
  if (nrow(m) > 0L) print(m, row.names = FALSE)
  nu <- sum(!is.finite(r[["value"]]))
  if (nu > 0L) {
    cat(nu, " of ", nrow(r), " readings undefined: a zero denominator\n",
        sep = "")
  }
  invisible(x)
}
