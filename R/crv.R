#' Cramer's V of a two-way table
#'
#' The strength of association in a contingency table as one number: 0 when
#' the rows and columns are independent in the sample, 1 when each row holds
#' a single column. It is the measure [ctabx()] reports beside its tests,
#' given here on its own for a table that is already counted.
#'
#' Cramer's V is \eqn{V = \sqrt{X^2 / (n (k - 1))}}{V = sqrt(X^2 / (n (k -
#' 1)))}, \eqn{X^2} Pearson's uncorrected statistic, \eqn{n} the total and
#' \eqn{k} the smaller dimension. Bergsma's correction, with
#' \eqn{\tilde\varphi^2 = \max(0, X^2/n - (r - 1)(c - 1)/(n - 1))}{phi2 =
#' max(0, X^2/n - (r - 1)(c - 1)/(n - 1))}, \eqn{\tilde r = r - (r -
#' 1)^2/(n - 1)}{rt = r - (r - 1)^2/(n - 1)} and \eqn{\tilde c}{ct} the
#' same for columns, is \eqn{\sqrt{\tilde\varphi^2 / (\min(\tilde r,
#' \tilde c) - 1)}}{sqrt(phi2 / (min(rt, ct) - 1))}. In a small table V
#' is biased
#' upward (it cannot be negative, so sampling noise alone gives a positive
#' value); with `biascor = TRUE`, the default, `v` is Bergsma's
#' bias-corrected form, and `vraw` holds the uncorrected one. The interval
#' `lo` to `hi` inverts the noncentral chi-square distribution and belongs
#' to the uncorrected V. Rows and columns with no counts are dropped
#' first, as an unused factor level carries no information.
#'
#' The p-value is that of the chi-square approximation, which rests on the
#' expected counts: `minexp` is the smallest of them, and below about 5
#' the exact test of [ctabx()] (`exact = TRUE`) is the one to report.
#'
#' @section Setting and notation:
#' An \eqn{r \times c}{r x c} table of counts \eqn{n_{jk}}{n_jk} (after
#' empty rows and columns are dropped), \eqn{n}{n} the total,
#' \eqn{e_{jk}}{e_jk} the expected counts under independence, \eqn{X^2 =
#' \sum (n_{jk} - e_{jk})^2 / e_{jk}}{X2 = sum (n_jk - e_jk)^2 / e_jk} on
#' \eqn{\nu = (r - 1)(c - 1)}{nu = (r - 1)(c - 1)} degrees of freedom,
#' \eqn{k = \min(r, c)}{k = min(r, c)}, \eqn{\gamma}{gamma} = `level`.
#'
#' @section Interval and test:
#' `p` is \eqn{P(\chi^2_\nu \ge X^2)}{P(chi2_nu >= X2)}. With
#' \eqn{\lambda_L}{lambda_L} and \eqn{\lambda_U}{lambda_U} the
#' noncentralities at which the noncentral chi-square distribution
#' function at \eqn{X^2}{X2} equals \eqn{(1 + \gamma) / 2}{(1 + gamma) /
#' 2} and \eqn{(1 - \gamma) / 2}{(1 - gamma) / 2} (each 0 when the
#' central distribution already lies at or below that value),
#' \deqn{lo = \min\Big(1, \sqrt{\frac{\lambda_L}{n (k - 1)}}\Big), \qquad
#' hi = \min\Big(1, \sqrt{\frac{\lambda_U}{n (k - 1)}}\Big).}{lo =
#' min(1, sqrt(lambda_L / (n (k - 1)))), hi = min(1, sqrt(lambda_U / (n (k
#' - 1)))).}
#' This maps the noncentrality alone to V; some texts add the degrees of
#' freedom, \eqn{\sqrt{(\lambda + \nu) / (n (k - 1))}}{sqrt((lambda + nu)
#' / (n (k - 1)))}, which gives a wider and higher interval.
#'
#' @section Algorithm:
#' The table's statistics by [ctabx()] (the uncorrected \eqn{X^2}{X2},
#' never Yates's), the two noncentralities by a root search of the
#' noncentral chi-square distribution function in its noncentrality, and
#' the closed forms above.
#'
#' @section Assumptions:
#' Independent observations, each in one cell, with a multinomial (or
#' product-multinomial) table; the chi-square approximations need
#' adequate expected counts (see `minexp`). V is symmetric in rows and
#' columns and has no operational meaning beyond 0 and 1; compare it only
#' between tables of the same dimensions.
#'
#' Errors: `tbl` not a numeric matrix or two-way table of finite,
#' non-negative counts; `biascor` not `TRUE` or `FALSE`; a `level` outside
#' (0, 1).
#'
#' @param tbl A two-way table of counts: a numeric matrix or a 2-d table.
#' @param biascor `TRUE` (the default) for Bergsma's bias-corrected V in
#'   `v`; `FALSE` for the uncorrected one.
#' @inheritParams ctabx
#' @return A named numeric vector of class `cramerv`: `v`, `vraw`, `lo`,
#'   `hi`, `chisq`, `df`, `p`, `n`, `minexp` (the smallest expected count)
#'   and `drop` (the empty rows and columns left out). In a table with
#'   fewer than two rows or columns that hold counts the statistics are
#'   `NA`. The attributes `biascor` and `level` record the arguments.
#' @references
#'   Cramer, H. (1946). *Mathematical Methods of Statistics*. Princeton
#'   University Press.
#'
#'   Bergsma, W. (2013). A bias-correction for Cramer's V and Tschuprow's T.
#'   *Journal of the Korean Statistical Society*, 42(3), 323-328.
#'   \doi{10.1016/j.jkss.2012.10.002}
#' @seealso [ctabx()] for the table from records, the tests and the exact
#'   test; [exptrnd()] for the Cochran-Armitage test of a trend in
#'   proportions when the columns are ordered.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # use of force by weapon, counted
#' tab <- matrix(c(30, 6, 2, 9, 14, 3, 1, 4, 11), 3,
#'               dimnames = list(c("none", "knife", "gun"),
#'                               c("hands", "CEW", "firearm")))
#' cramerv(tab)
#' cramerv(tab, biascor = FALSE)[["v"]]
#' # independence: the corrected V is 0
#' cramerv(matrix(c(10, 20, 10, 20), 2))[["v"]]
#' try(cramerv(1:4))
#' @export
cramerv <- function(tbl, biascor = TRUE, level = 0.95) {
  fn <- "cramerv"
  biascor <- .ckflag(biascor, "biascor", fn)
  .crvtbl(tbl, fn)
  x <- .clas(fn, ctabx(tbl, level = level))
  s <- x[["stat"]]
  e <- x[["expd"]]
  out <- c(
    v = if (biascor) s[["vbc"]] else s[["v"]],
    vraw = s[["v"]],
    lo = s[["vlo"]],
    hi = s[["vhi"]],
    chisq = s[["chisq"]],
    df = s[["df"]],
    p = s[["p"]],
    n = s[["n"]],
    minexp = min(e),
    drop = x[["drop"]]
  )
  structure(
    out,
    biascor = biascor,
    level = level,
    class = c("cramerv", "numeric")
  )
}

#' @export
print.cramerv <- function(x, ...) {
  v <- unclass(x)
  cat(
    "cramerv: V = ",
    format(v[["v"]]),
    if (attr(x, "biascor")) {
      " (bias-corrected; uncorrected "
    } else {
      " (uncorrected; "
    },
    if (attr(x, "biascor")) format(v[["vraw"]]),
    if (attr(x, "biascor")) ", " else "",
    format(100 * attr(x, "level")),
    "% interval ",
    format(v[["lo"]]),
    " to ",
    format(v[["hi"]]),
    ")\nchi-square ",
    format(v[["chisq"]]),
    " on ",
    format(v[["df"]]),
    " df, p = ",
    format(v[["p"]]),
    ", n = ",
    format(v[["n"]]),
    "\n",
    sep = ""
  )
  if (!is.na(v[["minexp"]]) && v[["minexp"]] < 5) {
    cat(
      "smallest expected count ",
      format(v[["minexp"]]),
      ": report the exact test, ctabx(exact = TRUE)\n",
      sep = ""
    )
  }
  if (v[["drop"]] > 0) {
    cat(format(v[["drop"]]), "empty rows or columns left out\n")
  }
  invisible(x)
}

#' The checks of cramerv()'s table, made here: ctabx() would name it `row`.
#' @noRd
.crvtbl <- function(tbl, fn) {
  if (
    !(is.matrix(tbl) || inherits(tbl, "table")) ||
      !is.numeric(tbl) ||
      length(dim(tbl)) != 2L
  ) {
    .ckstop(
      fn,
      paste(
        "`tbl` must be a two-way table of counts",
        "(a numeric matrix or a 2-d table)"
      )
    )
  }
  if (!all(is.finite(tbl)) || any(tbl < 0)) {
    .ckstop(fn, "`tbl` must hold counts: finite numbers from 0")
  }
  # an expected count is a row total times a column total over n: with n^2
  # finite no product overflows, else V would be 0 and its interval 1 to 1
  if (!is.finite(sum(tbl)^2)) {
    .ckstop(fn, "`tbl` holds counts too large: their total squared overflows")
  }
}
