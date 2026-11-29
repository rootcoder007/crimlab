#' Banded categories: bounds, values and what the open band costs
#'
#' Justice statistics are often published in bands ("1-5 days", "16 to
#' 30", "Over 60", "Less than 1 year"). `bandx()` reads each label into a
#' lower and an upper end, places a value in each band (the midpoint, an
#' end, or the geometric mean), expands a banded frequency table into one
#' value per unit, and shows how much a statistic of those values depends
#' on the cap assumed for an open top band.
#'
#' A label is a range (`"5-10"`, `"5 to 10"`, `"5 through 10"`; any dash),
#' a single number, or a number with a word that opens it: `"60+"`, `"60
#' and over"`, `"60 or more"` (from 60), `"over 60"`, `"more than 60"`
#' (from 61 for whole numbers, `intsca`), `"10 or less"` (to 10), `"under
#' 10"`, `"less than 10"`, `"<10"` (to 9 for whole numbers). Thousands
#' separators are dropped. A unit word after a range, a single number or a
#' `+` is ignored (`"1 day"`, `"3 to 5 days"`, `"6+ days"`). With
#' `clsup = FALSE` a `"60+"` band starts at 61.
#' An open top band ends at `cap`, or at `fac` times its start; an open
#' bottom band starts at `floor`, or at 0 (at its end, when the end is
#' below 0).
#'
#' With \eqn{a} and \eqn{b} the lower and upper ends used for a band
#' (for an open top band \eqn{b = } `cap`, or \eqn{b = f a} with \eqn{f}
#' = `fac`), the value placed in it is \eqn{(a + b) / 2} for
#' `"midpoint"`, \eqn{a} for `"lower"`, \eqn{b} for `"upper"` and
#' \eqn{\sqrt{a b}}{sqrt(a b)} for `"geometric"` (the midpoint where
#' \eqn{a \le 0}{a <= 0}). With `cnts` = \eqn{n_j}, band \eqn{j}'s value
#' is repeated \eqn{n_j} times (rounded to a whole number). With `stat`,
#' the statistic \eqn{T} of the expanded values is recomputed at each cap
#' \eqn{c} in `caps`; `span` is \eqn{\max_c T(c) - \min_c T(c)}{max T(c)
#' - min T(c)} and `relspan` is `span` over the median of \eqn{|T(c)|}.
#' A large `relspan` means the published table cannot settle the
#' statistic: the answer is mostly the cap that was assumed.
#'
#' A value placed in a band is an assumption about where the units sit,
#' not a measurement. Grouped data and the estimators built on them are
#' reviewed in Heitjan (1989).
#'
#' Errors: `x` not text or a factor, or empty; `clsup` or `intsca` not
#' `TRUE` or `FALSE`; `rule` not one of the four; `fac` not above 0; a
#' `cap` below the start of the open top band, or a `floor` above the end
#' of the open bottom band; `cnts` not finite numbers from 0, one per
#' band; with counts, a band that cannot be read and `drop = FALSE`;
#' `stat` not a function, given without `cnts` or without an open top
#' band, or not giving one number; `caps` not numbers.
#'
#' @section Setting and notation:
#' Bands \eqn{j = 1, \dots, J}{j = 1, ..., J} (the labels of `x`), read as
#' \eqn{[a_j, b_j]}{[a_j, b_j]}; \eqn{v_j}{v_j} the value placed in band
#' \eqn{j}{j} by `rule`; \eqn{n_j}{n_j} its count (`cnts`); the expanded
#' values are \eqn{v_j}{v_j} repeated \eqn{\mathrm{round}(n_j)}{round(n_j)}
#' times, \eqn{N = \sum_j \mathrm{round}(n_j)}{N = sum_j round(n_j)} in
#' all; \eqn{T}{T} the statistic `stat` and \eqn{c}{c} the caps.
#'
#' @section Algorithm:
#' Each label is parsed by patterns (range, single number, open words),
#' thousands separators removed; the ends are fixed for open bands as
#' above; \eqn{v_j}{v_j} computed; with `cnts` the values are expanded;
#' with `stat` the whole call is repeated at each cap of `caps` (only the
#' open top band's end changes) and \eqn{T(c)}{T(c)} evaluated on each
#' expansion. \eqn{O(J + N)}{O(J + N)} per cap.
#'
#' @param x The band labels: text or a factor.
#' @param cnts `NULL`, or the number of units in each band: numbers from 0
#'   (rounded to whole numbers when the values are expanded).
#' @param rule Where in a band its value sits: `"midpoint"`, `"lower"`,
#'   `"upper"` or `"geometric"` (the midpoint where the lower end is 0).
#' @param cap `NULL`, or the end assumed for an open top band.
#' @param fac Without `cap`, the open top band ends at `fac` times its
#'   start: one positive number.
#' @param floor `NULL`, or the start assumed for an open bottom band.
#' @param clsup `TRUE` when `"60+"` includes 60.
#' @param intsca `TRUE` when the bands hold whole numbers, so that `"over
#'   60"` starts at 61 and `"under 10"` ends at 9.
#' @param caps `NULL`, or the caps at which to recompute `stat` (by
#'   default 12 caps from 1.05 to 20 times the open band's start).
#' @param stat `NULL`, or a function of the expanded values giving one
#'   number (with `cnts`, and an open top band).
#' @param drop `TRUE` to leave out the units of bands that cannot be read;
#'   otherwise they are an error.
#' @return An object of class `bandx`, a list: `bands`, a data frame
#'   (`label`, `lower`, `upper`, `openlo`, `openup`, `value`, `lo`, `hi` the
#'   ends used); `vals`, the expanded values (with `cnts`); `sens` (with
#'   `stat`): a data frame of `cap` and `value`, and `span` and `relspan`
#'   (the span over the caps, absolute and over the median absolute value).
#'   A band that cannot be read has `NA` ends and value.
#' @references
#'   Heitjan, D. F. (1989). Inference from grouped continuous data: a
#'   review. *Statistical Science*, 4(2), 164-179.
#'   \doi{10.1214/ss/1177012601}
#' @seealso [pbbnd()] for the bounds of rounded and suppressed cells.
#' @examples
#' b <- c("1-5", "6-15", "16-30", "31-60", "Over 60")
#' n <- c(40, 25, 15, 12, 8)
#' r <- bandx(b, n, stat = mean)
#' r$bands
#' r$sens
#' @export
bandx <- function(
  x,
  cnts = NULL,
  rule = "midpoint",
  cap = NULL,
  fac = 2,
  floor = NULL,
  clsup = TRUE,
  intsca = TRUE,
  caps = NULL,
  stat = NULL,
  drop = FALSE
) {
  b <- .bands(x, clsup, intsca)
  v <- .Call(
    C_clab_r_bandx,
    b$lower,
    b$upper,
    b$openlo,
    b$openup,
    rule,
    cap,
    fac,
    floor
  )
  out <- list(
    bands = cbind(b, v),
    vals = NULL,
    sens = NULL,
    span = NULL,
    relspan = NULL
  )
  if (!is.null(cnts)) {
    out$vals <- .bvals(b, v$value, cnts, drop)
  }
  if (!is.null(stat)) {
    run <- function(cp) {
      bandx(x, cnts, rule, cp, fac, floor, clsup, intsca, drop = drop)$vals
    }
    out[c("sens", "span", "relspan")] <- .bsens(b, cnts, caps, stat, run)
  }
  structure(out, class = "bandx")
}

#' Bounds implied by rounding and suppression in a published table
#'
#' A published count stands for every true count that could have produced
#' it. Rounded to the nearest multiple of `rnd`, a true count lies within
#' `rnd / 2` of it (randomly rounded, within `rnd - 1`); suppressed below a
#' limit `k` (a cell written `"<k"`, or a marker such as `"x"` with
#' `suplim = k`), it lies from 0 to `k - 1`. Given the cells of an earlier
#' period, `chg` holds every change the two columns allow, and an
#' interval that spans 0 cannot tell a rise from a fall. See
#' `proof("pbbnd")`.
#'
#' For a published count \eqn{x} rounded to base \eqn{r} = `rnd`, the
#' true count lies in \eqn{[\max(0, x - r/2), x + r/2]}{[max(0, x - r/2),
#' x + r/2]} for `"nearest"` and in \eqn{[\max(0, x - (r - 1)), x + (r -
#' 1)]}{[max(0, x - (r - 1)), x + (r - 1)]} for `"random"`. A cell
#' suppressed below \eqn{k} lies in \eqn{[0, k - 1]}. With the bounds
#' \eqn{[L_1, U_1]} now and \eqn{[L_0, U_0]} before, the change lies in
#' \eqn{[L_1 - U_0, U_1 - L_0]} and the percent change in
#' \eqn{[100 (L_1 / U_0 - 1), 100 (U_1 / L_0 - 1)]}{[100 (L1 / U0 - 1),
#' 100 (U1 / L0 - 1)]} (`NA` where the divisor is 0). With a population
#' \eqn{P}, a rate's bounds are \eqn{\mathrm{per} \cdot L / P}{per L / P}
#' and \eqn{\mathrm{per} \cdot U / P}{per U / P}. These are the bounds of
#' every count the table allows, not a confidence interval: no
#' probability is attached to the values inside.
#'
#' Errors: `x` or `prev` not numbers or text cells, a number below 0 or
#' not finite, or a text cell that is neither a number nor a suppression
#' mark; `prev` not one cell per cell of `x`; `rnd` not above 0; `kind`
#' not one of the two; a suppressed cell with neither a `"<k"` limit nor
#' `suplim`; `pop` or `prepop` not above 0, or not one number or one per
#' cell; `per` not above 0.
#'
#' @section Setting and notation:
#' Cells \eqn{j}{j}: \eqn{x_j}{x_j} the published value, \eqn{r}{r} the
#' rounding base, \eqn{k}{k} the suppression limit; \eqn{[L_j,
#' U_j]}{[L_j, U_j]} the bounds of the true count now and \eqn{[L_{0j},
#' U_{0j}]}{[L0_j, U0_j]} before; \eqn{P, P_0}{P, P0} the populations and
#' `per` the rate base.
#'
#' @section Algorithm:
#' Each cell is classified (a number; a `"<k"` cell; a marker with
#' `suplim`), its bounds set by the formulas above (an unrounded number
#' without `rnd` is its own bound), and the change and rate bounds formed
#' by interval arithmetic. No search or iteration: the bounds are exact
#' for the stated rounding and suppression rules.
#'
#' @section Assumptions:
#' The rounding rule and base and the suppression limit are those the
#' publisher used; a table with secondary suppression or with controlled
#' rounding that keeps totals additive has other (narrower, linked)
#' bounds, which are not computed. Each cell's bounds are taken alone:
#' published totals that would narrow them are not used.
#'
#' @param x The published cells: numbers from 0, or text holding numbers
#'   (with thousands separators), `"<k"` and suppression markers.
#' @param rnd `NULL`, or the rounding base: one number above 0.
#' @param kind `"nearest"` or `"random"` rounding.
#' @param suplim `NULL`, or the suppression limit of the cells marked as
#'   suppressed without one.
#' @param supmar The text markers of a suppressed cell.
#' @param prev `NULL`, or the cells of an earlier period, in the form of
#'   `x`.
#' @param pop,prepop `NULL`, or the populations now and before: one number
#'   or one per cell, above 0.
#' @inheritParams crsev
#' @return An object of class `pbbnd`, a list: `bnd`, a data frame (`value`
#'   the number read, `lower`, `upper`, `status` one of `"exact"`,
#'   `"rounded"`, `"suppressed"` and `"missing"`), and `chg`, with `prev`, a
#'   data frame (`chglo`, `chgup` the change's bounds, `pctlo`, `pctup` the
#'   percent change's, and with populations `ratelo`, `rateup`,
#'   `preratelo`, `prerateup`).
#' @seealso [yoypx()] for the change of a published series with exact
#'   intervals, and [bandx()] for banded categories.
#' @examples
#' pbbnd(c("1,240", "35", "<5", "x"), rnd = 5, suplim = 10)
#' pbbnd(c(120, 15), rnd = 5, prev = c(100, 20), pop = 5e4)
#' @export
pbbnd <- function(
  x,
  rnd = NULL,
  kind = "nearest",
  suplim = NULL,
  supmar = c("x", "X", "s", "..", "F", "suppressed", "n/a"),
  prev = NULL,
  pop = NULL,
  prepop = NULL,
  per = 1000
) {
  a <- .cells(x, supmar, "x")
  p <- if (is.null(prev)) NULL else .cells(prev, supmar, "prev")
  r <- .Call(
    C_clab_r_pbbnd,
    a$value,
    a$st,
    a$lim,
    rnd,
    kind,
    suplim,
    p$value,
    p$st,
    p$lim,
    pop,
    prepop,
    per
  )
  structure(r, class = "pbbnd")
}

#' Year-over-year change in a published series
#'
#' The change of each period against the period `lag` before it, within
#' groups (an agency, a region): the difference, the percent change (or,
#' for percentages, the change in points), and for counts the exact
#' interval of the percent change, from the conditional binomial of the
#' count now among both, the exact two-sided p-value of no change (as
#' [stats::binom.test()]), and the p-values adjusted for the number of
#' comparisons (as [stats::p.adjust()]). With `rnd`, the counts are taken
#' as rounded, and the envelope of the change they allow is added, with a
#' percent interval that covers both.
#'
#' Rows that share a group and a period are summed (counts) or averaged.
#' A flag marks a change with no earlier period, an earlier period of 0,
#' or one below `minbase`.
#'
#' With \eqn{x_1} the value now and \eqn{x_0} the value `lag` periods
#' before in the same group, `change` is \eqn{x_1 - x_0} and `pctchg` is
#' \eqn{100 (x_1 - x_0) / x_0}. For counts, the two are taken as Poisson
#' with means \eqn{\lambda_1}{lambda_1} and \eqn{\lambda_0}{lambda_0}; given
#' their sum,
#' \eqn{x_1} is binomial with \eqn{\pi = \lambda_1 / (\lambda_1 +
#' \lambda_0)}{pi = lambda_1 / (lambda_1 + lambda_0)} (Przyborowski and
#' Wilenski 1940). The Clopper and Pearson (1934) limits of \eqn{\pi}{pi} at
#' level \eqn{1 - \alpha}{1 - alpha},
#' \deqn{\pi_L = B(\alpha/2; x_1, x_0 + 1), \quad
#'   \pi_U = B(1 - \alpha/2; x_1 + 1, x_0),}{pi_L = B(alpha/2; x_1, x_0 + 1),
#'   pi_U = B(1 - alpha/2; x_1 + 1, x_0),}
#' with \eqn{B(q; a, b)} the \eqn{q} quantile of the beta distribution
#' (\eqn{\pi_L = 0}{pi_L = 0} when \eqn{x_1 = 0}, \eqn{\pi_U = 1}{pi_U = 1} when
#' \eqn{x_0 = 0}), give `pctlo` and `pctup` as
#' \eqn{100 (\pi / (1 - \pi) - 1)}{100 (pi / (1 - pi) - 1)}, an upper end
#' of `Inf` when \eqn{\pi_U = 1}{pi_U = 1}. `p` is the exact two-sided binomial
#' p-value of \eqn{\pi = 1/2}{pi = 1/2} (no change), as [stats::binom.test()].
#' The
#' interval and the test assume the two periods have the same exposure
#' (population, length): for a change in rate, compare rates, not counts.
#' `padj` adjusts the p-values of all the changes together, by `adj`
#' (Benjamini and Hochberg 1995 for the default `"BH"`). With `rnd`,
#' `envlo` to `envpup` are the bounds of [pbbnd()] on the change, and
#' `cpctlo`, `cpctup` the wider of the exact interval and that envelope.
#'
#' A significant change says the count moved by more than chance alone
#' would make likely; it does not say why. A flagged row (a small or zero
#' base) gives a percent change that is unstable or undefined.
#'
#' Errors: `x` not numbers (counts from 0 for `"count"`); `prd` not one
#' number per row; `by` not one label per row; `lag` not above 0;
#' `minbase` below 0; `level` or `alpha` not between 0 and 1; `units`,
#' `kind` or `adj` not one of theirs; `rnd` not above 0, or given with
#' `units` other than `"count"`; a period and the one before adding up to
#' more than \eqn{2^{53}}{2^53}.
#'
#' @section Setting and notation:
#' Groups \eqn{g}{g} (`by`), periods \eqn{t}{t} (`prd`), the value
#' \eqn{x_{gt}}{x_gt} (summed for counts, averaged otherwise over rows of
#' the same group and period), \eqn{x_1 = x_{gt}}{x_1 = x_gt} and \eqn{x_0
#' = x_{g,t - \ell}}{x_0 = x_g,t-lag} with \eqn{\ell}{lag} = `lag`;
#' \eqn{\alpha = 1 -}{alpha = 1 -} `level` for the interval and `alpha`
#' for `signif`.
#'
#' @section Algorithm:
#' Rows are aggregated by group and period, each period matched to the one
#' exactly `lag` before in its group (none: the row is flagged), the
#' change and percent change computed, and for counts the Clopper-Pearson
#' limits by beta quantiles and the two-sided binomial p-value (the sum of
#' the probabilities of the outcomes no more likely than the observed one,
#' as `binom.test()`), then `p.adjust()` over all rows with a p-value.
#' Closed forms; \eqn{O(n \log n)}{O(n log n)} for the grouping.
#'
#' @param x The values: counts from 0, or numbers (`units` other than
#'   `"count"`).
#' @param prd The period of each row: numbers (a year, a month index); the
#'   earlier period is `prd - lag`.
#' @param by `NULL`, or the group of each row: labels.
#' @param lag How many periods back: one positive number.
#' @param units `"count"`, `"continuous"` or `"percent"`.
#' @param minbase Changes from an earlier value below this are flagged: one
#'   number from 0.
#' @inheritParams dktflw
#' @param rnd `NULL`, or the rounding base of the counts.
#' @inheritParams jmono
#' @inheritParams pbbnd
#' @param alpha The level at which `signif` marks an adjusted p-value.
#' @return A data frame of class `yoypx` with one row per group and period
#'   (in that order): `group` (with `by`), `prd`, `value`, `prev`,
#'   `change`, `pctchg` (`ppchg` for percentages), `flag`; for counts also
#'   `pctlo`, `pctup`, `p`, `padj`, `signif`, and with `rnd` `envlo`,
#'   `envup`, `envplo`, `envpup` (the envelope of the change and of the
#'   percent change) and `cpctlo`, `cpctup` (the percent change interval
#'   that covers both). `pctchg`, `pctlo` and `pctup` are in percent;
#'   `flag` is `NA` where nothing is flagged.
#' @references
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Przyborowski, J. and Wilenski, H. (1940). Homogeneity of results in
#'   testing samples from Poisson series. *Biometrika*, 31(3-4), 313-323.
#'   \doi{10.1093/biomet/31.3-4.313}
#'
#'   Benjamini, Y. and Hochberg, Y. (1995). Controlling the false
#'   discovery rate: a practical and powerful approach to multiple
#'   testing. *Journal of the Royal Statistical Society: Series B
#'   (Methodological)*, 57(1), 289-300.
#'   \doi{10.1111/j.2517-6161.1995.tb02031.x}
#' @seealso [pbbnd()] for the bounds of rounded cells, [stats::binom.test()]
#'   and [stats::p.adjust()].
#' @examples
#' d <- data.frame(year = rep(2019:2023, 2),
#'                 svc = rep(c("A", "B"), each = 5),
#'                 n = c(120, 131, 98, 105, 140, 30, 28, 41, 25, 33))
#' yoypx(d$n, d$year, d$svc, rnd = 5)
#' @export
yoypx <- function(
  x,
  prd,
  by = NULL,
  lag = 1,
  units = "count",
  minbase = 0,
  level = 0.95,
  rnd = NULL,
  kind = "nearest",
  adj = "BH",
  alpha = 0.05
) {
  r <- .Call(
    C_clab_r_yoypx,
    x,
    prd,
    by,
    lag,
    units,
    minbase,
    level,
    rnd,
    kind,
    adj,
    alpha
  )
  structure(r, class = c("yoypx", "data.frame"))
}

#' @export
print.bandx <- function(x, ...) {
  cat("bandx:", nrow(x[["bands"]]), "bands\n")
  print(x[["bands"]], row.names = FALSE)
  if (!is.null(x[["sens"]])) {
    cat(sprintf(
      "over the caps tried the statistic spans %.4g (%.3g of it)\n",
      x[["span"]],
      x[["relspan"]]
    ))
    print(x[["sens"]], row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.pbbnd <- function(x, ...) {
  cat("pbbnd: what the published cells allow\n")
  print(x[["bnd"]], row.names = FALSE)
  if (!is.null(x[["chg"]])) {
    print(x[["chg"]], row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.yoypx <- function(x, ...) {
  cat("yoypx: change on the earlier period\n")
  print(as.data.frame(unclass(x)), row.names = FALSE)
  invisible(x)
}

#' The band labels read into ends: a data frame of label, lower, upper,
#' openlo and openup (NA ends where a label cannot be read).
#' @noRd
.bands <- function(x, clsup, intsca) {
  if (!(is.character(x) || is.factor(x)) || !length(x)) {
    stop("bandx: `x` must be band labels: text or a factor.", call. = FALSE)
  }
  .cktxt(if (is.factor(x)) levels(x) else x, "x", "bandx")
  for (a in list(list(clsup, "clsup"), list(intsca, "intsca"))) {
    if (!is.logical(a[[1L]]) || length(a[[1L]]) != 1L || is.na(a[[1L]])) {
      stop("bandx: `", a[[2L]], "` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  lab <- as.character(x)
  s <- tolower(trimws(lab))
  # the hyphens and dashes U+2010 to U+2015 and the minus sign U+2212
  dash <- intToUtf8(c(0x2010:0x2015, 0x2212), multiple = TRUE)
  s <- gsub(paste0("[", paste(dash, collapse = ""), "]"), "-", s)
  s <- gsub("\\s+", " ", s)
  s <- gsub("(?<=[0-9]),(?=[0-9]{3}(?![0-9]))", "", s, perl = TRUE)
  e <- vapply(s, .blab, numeric(4L), clsup, intsca, USE.NAMES = FALSE)
  data.frame(
    label = lab,
    lower = e[1L, ],
    upper = e[2L, ],
    openlo = e[3L, ] == 1,
    openup = e[4L, ] == 1
  )
}

#' One normalised label read: lower, upper, open below and open above (1
#' when open), NA ends where it cannot be read.
#' @noRd
.blab <- function(z, clsup, intsca) {
  r <- c(NA_real_, NA_real_, 0, 0)
  if (is.na(z) || !nzchar(z)) {
    return(r)
  }
  num <- "(-?[0-9]*\\.?[0-9]+)"
  m <- regmatches(
    z,
    regexec(
      paste0("^([a-z]+ )?", num, " ?(?:to|-|through) ?", num, "([^0-9]*)$"),
      z,
      perl = TRUE
    )
  )[[1L]]
  if (length(m) == 5L) {
    return(.brange(m, r))
  }
  z <- .bunit(z)
  k <- regmatches(z, gregexpr("-?[0-9]*\\.?[0-9]+", z))[[1L]]
  if (length(k) != 1L) {
    return(r)
  }
  v <- as.numeric(k)
  st <- if (intsca && !grepl("[0-9]\\.[0-9]", z)) 1 else 0
  if (grepl("(\\+\\s*$|and over|and above|or more|or over|plus\\s*$)", z)) {
    r[c(1L, 4L)] <- c(if (clsup) v else v + st, 1)
  } else if (grepl("(greater than|more than|over|above|\\bgt\\b)", z)) {
    r[c(1L, 4L)] <- c(v + st, 1)
  } else if (grepl("(or less|or fewer|and under|and below|or under)", z)) {
    r[c(2L, 3L)] <- c(v, 1)
  } else if (grepl("(less than|fewer than|under|below|^<|\\blt\\b)", z)) {
    r[c(2L, 3L)] <- c(v - st, 1)
  } else if (grepl("^-?[0-9]*\\.?[0-9]+$", z)) {
    r[1:2] <- v
  }
  r
}

#' A single value or an open band followed by a unit word ("1 day",
#' "2 days", "6+ days") without the word; words that open a band stay.
#' @noRd
.bunit <- function(z) {
  m <- regmatches(z, regexec("^(-?[0-9]*\\.?[0-9]+ ?\\+?) ?([a-z]+)$", z))[[1L]]
  kw <- c("plus", "over", "above", "under", "below", "less", "more",
          "fewer", "gt", "lt")
  if (length(m) == 3L && !m[3L] %in% kw) trimws(m[2L]) else z
}

#' A range label (the regexec match `m`) read into `r`: its two ends, unless
#' a word or a plus opens it or the ends are reversed.
#' @noRd
.brange <- function(m, r) {
  cue <- paste0(
    "\\b(over|above|more|plus|under|less|below|fewer|greater|",
    "than|gt|lt)\\b"
  )
  a <- as.numeric(m[3L])
  b <- as.numeric(m[4L])
  if (
    !grepl(cue, m[2L], perl = TRUE) &&
      !grepl(cue, m[5L], perl = TRUE) &&
      !grepl("+", m[5L], fixed = TRUE) &&
      a <= b
  ) {
    r[1:2] <- c(a, b)
  }
  r
}

#' The values expanded from the counts of the bands (`val` the band values).
#' @noRd
.bvals <- function(b, val, cnts, drop) {
  if (
    !is.numeric(cnts) ||
      length(cnts) != nrow(b) ||
      anyNA(cnts) ||
      !all(is.finite(cnts)) ||
      any(cnts < 0)
  ) {
    stop(
      "bandx: `cnts` must be numbers from 0 (finite), one per band, ",
      nrow(b),
      ".",
      call. = FALSE
    )
  }
  lost <- is.na(val) & cnts > 0
  if (any(lost) && !isTRUE(drop)) {
    stop(
      "bandx: these bands cannot be read: ",
      toString(b$label[lost]),
      " (drop = TRUE leaves out their units).",
      call. = FALSE
    )
  }
  keep <- !is.na(val)
  rep(val[keep], round(cnts[keep]))
}

#' `stat` over the caps of the open top band: a list of sens, span and
#' relspan; `run(cap)` gives the expanded values at one cap.
#' @noRd
.bsens <- function(b, cnts, caps, stat, run) {
  if (!is.function(stat)) {
    stop("bandx: `stat` must be a function of the values.", call. = FALSE)
  }
  if (is.null(cnts) || !any(b$openup)) {
    stop("bandx: `stat` needs `cnts` and an open top band.", call. = FALSE)
  }
  base <- min(b$lower[b$openup])
  if (is.null(caps)) {
    caps <- unique(round(
      base * exp(seq(log(1.05), log(20), length.out = 12L)),
      6L
    ))
  }
  if (!is.numeric(caps) || !length(caps) || anyNA(caps)) {
    stop("bandx: `caps` must be numbers.", call. = FALSE)
  }
  caps <- sort(unique(caps))
  s <- vapply(
    caps,
    function(cp) {
      r <- stat(run(cp))
      if (!is.numeric(r) || length(r) != 1L) {
        stop("bandx: `stat` must give one number.", call. = FALSE)
      }
      r
    },
    0
  )
  f <- s[is.finite(s)]
  span <- if (length(f)) max(f) - min(f) else NA_real_
  rel <- NA_real_
  if (length(f) && all(f != 0)) {
    rel <- span / stats::median(abs(f))
  }
  list(data.frame(cap = caps, value = s), span, rel)
}

#' Published cells read: the number (NA for none), the status (0 a number,
#' 1 suppressed, 2 missing) and a suppressed cell's "<k" limit.
#' @noRd
.cells <- function(x, supmar, nm) {
  if (!is.character(supmar)) {
    stop("pbbnd: `supmar` must be text markers.", call. = FALSE)
  }
  n <- length(x)
  if (!n || !(is.numeric(x) || is.character(x) || is.factor(x))) {
    stop("pbbnd: `", nm, "` must be numbers or text cells.", call. = FALSE)
  }
  .cktxt(if (is.factor(x)) levels(x) else x, nm, "pbbnd")
  lim <- rep(NA_real_, n)
  st <- rep(0L, n)
  if (is.numeric(x)) {
    v <- as.numeric(x)
    if (any(is.infinite(v))) {
      stop("pbbnd: `", nm, "` must be finite.", call. = FALSE)
    }
  } else {
    s <- trimws(as.character(x))
    lt <- !is.na(s) & grepl("^<\\s*[0-9]+$", s)
    lim[lt] <- as.numeric(sub("^<\\s*", "", s[lt]))
    st[lt | s %in% supmar] <- 1L
    v <- rep(NA_real_, n)
    ok <- st == 0L & !is.na(s) & nzchar(s)
    v[ok] <- suppressWarnings(as.numeric(gsub(",", "", s[ok], fixed = TRUE)))
    bad <- ok & is.na(v)
    if (any(bad)) {
      stop(
        "pbbnd: cannot read these cells as numbers or suppression marks: ",
        toString(unique(s[bad])),
        ".",
        call. = FALSE
      )
    }
  }
  st[st == 0L & is.na(v)] <- 2L
  list(value = v, st = st, lim = lim)
}
