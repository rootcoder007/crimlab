# Forensic accounting: scores of financial statements. The command line
# and the other languages compute the same in C++ (cli/jval.inc).

#' Altman Z-score of financial distress
#'
#' The Z-score is a weighted sum of five ratios of a firm's balance sheet
#' and income statement; a low score is the profile of the firms that went
#' bankrupt in Altman's samples. With total assets \eqn{TA}:
#' \eqn{X_1 = WC / TA} (working capital), \eqn{X_2 = RE / TA} (retained
#' earnings), \eqn{X_3 = EBIT / TA} (earnings before interest and taxes),
#' \eqn{X_4 = E / TL} (equity over total liabilities) and
#' \eqn{X_5 = S / TA} (sales).
#'
#' `"public"`, a listed manufacturer, with `eq` the market value of equity
#' (Altman 1968):
#' \deqn{Z = 1.2 X_1 + 1.4 X_2 + 3.3 X_3 + 0.6 X_4 + 1.0 X_5,}
#' distress below 1.81 and safe above 2.99. `"private"`, an unlisted
#' manufacturer, with `eq` the book value of equity:
#' \deqn{Z' = 0.717 X_1 + 0.847 X_2 + 3.107 X_3 + 0.420 X_4 + 0.998 X_5,}
#' distress below 1.23 and safe above 2.90. `"nonmfg"`, a firm that is not
#' a manufacturer, or one of an emerging market, with book equity and
#' without the sales ratio:
#' \deqn{Z'' = 6.56 X_1 + 3.26 X_2 + 6.72 X_3 + 1.05 X_4,}
#' distress below 1.10 and safe above 2.60. The three models, their
#' weights and their zones are set out in Altman et al. (2017). Between
#' the two cut-offs the score decides nothing: the "grey" zone. A score
#' equal to either cut-off is grey. The emerging-market score of Altman
#' (2005) adds a constant
#' 3.25 to \eqn{Z''} and has zones of its own; this function does not add
#' it.
#'
#' The score is a screen. It was fitted to firms of one country and
#' period, and a low score is a reason to read the accounts, not a finding
#' about them.
#'
#' Errors: an argument that is not numeric; arguments of different lengths
#' (a length of 1 is repeated); `sales` missing for a model that uses it;
#' `model` not one of the three.
#'
#' @section Setting and notation:
#' One row per firm-year; \eqn{WC}, \eqn{RE}, \eqn{EBIT}, \eqn{E}, \eqn{S},
#' \eqn{TA} and \eqn{TL} the arguments `wc`, `re`, `ebit`, `eq`, `sales`,
#' `ta` and `tl` of that row, in one currency; \eqn{X_1, \dots, X_5}{X_1,
#' ..., X_5} the ratios above. The weights are fixed constants, not
#' estimated here.
#'
#' @section Algorithm:
#' A closed form, row by row: the ratios, the weighted sum, then the zone
#' \eqn{1 + 1\{Z \ge c_1\} + 1\{Z > c_2\}}{1 + 1{Z >= c_1} + 1{Z > c_2}}
#' of distress, grey and safe, \eqn{c_1 < c_2} the two cut-offs of the
#' model. \eqn{TA \le 0}{TA <= 0} or \eqn{TL \le 0}{TL <= 0} gives `NA`.
#'
#' @section Assumptions:
#' The weights are those of linear discriminant functions fitted to
#' samples of bankrupt and surviving firms; using them elsewhere assumes
#' the firm resembles those samples (country, period, industry) and that
#' its accounts are stated on comparable principles.
#'
#' @param wc Working capital: current assets less current liabilities.
#' @param re Retained earnings.
#' @param ebit Earnings before interest and taxes.
#' @param eq Equity: its market value for `"public"`, its book value for
#'   the two other models.
#' @param ta Total assets.
#' @param tl Total liabilities.
#' @param sales Sales; not used, and `NULL` by default, for `"nonmfg"`.
#' @param model `"public"` (the default), `"private"` or `"nonmfg"`.
#' @return A data frame with a row per firm-year: `z`, the score, and
#'   `zone`: `"distress"`, `"grey"` or `"safe"`. `NA` where an input is
#'   missing or a denominator is not above 0.
#' @references
#'   Altman, E. I. (1968). Financial ratios, discriminant analysis and the
#'   prediction of corporate bankruptcy. *The Journal of Finance*, 23(4),
#'   589-609. \doi{10.1111/j.1540-6261.1968.tb00843.x}
#'
#'   Altman, E. I., Iwanicz-Drozdowska, M., Laitinen, E. K. and Suvas, A.
#'   (2017). Financial distress prediction in an international context: a
#'   review and empirical analysis of Altman's Z-score model. *Journal
#'   of International Financial Management & Accounting*, 28(2), 131-171.
#'   \doi{10.1111/jifm.12053}
#'
#'   Altman, E. I. (2005). An emerging market credit scoring system for
#'   corporate bonds. *Emerging Markets Review*, 6(4), 311-323.
#'   \doi{10.1016/j.ememar.2005.09.007}
#' @seealso [benm()] for the score of earnings manipulation.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # two years of one listed manufacturer (millions)
#' altz(
#'   wc = c(120, 40), re = c(300, 180), ebit = c(90, -15),
#'   eq = c(800, 150), ta = c(1000, 950), tl = c(400, 700),
#'   sales = c(1100, 900)
#' )
#' altz(120, 300, 90, 600, 1000, 400, model = "nonmfg")
#' try(altz(120, 300, 90, 600, 1000, 400))
#' @export
altz <- function(
  wc,
  re,
  ebit,
  eq,
  ta,
  tl,
  sales = NULL,
  model = c("public", "private", "nonmfg")
) {
  fn <- "altz"
  model <- .ckmarg("model", fn)
  if (is.null(sales) && model != "nonmfg") {
    .ckstop(fn, "`sales` is needed for model \"%s\"", model)
  }
  a <- list(wc = wc, re = re, ebit = ebit, eq = eq, ta = ta, tl = tl)
  a[["sales"]] <- if (model != "nonmfg") sales
  a <- .facnum(a, fn)
  ta <- a[["ta"]]
  ta[!is.na(ta) & ta <= 0] <- NA_real_
  tl <- a[["tl"]]
  tl[!is.na(tl) & tl <= 0] <- NA_real_
  w <- switch(
    model,
    public = c(1.2, 1.4, 3.3, 0.6, 1.0, 1.81, 2.99),
    private = c(0.717, 0.847, 3.107, 0.420, 0.998, 1.23, 2.90),
    c(6.56, 3.26, 6.72, 1.05, 0, 1.10, 2.60)
  )
  z <- w[[1L]] * a[["wc"]] / ta + w[[2L]] * a[["re"]] / ta +
    w[[3L]] * a[["ebit"]] / ta + w[[4L]] * a[["eq"]] / tl
  if (model != "nonmfg") {
    z <- z + w[[5L]] * a[["sales"]] / ta
  }
  zone <- c("distress", "grey", "safe")[1L + (z >= w[[6L]]) + (z > w[[7L]])]
  data.frame(z = z, zone = zone)
}

#' Beneish M-score of earnings manipulation
#'
#' The M-score is a weighted sum of eight indices, each a ratio of this
#' year to the year before, that were larger among the firms later found
#' to have manipulated their earnings than among their peers (Beneish
#' 1999). Every argument is the series of one firm, a value per year in
#' order of time; a score comes out for each year from the second.
#'
#' With \eqn{t} this year and \eqn{t - 1} the year before:
#' \eqn{DSRI = (rec_t / sales_t) / (rec_{t-1} / sales_{t-1})}, days of
#' sales in receivables; \eqn{GMI = gm_{t-1} / gm_t} with
#' \eqn{gm = (sales - cogs) / sales}, the gross margin;
#' \eqn{AQI = q_t / q_{t-1}} with \eqn{q = 1 - (ca + ppe) / ta}, the share
#' of assets that are neither current nor plant;
#' \eqn{SGI = sales_t / sales_{t-1}}; \eqn{DEPI = r_{t-1} / r_t} with
#' \eqn{r = dep / (dep + ppe)}, the rate of depreciation;
#' \eqn{SGAI = (sga_t / sales_t) / (sga_{t-1} / sales_{t-1})};
#' \eqn{LVGI = (debt_t / ta_t) / (debt_{t-1} / ta_{t-1})}; and
#' \eqn{TATA = (ni_t - cfo_t) / ta_t}, total accruals to total assets, in
#' the form of Beneish, Lee and Nichols (2013).
#' \deqn{M = -4.84 + 0.920\,DSRI + 0.528\,GMI + 0.404\,AQI + 0.892\,SGI
#'   + 0.115\,DEPI - 0.172\,SGAI + 4.679\,TATA - 0.327\,LVGI.}
#' A score above `cut`, -1.78 by default (Beneish, Lee and Nichols 2013),
#' is flagged.
#'
#' The score is a screen with many false alarms: a firm that grows fast
#' for honest reasons scores high. It is a reason to read the accounts.
#'
#' Errors: an argument that is not numeric; fewer than two years;
#' arguments of different lengths; `cut` not one number.
#'
#' @section Setting and notation:
#' Years \eqn{t = 1, \dots, T}{t = 1, ..., T} of one firm, \eqn{T \ge
#' 2}{T >= 2}; each lower-case name above is the argument of that name
#' in year \eqn{t}; a score for each \eqn{t = 2, \dots, T}{t = 2, ...,
#' T}. The weights and the constant -4.84 are fixed (Beneish 1999, the
#' unweighted probit), not estimated here.
#'
#' @section Algorithm:
#' A closed form: each index from the two years, then the weighted sum;
#' an index whose ratio is not finite (a division by 0) is `NA`, and so
#' is the score.
#'
#' @section Assumptions:
#' The weights are probit coefficients from Beneish's sample of US firms
#' of 1982-1992; the score is a screen under the assumption that the firm
#' resembles them, and its threshold trades false alarms for misses as in
#' that sample.
#'
#' @param rec Net receivables.
#' @param sales Sales.
#' @param cogs Cost of goods sold.
#' @param ca Current assets.
#' @param ppe Net property, plant and equipment.
#' @param ta Total assets.
#' @param dep Depreciation of the year.
#' @param sga Selling, general and administrative expense.
#' @param debt Current liabilities plus long-term debt.
#' @param ni Income from continuing operations.
#' @param cfo Cash flow from operations.
#' @param cut The score above which a year is flagged. Default `-1.78`.
#' @return A data frame with a row per year from the second: `m`, the
#'   score, `flag` (`TRUE` above `cut`), and the eight indices `dsri`,
#'   `gmi`, `aqi`, `sgi`, `depi`, `sgai`, `tata` and `lvgi`. `NA` where
#'   an input is missing or a ratio divides by 0.
#' @references
#'   Beneish, M. D. (1999). The detection of earnings manipulation.
#'   *Financial Analysts Journal*, 55(5), 24-36.
#'   \doi{10.2469/faj.v55.n5.2296}
#'
#'   Beneish, M. D., Lee, C. M. C. and Nichols, D. C. (2013). Earnings
#'   manipulation and expected returns. *Financial Analysts Journal*,
#'   69(2), 57-82. \doi{10.2469/faj.v69.n2.1}
#' @seealso [altz()] for the score of financial distress; [bnft()] for
#'   the digits of the amounts themselves.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # three years of one firm (millions)
#' benm(
#'   rec = c(100, 130, 210), sales = c(1000, 1150, 1500),
#'   cogs = c(600, 700, 980), ca = c(400, 450, 620),
#'   ppe = c(300, 320, 330), ta = c(900, 1000, 1300),
#'   dep = c(30, 31, 28), sga = c(150, 170, 200),
#'   debt = c(350, 400, 600), ni = c(80, 95, 160), cfo = c(85, 80, 40)
#' )
#' try(benm(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1))
#' @export
benm <- function(
  rec,
  sales,
  cogs,
  ca,
  ppe,
  ta,
  dep,
  sga,
  debt,
  ni,
  cfo,
  cut = -1.78
) {
  fn <- "benm"
  a <- .facnum(
    list(
      rec = rec, sales = sales, cogs = cogs, ca = ca, ppe = ppe, ta = ta,
      dep = dep, sga = sga, debt = debt, ni = ni, cfo = cfo
    ),
    fn,
    same = TRUE
  )
  n <- length(a[["rec"]])
  if (n < 2L) {
    .ckstop(fn, "two years at least are needed")
  }
  if (!is.numeric(cut) || length(cut) != 1L || is.na(cut)) {
    .ckstop(fn, "`cut` must be one number")
  }
  s <- a[["sales"]]
  i <- list(
    dsri = .facyoy(a[["rec"]] / s),
    gmi = .facyoy((s - a[["cogs"]]) / s, inv = TRUE),
    aqi = .facyoy(1 - (a[["ca"]] + a[["ppe"]]) / a[["ta"]]),
    sgi = .facyoy(s),
    depi = .facyoy(a[["dep"]] / (a[["dep"]] + a[["ppe"]]), inv = TRUE),
    sgai = .facyoy(a[["sga"]] / s),
    tata = ((a[["ni"]] - a[["cfo"]]) / a[["ta"]])[-1L],
    lvgi = .facyoy(a[["debt"]] / a[["ta"]])
  )
  i[["tata"]][!is.finite(i[["tata"]])] <- NA_real_
  w <- c(0.920, 0.528, 0.404, 0.892, 0.115, -0.172, 4.679, -0.327)
  m <- 0
  for (j in seq_along(w)) {
    m <- m + w[[j]] * i[[j]]
  }
  m <- -4.84 + m
  data.frame(m = m, flag = m > cut, i)
}

# Ratio of each year to the year before (inv: of the year before to it);
# NA where it does not exist.
.facyoy <- function(v, inv = FALSE) {
  n <- length(v)
  v[!is.finite(v)] <- NA_real_
  r <- if (inv) v[-n] / v[-1L] else v[-1L] / v[-n]
  r[!is.finite(r)] <- NA_real_
  r
}

# The numeric arguments of a score, recycled from length 1 to one length
# (same: no recycling, every series has the same number of years).
.facnum <- function(a, fn, same = FALSE) {
  for (nm in names(a)) {
    if (!is.numeric(a[[nm]])) {
      .ckstop(fn, "`%s` must be numeric", nm)
    }
    a[[nm]] <- as.double(a[[nm]])
  }
  len <- lengths(a)
  k <- max(len)
  if (!all(len == k | (!same & len == 1L))) {
    .ckstop(
      fn,
      if (same) {
        "the arguments must have one length"
      } else {
        "the arguments must have one length, or length 1"
      }
    )
  }
  lapply(a, rep_len, k)
}
