# Forensic accounting: tests of transactions (the digits of the amounts,
# their sizes within a vendor, round amounts and amounts just under a
# limit, duplicate payments). The command line and the other languages
# compute the same in C++ (cli/jfat.inc).

#' Nigrini's digit tests of amounts
#'
#' The tests of Nigrini (2012) that [bnft()] does not run, on the amounts
#' of a ledger: the summation test, the last-two digits test, the number
#' duplication test and the conformity labels of the mean absolute
#' deviation. They point to the amounts to read first; a departure is a
#' reason to look, not a finding of fraud, and many honest ledgers (fixed
#' prices, fees, instalments) depart.
#'
#' The amounts used are the finite positive ones of at least `lo` (10 by
#' default, as Nigrini 2012 drops amounts below 10 from the first-two digits
#' tests); \eqn{n} is their number. With \eqn{D(x)} the first two digits
#' of \eqn{x} ([bdig()] with `nd = 2`):
#'
#' The summation test. \eqn{S_d} is the sum of the amounts whose first two
#' digits are \eqn{d}, \eqn{d = 10, \ldots, 99}{d = 10, ..., 99}; under
#' Benford's law the
#' 90 sums are equal, so each share \eqn{S_d / \sum_k S_k}{S_d / sum_k S_k} is
#' expected to
#' be \eqn{1 / 90}. A share well above it is a few large amounts, or many
#' amounts of one size.
#'
#' The last-two digits test. \eqn{L(x) = \lfloor x \rfloor \bmod 100}{L(x) =
#' floor(x) mod 100}, of
#' the amounts from 10 to \eqn{2^{53}} (where doubles stop holding every
#' whole number); the 100 values are expected to be equally
#' frequent, and
#' \deqn{\chi^2 = \sum_{l=0}^{99} (O_l - m / 100)^2 / (m / 100),}{chi^2 =
#' sum_(l=0)^99 (O_l - m / 100)^2 / (m / 100),}
#' with \eqn{m} amounts, on 99 degrees of freedom. Invented amounts tend
#' to end in 00, 50 or a favourite pair.
#'
#' The number duplication test: the amounts that occur more than once,
#' the most frequent first (equal counts by amount), the first `top`, with
#' their count and their share of \eqn{n}.
#'
#' The conformity of the first, second and first-two digits by the mean
#' absolute deviation \eqn{MAD = (1 / K) \sum_d |p_d - e_d|}{MAD = (1 / K) sum_d
#' |p_d - e_d|} over the
#' \eqn{K} digits: for the first and first-two digits the `mad` of
#' [bnft()]; for the second digit, with \eqn{p_d} the share of second
#' digits \eqn{d = 0, \ldots, 9}{d = 0, ..., 9} and
#' \eqn{e_d = \sum_{k=1}^{9} \log_{10}(1 + 1 / (10 k + d))}{e_d = sum_(k=1)^9
#' log_10(1 + 1 / (10 k + d))}.
#' The labels are Nigrini's (2012, table 7.1): first digits below 0.006
#' close conformity, below 0.012 acceptable, below 0.015 marginally
#' acceptable, from 0.015 nonconformity; second digits 0.008, 0.010 and
#' 0.012; first-two digits 0.0012, 0.0018 and 0.0022. A value at a
#' cut-off takes the label above it. The first and first-two digit
#' thresholds were checked against Cerqueti and Lupi (2023), who give
#' them from Nigrini's table; the second digit ones against secondary
#' sources only (see the package notes).
#'
#' Errors: `x` not numeric; no positive amount of at least `lo`; `lo` not one
#' number from 0; `top` not one whole number from 1.
#'
#' @section Setting and notation:
#' The amounts \eqn{x_1, \dots, x_n}{x_1, ..., x_n} kept (finite, at
#' least `lo`); \eqn{D(x)} their first two digits, \eqn{S_d}, \eqn{L(x)},
#' \eqn{O_l} the count of last-two digits \eqn{l}, \eqn{m} the amounts
#' from 10 to \eqn{2^{53}}{2^53}, \eqn{p_d} and \eqn{e_d} the observed and
#' Benford shares of a digit, \eqn{K} the digits of a test (9, 10, 90).
#'
#' @section Algorithm:
#' Counts and closed forms only: one pass for the digits, sums and
#' last-two digits; the duplicates by a table of the distinct amounts,
#' ordered by decreasing count then increasing amount. The labels compare
#' each MAD with its three cut-offs.
#'
#' @section Assumptions:
#' Benford's law is a model of amounts spread over several orders of
#' magnitude without built-in limits; the chi-square of the last two
#' digits assumes independent amounts and is large-sample (about 5
#' amounts per cell at least, \eqn{m \ge 500}{m >= 500}). The MAD labels
#' have no sampling theory: for large \eqn{n} they flag small departures
#' less than a test would, for small \eqn{n} more.
#'
#' @param x The amounts: numbers; `NA`, infinite values, amounts not above 0
#'   and amounts below `lo` are set aside.
#' @param lo The smallest amount used. Default `10`.
#' @param top The most duplicated amounts to return. Default `10`.
#' @return A list: `conf`, a data frame of `test` (`"first"`, `"second"`,
#'   `"firsttwo"`), `mad` and `conf` (`"close"`, `"acceptable"`,
#'   `"marginal"` or `"nonconformity"`; `NA` where no digit could be
#'   read); `sum`, a data frame of `digit`
#'   (10 to 99), `n`, `sum`, `share` and `exp` (1 / 90); `last`, a data
#'   frame of `digit` (0 to 99), `count` and `exp`; `chisq`, a named
#'   vector of `chisq`, `df` and `p` (`NA` with no amount of at least 10);
#'   `dup`, a data frame of `amount`, `count` and `share`; `n`.
#' @references
#'   Nigrini, M. J. (2012). *Benford's Law: Applications for Forensic
#'   Accounting, Auditing, and Fraud Detection*. Wiley. ISBN
#'   9781118152850. \doi{10.1002/9781119203094}
#'
#'   Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques
#'   for Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
#'   \doi{10.1002/9781118386798}
#'
#'   Cerqueti, R. and Lupi, C. (2023). Severe testing of Benford's law.
#'   *TEST*, 32(2), 677-694. \doi{10.1007/s11749-023-00848-z}
#' @seealso [bdig()] and [bnft()] for the first digits against Benford's
#'   law; [rsfac()], [rndnum()] and [ssdup()] for the other tests of
#'   transactions.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- round(exp(runif(2000, log(10), log(1e5))), 2)
#' x <- c(x, rep(4999, 25))
#' r <- nigtst(x)
#' r$conf
#' r$chisq
#' head(r$dup)
#' head(r$sum[order(-r$sum$share), ])
#' try(nigtst(c(1, 2, 3)))
#' @export
nigtst <- function(x, lo = 10, top = 10) {
  fn <- "nigtst"
  if (!is.numeric(x)) {
    .ckstop(fn, "`x` must be numeric")
  }
  lo <- .cknum(lo, "lo", fn, min = 0)
  top <- .cknum(top, "top", fn, min = 1, whole = TRUE)
  v <- as.double(x)
  v <- v[is.finite(v) & v > 0 & v >= lo]
  if (!length(v)) {
    .ckstop(fn, "`x` holds no positive amount of at least `lo`")
  }
  d1 <- bdig(v, 1)[["dig"]]
  d2 <- bdig(v, 2)[["dig"]]
  m1 <- bnft(d1, 1)[["stat"]][["mad"]]
  m12 <- bnft(d2, 2)[["stat"]][["mad"]]
  conf <- data.frame(
    test = c("first", "second", "firsttwo"),
    mad = c(m1, .fatsec(d2), m12)
  )
  cut <- list(
    c(0.006, 0.012, 0.015),
    c(0.008, 0.010, 0.012),
    c(0.0012, 0.0018, 0.0022)
  )
  lab <- c("close", "acceptable", "marginal", "nonconformity")
  conf[["conf"]] <- vapply(
    seq_len(3L),
    function(i) {
      m <- conf[["mad"]][[i]]
      if (is.na(m)) NA_character_ else lab[[1L + sum(m >= cut[[i]])]]
    },
    ""
  )
  c(
    list(conf = conf, sum = .fatsum(v, d2)),
    .fatlast(v),
    list(dup = .fatdup(v, top), n = length(v))
  )
}

#' Relative size factor of the largest amount in each subset
#'
#' For each vendor, payee or employee, the largest amount divided by the
#' next largest: the relative size factor of Nigrini (2011). An amount
#' many times the subset's usual size can be an error of entry (a misplaced
#' decimal point), a payment to the wrong account, or a fraud slipped in
#' among honest ones; a vendor with one large invoice among small ones
#' stands out here although its invoice is small beside the ledger's
#' largest. A large factor is a reason to read the invoice, not a finding.
#'
#' Within a subset of \eqn{n} positive amounts with largest \eqn{x_{(1)}}
#' and next largest \eqn{x_{(2)}} (equal to it when the largest occurs
#' twice),
#' \deqn{RSF = x_{(1)} / x_{(2)}, \qquad
#'   RSF_m = x_{(1)} / \bar{x}_{-(1)},}{RSF = x_(1) / x_(2), RSF_m = x_(1) /
#' xbar_(-(1)),}
#' with \eqn{\bar{x}_{-(1)}}{xbar_-(1)} the mean of the \eqn{n - 1} amounts
#' other than the largest. Both are `NA` for a subset of one amount. The rows
#' come in decreasing order of \eqn{RSF} (`NA` last; equal factors by subset, in
#' the order of their bytes). The book sets no single cut-off: give `cut`
#' to flag the subsets above it.
#'
#' Errors: `x` not numeric; `by` not of the length of `x`; no positive
#' amount with a subset; `cut` not `NULL` or one number from 1.
#'
#' @param x The amounts: numbers; amounts that are not positive and
#'   finite, and those whose subset is missing, are set aside.
#' @section Setting and notation:
#' Subsets (vendors) \eqn{g}; in each the \eqn{n} positive finite amounts
#' kept, sorted decreasingly \eqn{x_{(1)} \ge x_{(2)} \ge \dots}{x_(1) >=
#' x_(2) >= ...}.
#'
#' @section Algorithm:
#' A sort within each subset and the two ratios (closed form); the rows
#' then ordered by decreasing \eqn{RSF}.
#'
#' @section Assumptions:
#' None beyond the data: the factor describes each subset. Reading a
#' large factor as unusual assumes the subset's honest amounts are of
#' similar size.
#'
#' @param by The subset of each amount: labels (numbers, text or a factor),
#'   one per amount.
#' @param cut `NULL` (the default), or the factor above which a subset is
#'   flagged.
#' @return A data frame with a row per subset: `group`, `n`, `total` (the
#'   sum of its amounts), `max`, `second`, `rsf`, `rsfm` and `flag`
#'   (`TRUE` above `cut`; `NA` without `cut` or without a factor).
#' @references
#'   Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques
#'   for Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
#'   \doi{10.1002/9781118386798}
#' @seealso [nigtst()] for the digits of the amounts; [outtst()] and
#'   [mahaoutl()] for outliers of a measurement.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(120, 135, 110, 1250, 300, 310, 290, 95, 2000)
#' v <- c("a", "a", "a", "a", "b", "b", "b", "c", "c")
#' rsfac(x, v, cut = 5)
#' try(rsfac(x, v[-1]))
#' @export
rsfac <- function(x, by, cut = NULL) {
  fn <- "rsfac"
  if (!is.numeric(x)) {
    .ckstop(fn, "`x` must be numeric")
  }
  if (length(by) != length(x)) {
    .ckstop(fn, "`by` must have one label per amount, %d", length(x))
  }
  if (!is.null(cut)) {
    cut <- .cknum(cut, "cut", fn, min = 1)
  }
  g <- as.character(by)
  x <- as.double(x)
  k <- is.finite(x) & x > 0 & !is.na(g)
  if (!any(k)) {
    .ckstop(fn, "`x` holds no positive amount with a subset")
  }
  s <- split(x[k], g[k])
  r <- vapply(s, .fatrsf, numeric(6L))
  out <- data.frame(
    group = names(s),
    n = as.integer(r[1L, ]),
    total = r[2L, ],
    max = r[3L, ],
    second = r[4L, ],
    rsf = r[5L, ],
    rsfm = r[6L, ],
    flag = if (is.null(cut)) NA else r[5L, ] > cut
  )
  out <- out[order(-out[["rsf"]], out[["group"]], method = "radix"), ]
  rownames(out) <- NULL
  out
}

#' Round amounts and amounts just under a limit
#'
#' Two screens of the amounts of a ledger, of all of it or of each subset
#' (an employee's expense claims, a branch's cash deposits). The round
#' number test: invented amounts are round more often than real ones, so
#' the share of amounts that are multiples of 10, 100 or 1000 is set
#' against the share a smooth spread of amounts gives. The limit test: an
#' amount kept just under an approval limit, or cash deposits kept under
#' the reporting threshold (10,000 dollars for a large cash transaction
#' report under Canada's Proceeds of Crime (Money Laundering) and
#' Terrorist Financing Act; "structuring" under 31 U.S.C. 5324 in the
#' United States) piles amounts up just below the limit and thins them out
#' above it. Either is a reason to look at the amounts flagged, not a
#' finding: prices, fees and limits that people respect honestly make
#' round amounts and gaps of their own.
#'
#' The round number test. The amounts are recorded to `dp` decimals; an
#' amount is a multiple of \eqn{m} when \eqn{\mathrm{round}(x 10^{dp})}{round(x
#' 10^dp)} is a multiple of \eqn{m 10^{dp}}. When the amounts are spread
#' smoothly over many multiples of \eqn{m}, each is one with probability
#' \eqn{p_0 = 1 / (m 10^{dp})}, so with \eqn{k} multiples among \eqn{n}
#' amounts the p-value is the upper binomial tail
#' \eqn{P(K \ge k)}{P(K >= k)}, \eqn{K \sim \mathrm{Binomial}(n, p_0)}{K ~
#' Binomial(n, p_0)}.
#'
#' The limit test, with a limit \eqn{L} and a band of width \eqn{w}:
#' \eqn{n_b} amounts in \eqn{[L - w, L)} and \eqn{n_a} in
#' \eqn{[L, L + w)}. A smooth density gives about as many in each narrow
#' band, so the p-value is \eqn{P(B \ge n_b)}{P(B >= n_b)},
#' \eqn{B \sim \mathrm{Binomial}(n_b + n_a, 1/2)}{B ~ Binomial(n_b + n_a, 1/2)}
#' (`NA` with both
#' bands empty). The band is `w`, a
#' tenth of the limit by default (9,000 to 9,999.99 under 10,000): a choice
#' of the analyst, not a rule of law; a band too wide holds the slope of
#' the density as well. The density test of McCrary (2008), [rddens()]
#' with its own binsize and bandwidth on the logarithms of the amounts at
#' \eqn{\log L}{log L} (amounts spread over orders of magnitude have a smooth
#' density on that scale, and a gap on either), asks the same of the whole
#' spread of the amounts: \eqn{\theta}{theta}, the log of the density just above
#' the limit less the log just below, is negative when amounts are held
#' under it; its p-value is two-sided. It is `NA` where the density
#' cannot be estimated (fewer than 10 amounts, or a side of the limit with
#' too few bins).
#'
#' Errors: `x` not numeric; `by` not `NULL` or of the length of `x`; no
#' positive amount; `dp` not a whole number from 0 to 6; `mult` not
#' positive whole numbers; `lim` not `NULL` or one positive number; `w`
#' not `NULL` or one positive number; an amount of \eqn{2^{53} / 10^{dp}}{2^53 /
#' 10^dp} or more, whose last digits a double does not hold.
#'
#' @param x The amounts: numbers; amounts that are not positive and
#'   finite, and those whose subset is missing, are set aside.
#' @section Setting and notation:
#' The \eqn{n} positive finite amounts \eqn{x_i} of a subset (or the
#' ledger); \eqn{dp} the decimals, \eqn{m} a multiple (`mult`), \eqn{k}
#' the amounts that are multiples of \eqn{m}, \eqn{p_0} their expected
#' share; \eqn{L} the limit, \eqn{w} the band, \eqn{n_b}, \eqn{n_a} the
#' amounts in the bands below and above; \eqn{\theta}{theta} the jump of
#' the log density of \eqn{\log x}{log x} at \eqn{\log L}{log L}.
#'
#' @section Algorithm:
#' Counts and exact binomial tails (`pbinom`) for the two tests; the
#' density test is [rddens()] on the logarithms, with its own defaults
#' (see there for its algorithm); its failure gives `NA`.
#'
#' @section Assumptions:
#' Independent amounts. The round number test assumes the amounts spread
#' smoothly over many multiples (then each is one with chance
#' \eqn{p_0}{p_0}); the limit test assumes a density nearly flat across
#' the two bands, so that an amount in the union falls below with chance
#' \eqn{1/2}; both fail for honest prices and fees that are round by
#' design.
#'
#' @param by `NULL` (the whole ledger), or the subset of each amount:
#'   labels, one per amount.
#' @param lim `NULL`, or the limit for the limit test.
#' @param w `NULL` (a tenth of `lim`), or the width of the bands below and
#'   above the limit.
#' @param dp The decimals the amounts are recorded to (2: cents). Default `2`.
#' @param mult The multiples of the round number test.
#'   Default `c(10, 100, 1000)`.
#' @return A list: `round`, a data frame with a row per subset and
#'   multiple: `group` (`NA` without `by`), `mult`, `n`, `k`, `share`,
#'   `exp` and `p`; `lim`, `NULL` without `lim`, else a data frame with a
#'   row per subset: `group`, `lim`, `w`, `below`, `above`, `p`, `theta`,
#'   `se` and `pd` (the density test's p-value).
#' @references
#'   Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques
#'   for Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
#'   \doi{10.1002/9781118386798}
#'
#'   Nigrini, M. J. (2012). *Benford's Law: Applications for Forensic
#'   Accounting, Auditing, and Fraud Detection*. Wiley. ISBN
#'   9781118152850. \doi{10.1002/9781119203094}
#'
#'   McCrary, J. (2008). Manipulation of the running variable in the
#'   regression discontinuity design: a density test. *Journal of
#'   Econometrics*, 142(2), 698-714. \doi{10.1016/j.jeconom.2007.05.005}
#'
#'   Proceeds of Crime (Money Laundering) and Terrorist Financing Act,
#'   S.C. 2000, c. 17 (Canada).
#'
#'   Financial Transactions and Reports Analysis Centre of Canada
#'   (FINTRAC). *Reporting large cash transactions to FINTRAC*;
#'   *Money laundering and terrorist financing indicators*. Compliance
#'   guidance. <https://fintrac-canafe.canada.ca>
#'
#'   31 U.S.C. 5324. Structuring transactions to evade reporting
#'   requirement prohibited (United States).
#' @seealso [rddens()] for the density test alone; [nigtst()] for the
#'   digits of the amounts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' x <- round(exp(runif(3000, log(100), log(50000))), 2)
#' # deposits held under 10,000
#' x <- c(x, round(runif(60, 9500, 9999), 2), rep(5000, 30))
#' r <- rndnum(x, lim = 10000)
#' r$round
#' r$lim
#' try(rndnum(x, dp = 1.5))
#' @export
rndnum <- function(
  x,
  by = NULL,
  lim = NULL,
  w = NULL,
  dp = 2,
  mult = c(10, 100, 1000)
) {
  fn <- "rndnum"
  if (!is.numeric(x)) {
    .ckstop(fn, "`x` must be numeric")
  }
  if (!is.null(by) && length(by) != length(x)) {
    .ckstop(fn, "`by` must have one label per amount, %d", length(x))
  }
  dp <- .cknum(dp, "dp", fn, min = 0, max = 6, whole = TRUE)
  mult <- .cknum(mult, "mult", fn, scalar = FALSE, positive = TRUE,
                 whole = TRUE)
  if (!is.null(lim)) {
    lim <- .cknum(lim, "lim", fn, positive = TRUE)
    w <- if (is.null(w)) lim / 10 else .cknum(w, "w", fn, positive = TRUE)
  }
  g <- if (is.null(by)) rep(NA_character_, length(x)) else as.character(by)
  x <- as.double(x)
  k <- is.finite(x) & x > 0 & (is.null(by) | !is.na(g))
  if (!any(k)) {
    .ckstop(fn, "`x` holds no positive amount")
  }
  if (any(x[k] * 10^dp >= 2^53)) {
    .ckstop(fn, paste0(
      "`x` holds amounts of 2^53 / 10^dp or more (%g with dp = %d), whose ",
      "last digits a double does not hold"
    ), max(x[k]), dp)
  }
  s <- if (is.null(by)) list(x[k]) else split(x[k], g[k])
  gn <- if (is.null(by)) NA_character_ else names(s)
  o <- order(gn, method = "radix")
  s <- s[o]
  gn <- gn[o]
  rr <- do.call(rbind, lapply(seq_along(s), function(i) {
    data.frame(group = gn[[i]], .fatrnd(s[[i]], dp, mult))
  }))
  ll <- if (!is.null(lim)) {
    do.call(rbind, lapply(seq_along(s), function(i) {
      data.frame(group = gn[[i]], .fatlim(s[[i]], lim, w))
    }))
  }
  list(round = rr, lim = ll)
}

#' Same-same-same and same-same-different duplicate transactions
#'
#' Duplicate payments: the same invoice paid twice, or paid once to each
#' of two vendors, a billing scheme of the Association of Certified Fraud
#' Examiners' manual. The same-same-same test finds the transactions equal on
#' every column of `same` and `diff` (exact duplicates); the
#' same-same-different test finds those equal on the columns of `same`
#' (the amount, the date, the invoice number) that differ on a column of
#' `diff` (the vendor), the pattern of Nigrini (2011) and of the duplicate
#' tests of the IIA's guide (2009). A group is a reason to pull the
#' invoices: recurring charges, instalments and split deliveries make
#' honest duplicates.
#'
#' Two values are equal when they are equal as text (`as.character()`), so
#' 10 and 10.0 are equal and two missing values are equal, as in
#' [duprows()], which finds the rows. A same-same-different group is a
#' group of rows equal on `same` in which `diff` takes at least two
#' values; it may hold an exact duplicate as well, which is then in both
#' kinds of group.
#'
#' Errors: `data` not a data frame; `same` not column names; `diff` not
#' `NULL` or column names; a column in both; those of [duprows()] (a
#' column `data` does not have, or has twice).
#'
#' In symbols, with \eqn{\kappa_S(i)}{k_S(i)} the text of the columns
#' \eqn{S} of row \eqn{i}, the same-same-same groups are the classes of
#' \eqn{\{i : \kappa_{S \cup D}(i) = \kappa_{S \cup D}(i')\}}{rows equal
#' on S and D} with at least two rows, and the same-same-different groups
#' the classes of \eqn{\kappa_S}{k_S} with at least two rows among which
#' \eqn{\kappa_D}{k_D} takes at least two values (\eqn{S} = `same`,
#' \eqn{D} = `diff`). Without `diff`, only the first kind, on \eqn{S}.
#'
#' @section Setting and notation:
#' Rows \eqn{i} of `data`; \eqn{S} the columns of `same`, \eqn{D} those
#' of `diff`, \eqn{\kappa}{k} the key of a row over a set of columns
#' (their values as text).
#'
#' @section Algorithm:
#' One key per row over \eqn{S \cup D}{S and D} (then over \eqn{S}),
#' grouping by equal keys (hashing, \eqn{O(n)}); the groups are numbered
#' in the order of their first row.
#'
#' @section Assumptions:
#' None: the groups are exact; equality is equality of the text of the
#' values, so values that differ only in formatting beyond what
#' `as.character()` normalises are not matched.
#'
#' @param data The transactions: a data frame with a row per transaction.
#' @param same The columns on which the rows of a group are equal.
#' @param diff `NULL` (only the exact duplicates on `same`), or the
#'   columns on which a same-same-different group differs.
#' @return A data frame: `type` (`"sss"` or `"ssd"`), `grp` (the group,
#'   from 1 within each type in the order of its first row), `row` (the
#'   row of `data`), `n` (the rows of the group), then the columns of
#'   `data`; the same-same-same groups first, each group's rows together
#'   in order. No rows when there is no duplicate.
#' @references
#'   Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques
#'   for Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
#'   \doi{10.1002/9781118386798}
#'
#'   The Institute of Internal Auditors (2009). *Global Technology Audit
#'   Guide (GTAG) 13: Fraud Prevention and Detection in an Automated
#'   World*. Altamonte Springs, FL: The IIA.
#'
#'   Association of Certified Fraud Examiners. *Fraud Examiners Manual*.
#'   Austin, TX: ACFE (updated continuously). <https://www.acfe.com/>
#' @seealso [duprows()] for duplicated rows of any table; [rsfac()] for
#'   amounts out of size for a vendor.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' p <- data.frame(
#'   inv = c("A1", "A1", "A2", "B7", "B7", "C3"),
#'   amt = c(500, 500, 120, 980, 980, 75),
#'   date = c("2024-03-01", "2024-03-01", "2024-03-02", "2024-03-05",
#'            "2024-03-05", "2024-03-06"),
#'   vendor = c("v1", "v1", "v1", "v2", "v3", "v2")
#' )
#' ssdup(p, same = c("inv", "amt", "date"), diff = "vendor")
#' try(ssdup(p, same = "total"))
#' @export
ssdup <- function(data, same, diff = NULL) {
  fn <- "ssdup"
  if (!is.data.frame(data)) {
    .ckstop(fn, "`data` must be a data frame")
  }
  ok <- function(v) is.character(v) && length(v) && !anyNA(v)
  if (!ok(same)) {
    .ckstop(fn, "`same` must be column names")
  }
  if (!is.null(diff) && !ok(diff)) {
    .ckstop(fn, "`diff` must be column names, or NULL")
  }
  if (length(intersect(same, diff))) {
    .ckstop(fn, "a column cannot be in both `same` and `diff`")
  }
  rn <- ".row"
  while (rn %in% names(data)) rn <- paste0(rn, "_")
  # cbind() keeps the names of data as they are, twins included
  d <- cbind(data, stats::setNames(data.frame(seq_len(nrow(data))), rn))
  a <- .clas(fn, duprows(d, c(same, diff), quiet = TRUE))[[rn]]
  b <- integer(0)
  if (!is.null(diff)) {
    b <- .clas(fn, duprows(d, same, quiet = TRUE))[[rn]]
    ks <- .fatkey(data, b, same)
    kd <- .fatkey(data, b, diff)
    # the distinct values of diff in each group of same
    us <- unique(ks)
    nd <- tabulate(match(ks[!duplicated(.clkey(ks, kd))], us), length(us))
    b <- b[nd[match(ks, us)] > 1L]
  }
  out <- rbind(
    .fatgrp(data, a, c(same, diff), "sss"),
    .fatgrp(data, b, same, "ssd")
  )
  rownames(out) <- NULL
  out
}

#' The mean absolute deviation of the second digits of the first-two
#' digits d2 (0: set aside) from Benford's second-digit law.
#' @noRd
.fatsec <- function(d2) {
  s <- d2[d2 > 0L] %% 10L
  e <- vapply(
    0:9,
    function(d) sum(log10(1 + 1 / (10 * (1:9) + d))),
    0
  )
  p <- tabulate(s + 1L, 10L) / length(s)
  sum(abs(p - e)) / 10
}

#' The summation test: the sum of the amounts v by their first-two digits
#' d2, and its share of the total.
#' @noRd
.fatsum <- function(v, d2) {
  k <- d2 > 0L
  n <- tabulate(d2[k] - 9L, 90L)
  s <- vapply(seq_len(90L), function(i) sum(v[k][d2[k] == i + 9L]), 0)
  data.frame(
    digit = 10:99,
    n = n,
    sum = s,
    share = s / sum(s),
    exp = 1 / 90
  )
}

#' The last-two digits test of the amounts of at least 10 (and below
#' 2^53, past which a double has no units digit of its own).
#' @noRd
.fatlast <- function(v) {
  w <- v[v >= 10 & v < 2^53]
  m <- length(w)
  o <- tabulate(floor(w) %% 100 + 1, 100L)
  e <- m / 100
  st <- c(chisq = NA_real_, df = 99, p = NA_real_)
  if (m) {
    st[["chisq"]] <- sum((o - e)^2 / e)
    st[["p"]] <- stats::pchisq(st[["chisq"]], 99, lower.tail = FALSE)
  }
  list(
    last = data.frame(digit = 0:99, count = o, exp = e),
    chisq = st
  )
}

#' The amounts of v that occur more than once, the most frequent first
#' (then by amount), the first top.
#' @noRd
.fatdup <- function(v, top) {
  u <- unique(v)
  cnt <- tabulate(match(v, u), length(u))
  o <- order(-cnt, u)
  o <- o[cnt[o] > 1L]
  o <- o[seq_len(min(length(o), top))]
  data.frame(
    amount = u[o],
    count = cnt[o],
    share = cnt[o] / length(v)
  )
}

#' The count, total, largest, next largest and the two factors of the
#' amounts of one subset.
#' @noRd
.fatrsf <- function(v) {
  n <- length(v)
  o <- sort(v, decreasing = TRUE)
  if (n < 2L) {
    return(c(n, sum(v), o[[1L]], NA, NA, NA))
  }
  c(n, sum(v), o[[1L]], o[[2L]], o[[1L]] / o[[2L]],
    o[[1L]] / (sum(o[-1L]) / (n - 1)))
}

#' The round number test of the amounts v, one row per multiple.
#' @noRd
.fatrnd <- function(v, dp, mult) {
  n <- length(v)
  q <- round(v * 10^dp)
  k <- vapply(mult, function(m) sum(q %% (m * 10^dp) == 0), 0)
  p0 <- 1 / (mult * 10^dp)
  data.frame(
    mult = mult,
    n = n,
    k = k,
    share = k / n,
    exp = p0,
    p = stats::pbinom(k - 1, n, p0, lower.tail = FALSE)
  )
}

#' The limit test of the amounts v: the bands under and over lim, and the
#' density test of their logs at log(lim) (NA where rddens() cannot
#' estimate it).
#' @noRd
.fatlim <- function(v, lim, w) {
  nb <- sum(v >= lim - w & v < lim)
  na <- sum(v >= lim & v < lim + w)
  d <- if (length(v) >= 10L) {
    tryCatch(
      rddens(log(v), cut = log(lim))[["tab"]],
      error = function(e) NULL
    )
  }
  data.frame(
    lim = lim,
    w = w,
    below = nb,
    above = na,
    p = if (nb + na) {
      stats::pbinom(nb - 1, nb + na, 0.5, lower.tail = FALSE)
    } else {
      NA_real_
    },
    theta = if (is.null(d)) NA_real_ else d[["theta"]],
    se = if (is.null(d)) NA_real_ else d[["se"]],
    pd = if (is.null(d)) NA_real_ else d[["p"]]
  )
}

#' One key per row of `rows` of data over the columns cols.
#' @noRd
.fatkey <- function(data, rows, cols) {
  do.call(.clkey, lapply(cols, function(k) data[[k]][rows]))
}

#' The rows of data in groups of equal keys on cols: type, the group (in
#' the order of its first row), the row, the group's size, then data.
#' @noRd
.fatgrp <- function(data, rows, cols, type) {
  rows <- sort(rows)
  k <- .fatkey(data, rows, cols)
  # duprows() joins the values with a carriage return: a label holding
  # one can pair rows that differ, which their own keys part again
  rows <- rows[k %in% k[duplicated(k)]]
  k <- .fatkey(data, rows, cols)
  g <- match(k, unique(k))
  o <- order(g, rows)
  data.frame(
    type = rep(type, length(rows)),
    grp = g[o],
    row = rows[o],
    n = tabulate(g)[g[o]],
    data[rows[o], , drop = FALSE],
    check.names = FALSE
  )
}
