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
#' The amounts used are the finite ones of at least `lo` (10 by default,
#' as Nigrini 2012 drops amounts below 10 from the first-two digits
#' tests); \eqn{n} is their number. With \eqn{D(x)} the first two digits
#' of \eqn{x} ([bdig()] with `nd = 2`):
#'
#' The summation test. \eqn{S_d} is the sum of the amounts whose first two
#' digits are \eqn{d}, \eqn{d = 10, \ldots, 99}; under Benford's law the
#' 90 sums are equal, so each share \eqn{S_d / \sum_k S_k} is expected to
#' be \eqn{1 / 90}. A share well above it is a few large amounts, or many
#' amounts of one size.
#'
#' The last-two digits test. \eqn{L(x) = \lfloor x \rfloor \bmod 100}, of
#' the amounts from 10 to \eqn{2^{53}} (where doubles stop holding every
#' whole number); the 100 values are expected to be equally
#' frequent, and
#' \deqn{\chi^2 = \sum_{l=0}^{99} (O_l - m / 100)^2 / (m / 100),}
#' with \eqn{m} amounts, on 99 degrees of freedom. Invented amounts tend
#' to end in 00, 50 or a favourite pair.
#'
#' The number duplication test: the amounts that occur more than once,
#' the most frequent first (equal counts by amount), the first `top`, with
#' their count and their share of \eqn{n}.
#'
#' The conformity of the first, second and first-two digits by the mean
#' absolute deviation \eqn{MAD = (1 / K) \sum_d |p_d - e_d|} over the
#' \eqn{K} digits: for the first and first-two digits the `mad` of
#' [bnft()]; for the second digit, with \eqn{p_d} the share of second
#' digits \eqn{d = 0, \ldots, 9} and
#' \eqn{e_d = \sum_{k=1}^{9} \log_{10}(1 + 1 / (10 k + d))}.
#' The labels are Nigrini's (2012, table 7.1): first digits below 0.006
#' close conformity, below 0.012 acceptable, below 0.015 marginally
#' acceptable, from 0.015 nonconformity; second digits 0.008, 0.010 and
#' 0.012; first-two digits 0.0012, 0.0018 and 0.0022. A value at a
#' cut-off takes the label above it. The first and first-two digit
#' thresholds were checked against Cerqueti and Lupi (2023), who give
#' them from Nigrini's table; the second digit ones against secondary
#' sources only (see the package notes).
#'
#' Errors: `x` not numeric; no amount of at least `lo`; `lo` not one
#' number from 0; `top` not one whole number from 1.
#'
#' @param x The amounts: numbers; `NA`, infinite values and amounts below
#'   `lo` are set aside.
#' @param lo The smallest amount used.
#' @param top The most duplicated amounts to return.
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
#' @examples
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
#' many times the subset's usual size is an error of entry (a misplaced
#' decimal point), a payment to the wrong account, or a fraud slipped in
#' among honest ones; a vendor with one large invoice among small ones
#' stands out here although its invoice is small beside the ledger's
#' largest. A large factor is a reason to read the invoice, not a finding.
#'
#' Within a subset of \eqn{n} positive amounts with largest \eqn{x_{(1)}}
#' and next largest \eqn{x_{(2)}} (equal to it when the largest occurs
#' twice),
#' \deqn{RSF = x_{(1)} / x_{(2)}, \qquad
#'   RSF_m = x_{(1)} / \bar{x}_{-(1)},}
#' with \eqn{\bar{x}_{-(1)}} the mean of the \eqn{n - 1} amounts other than
#' the largest. Both are `NA` for a subset of one amount. The rows come in
#' decreasing order of \eqn{RSF} (`NA` last; equal factors by subset, in
#' the order of their bytes). The book sets no single cut-off: give `cut`
#' to flag the subsets above it.
#'
#' Errors: `x` not numeric; `by` not of the length of `x`; no positive
#' amount with a subset; `cut` not `NULL` or one number from 1.
#'
#' @param x The amounts: numbers; amounts that are not positive and
#'   finite, and those whose subset is missing, are set aside.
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
#' @examples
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
