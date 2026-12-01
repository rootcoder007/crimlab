#' Drift of a whole table between two releases
#'
#' Compares a reference table and a current one column by column, with the
#' tests of this family: a numeric (or date) column by the two-sample
#' Kolmogorov-Smirnov test ([drftks()]) and the population stability index
#' ([drftpsi()]), a text, factor or logical column by the chi-square test
#' of homogeneity ([drfthomog()]). `drftcal()` then says how often these
#' screens fire on a table that has not changed at all, which is what a
#' flag has to be read against.
#'
#' `drfttab()` screens the columns the two tables share. A column is
#' flagged when its test rejects at `alpha`, or when its population
#' stability index is above `psithr` and both samples have at least
#' `psiminn` values (on fewer, binning noise alone crosses the usual
#' bands). A column that cannot be tested (all missing on one side, one
#' category, of a type that is neither numbers nor labels) has `flag`
#' `NA`, and `note` says why. Missing values (and, in a numeric column,
#' infinite ones) are left out of each test; `nref` and `ncur` are the
#' counts that entered it. In symbols, column \eqn{c} is flagged when
#' \deqn{p_c < \alpha \quad \mbox{or} \quad \Big(PSI_c > \psi \ \mbox{and}
#'   \ \min(n^{ref}_c, n^{cur}_c) \ge n_{min}\Big),}{p_c < alpha or (PSI_c >
#'   psithr and min(nref_c, ncur_c) >= psiminn),}
#' \eqn{p_c} the p-value of its test, \eqn{PSI_c} its population
#' stability index (numeric columns only), \eqn{\psi}{psi} the `psithr` and
#' \eqn{n_{min}}{psiminn} the `psiminn`.
#'
#' Many columns mean many tests: at `alpha` 0.01, one column in a hundred
#' is flagged on unchanged data by the tests alone. `drftcal()` measures
#' this for the table at hand: it splits `data` at random into two halves
#' `n` times, runs `drfttab()` on each pair, and reports the share of
#' splits on which each column, and any column, was flagged. Each half has
#' half the rows (\eqn{\lfloor m/2 \rfloor}{floor(m/2)} of the
#' \eqn{m} rows drawn at random, the other half the rest), so the rates
#' describe a comparison at
#' that size. With \eqn{f_{cb}}{f_cb} 1 when column \eqn{c} is flagged on split
#' \eqn{b} (an untestable column counts 0), \eqn{B} the splits (`n`) and
#' \eqn{C} the shared columns,
#' \deqn{far_c = \frac{1}{B} \sum_{b=1}^{B} f_{cb}, \qquad anyflag =
#'   \frac{1}{B} \sum_{b=1}^{B} 1\Big\{\sum_c f_{cb} > 0\Big\}, \qquad
#'   alphafam = \frac{\alpha}{C}.}{far_c = (1/B) sum_b f_cb, anyflag = (1/B)
#'   sum_b 1{sum_c f_cb > 0}, alphafam = alpha / C.}
#' With independent columns `anyflag` would be near \eqn{1 - (1 -
#' \alpha)^C}{1 - (1 - alpha)^C}; positively correlated columns usually
#' give less. A `far`
#' well above `alpha` says the column's screen fires on its own noise (a
#' few distinct values, heavy ties), and its flags on real releases should
#' be discounted. A flag is a prompt to look at the column, not proof
#' that the data or the process behind it changed.
#'
#' Both functions exist in every language of the package. One branch is
#' R's alone: a column of labels with an expected count below 5 gets its
#' p-value from a Monte Carlo draw of R's generator ([drfthomog()]); the
#' other languages leave such a column untested (`flag` missing) and say
#' so in `note`.
#'
#' Errors: `ref`, `cur` or `data` not a data frame; no shared column;
#' `alpha` outside (0, 1); `psithr` not a positive number; `psiminn`,
#' `bins` or `n` not a whole number of at least 1 (`bins` at least 2, `n`
#' at most 1,000,000); fewer than four rows in `data`; a `seed` that is
#' not one whole number (`drftcal()`: from 0).
#'
#' For a risk tool, Berk (2019, sec. 2.2.1) advises tracking its forecasting
#' accuracy over time and revising it when changes in the law, or drift in what
#' lies behind the predictors, lower that accuracy enough to matter: a drift
#' flag is a reason to check accuracy, not a measure of it.
#'
#' @section Setting and notation:
#' Shared columns \eqn{c = 1, \dots, C}{c = 1, ..., C}; for each, the test
#' of its type, its p-value \eqn{p_c}{p_c} and (numeric columns)
#' \eqn{PSI_c}{PSI_c}; splits \eqn{b = 1, \dots, B}{b = 1, ..., B} of
#' `data`; the symbols above.
#'
#' @section Algorithm:
#' `drfttab()`: for each shared column, the type, the values used, the test
#' ([drftks()] and [drftpsi()], or [drfthomog()]) and the flag rule. No
#' adjustment for the \eqn{C}{C} tests is made (`alphafam` is offered for
#' a Bonferroni reading). `drftcal()`: \eqn{B}{B} random half-splits drawn
#' at `seed`, `drfttab()` on each, and the shares above.
#'
#' @section Assumptions:
#' The two releases are compared as two samples of independent rows; rows
#' that are the same units in both (a revised table) are not independent,
#' which makes the tests conservative for revisions and liberal for
#' clustered data. The calibration by half-splits measures the screen's
#' behaviour at half the table's size.
#'
#' @param ref,cur The reference and the current table: data frames. Only
#'   the columns named in both are compared.
#' @param alpha The level of each column's test, in (0, 1). Default `0.01`.
#' @param psithr The population stability index above which a numeric
#'   column is flagged; 0.25 is the conventional "material shift".
#'   Default `0.25`.
#' @param psiminn The fewest values each sample needs for `psithr` to
#'   count. Default `100`.
#' @inheritParams drftpsi
#' @param seed The seed of the Monte Carlo p-value [drfthomog()] uses for
#'   small expected counts, and in `drftcal()` of the random splits too
#'   (there a whole number from 0, below \eqn{2^{53}}{2^53}: [cunif()]
#'   draws a seed for each split
#'   from it, and a split takes the rows of the smaller half of the
#'   uniforms drawn at its seed, so a seed gives the same splits in every
#'   language of the package). Default `1`.
#' @return `drfttab()` an object of class `drfttab`, a data frame with a
#'   row per shared column: `column`, `type` (`"numeric"`, `"label"` or
#'   `"other"`), `test` (`"ks"`, `"homogeneity"` or `"none"`),
#'   `statistic`, `p`, `psi` (`NA` for a label column), `nref`, `ncur`,
#'   `flag` and `note`; the attributes `only` (the columns in one table
#'   alone: a list of `ref` and `cur`), `alpha`, `psithr` and `psiminn`.
#'   `drftcal()` an object
#'   of class `drftcal`, a list: `columns`, a data frame of `column` and
#'   `far` (the share of splits on which it was flagged); `anyflag`, the
#'   share of splits with at least one flag; `alpha`; `n`; and `alphafam`,
#'   `alpha` divided by the number of columns, the level per column that
#'   holds the chance of any false flag at `alpha` (Bonferroni).
#' @references
#'   Dunn, O. J. (1961). Multiple comparisons among means. *Journal of the
#'   American Statistical Association*, 56(293), 52-64.
#'   \doi{10.1080/01621459.1961.10482090}
#'
#'   Massey, F. J. (1951). The Kolmogorov-Smirnov test for goodness of fit.
#'   *Journal of the American Statistical Association*, 46(253), 68-78.
#'   \doi{10.1080/01621459.1951.10500769}
#'
#'   Wu, D. and Olson, D. L. (2010). Enterprise risk management: coping
#'   with model risk in a large bank. *Journal of the Operational Research
#'   Society*, 61(2), 179-190. \doi{10.1057/jors.2008.144}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
#'   Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#' @seealso [drftks()], [drftpsi()], [drfthomog()] for one column.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' ref <- data.frame(age = rnorm(300, 35, 9),
#'                   charge = sample(c("assault", "theft", "drugs"), 300, TRUE))
#' cur <- data.frame(age = rnorm(300, 39, 9),
#'                   charge = sample(c("assault", "theft", "drugs"), 300, TRUE))
#' drfttab(ref, cur)
#' # how often the screens fire when nothing changed
#' drftcal(ref, n = 20)
#' try(drfttab(ref, data.frame(other = 1)))
#' @export
drfttab <- function(
  ref,
  cur,
  alpha = 0.01,
  psithr = 0.25,
  psiminn = 100L,
  bins = 10L,
  seed = 1L
) {
  fn <- "drfttab"
  if (!is.data.frame(ref) || !is.data.frame(cur)) {
    .ckstop(fn, "`ref` and `cur` must be data frames")
  }
  a <- .drtargs(alpha, psithr, psiminn, fn)
  cols <- intersect(names(ref), names(cur))
  if (!length(cols)) {
    .ckstop(fn, "`ref` and `cur` share no column")
  }
  rows <- lapply(cols, function(k) {
    .clas(fn, .drtcol(ref[[k]], cur[[k]], a, bins, seed))
  })
  out <- data.frame(
    column = cols,
    do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE)),
    stringsAsFactors = FALSE
  )
  structure(
    out,
    only = list(
      ref = setdiff(names(ref), cols),
      cur = setdiff(names(cur), cols)
    ),
    alpha = a[["alpha"]],
    psithr = a[["psithr"]],
    psiminn = a[["psiminn"]],
    class = c("drfttab", "data.frame")
  )
}

#' @rdname drfttab
#' @param data One table, known not to have drifted (one release).
#' @param n The number of random half-splits, from 1 to 1,000,000. Default `50`.
#' @export
drftcal <- function(
  data,
  n = 50L,
  alpha = 0.01,
  seed = 1L,
  psithr = 0.25,
  psiminn = 100L,
  bins = 10L
) {
  fn <- "drftcal"
  .drtcalck(data, n, seed, fn)
  m <- nrow(data)
  # each split has a seed of its own, drawn from `seed` by the kernel's
  # generator; its half is the rows of the m %/% 2 smallest of m uniforms
  # at that seed: the same rows in every language
  each <- floor(cunif(n, seed) * 2^52)
  hit <- lapply(seq_len(n), function(i) {
    k <- sort(order(cunif(m, each[i]))[seq_len(m %/% 2L)])
    r <- .clas(
      fn,
      drfttab(
        data[k, , drop = FALSE],
        data[-k, , drop = FALSE],
        alpha = alpha,
        psithr = psithr,
        psiminn = psiminn,
        bins = bins,
        seed = seed
      )
    )
    stats::setNames(!is.na(r[["flag"]]) & r[["flag"]], r[["column"]])
  })
  h <- do.call(rbind, hit)
  structure(
    list(
      columns = data.frame(
        column = colnames(h),
        far = unname(colMeans(h)),
        stringsAsFactors = FALSE
      ),
      anyflag = mean(rowSums(h) > 0),
      alpha = alpha,
      n = as.integer(n),
      alphafam = alpha / ncol(h)
    ),
    class = "drftcal"
  )
}

#' @export
print.drfttab <- function(x, ...) {
  f <- x[["flag"]]
  cat(
    "drfttab: ",
    nrow(x),
    " columns, ",
    sum(f, na.rm = TRUE),
    " flagged, ",
    sum(is.na(f)),
    " not testable (alpha ",
    format(attr(x, "alpha")),
    ", PSI above ",
    format(attr(x, "psithr")),
    ")\n",
    sep = ""
  )
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  d[["statistic"]] <- signif(d[["statistic"]], 4L)
  d[["p"]] <- signif(d[["p"]], 3L)
  d[["psi"]] <- signif(d[["psi"]], 3L)
  print(d[, names(d) != "note"], row.names = FALSE)
  o <- attr(x, "only")
  if (length(o[["ref"]])) {
    cat("only in `ref`:", toString(o[["ref"]]), "\n")
  }
  if (length(o[["cur"]])) {
    cat("only in `cur`:", toString(o[["cur"]]), "\n")
  }
  invisible(x)
}

#' @export
print.drftcal <- function(x, ...) {
  cat(
    "drftcal: ",
    x[["n"]],
    " half-splits of unchanged data at alpha ",
    format(x[["alpha"]]),
    "\nany column flagged on ",
    format(round(100 * x[["anyflag"]], 1)),
    "% of splits; per-column level for a family-wise ",
    format(x[["alpha"]]),
    ": ",
    format(signif(x[["alphafam"]], 3L)),
    "\n",
    sep = ""
  )
  d <- x[["columns"]]
  d <- d[d[["far"]] > 0, , drop = FALSE]
  if (nrow(d)) {
    print(d[order(-d[["far"]]), , drop = FALSE], row.names = FALSE)
  } else {
    cat("no column was flagged on any split\n")
  }
  invisible(x)
}

#' alpha, psithr and psiminn of drfttab() checked, as a list.
#' @noRd
.drtargs <- function(alpha, psithr, psiminn, fn) {
  one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one(alpha) || alpha <= 0 || alpha >= 1) {
    .ckstop(fn, "`alpha` must be one number in (0, 1)")
  }
  if (!one(psithr) || psithr <= 0) {
    .ckstop(fn, "`psithr` must be one positive number")
  }
  if (!one(psiminn) || psiminn < 1 || psiminn != floor(psiminn)) {
    .ckstop(fn, "`psiminn` must be a whole number of at least 1")
  }
  list(alpha = alpha, psithr = psithr, psiminn = psiminn)
}

#' One column of drfttab(): the row of the result for the reference values
#' x and the current values y.
#' @noRd
.drtcol <- function(x, y, a, bins, seed) {
  # a column with nothing but missing values has no kind of its own: it
  # takes the other side's
  void <- function(v) is.atomic(v) && all(is.na(v))
  if (void(x) && !void(y)) {
    x <- y[rep(NA_integer_, length(x))]
  } else if (void(y) && !void(x)) {
    y <- x[rep(NA_integer_, length(y))]
  } else if (void(x) && void(y)) {
    x <- as.character(x)
    y <- as.character(y)
  }
  num <- function(v) is.numeric(v) || inherits(v, c("Date", "POSIXt"))
  lab <- function(v) is.character(v) || is.factor(v) || is.logical(v)
  if (num(x) && num(y)) {
    return(.drtnum(as.numeric(x), as.numeric(y), a, bins))
  }
  if (lab(x) && lab(y)) {
    return(.drtlab(as.character(x), as.character(y), a, seed))
  }
  .drtrow(
    a,
    "other",
    "none",
    NA_real_,
    NA_real_,
    NA_real_,
    length(x),
    length(y),
    "not numbers on both sides nor labels on both sides"
  )
}

#' One row of drfttab(): the test, its statistic and p-value, the
#' population stability index, the counts, and the flag by the levels `a`.
#' @noRd
.drtrow <- function(a, type, test, st, p, psi, nx, ny, note = "") {
  flag <- if (is.na(p) && is.na(psi)) {
    NA
  } else {
    isTRUE(p < a[["alpha"]]) ||
      (isTRUE(psi > a[["psithr"]]) && min(nx, ny) >= a[["psiminn"]])
  }
  list(
    type = type,
    test = test,
    statistic = st,
    p = p,
    psi = psi,
    nref = nx,
    ncur = ny,
    flag = flag,
    note = note
  )
}

#' A column of numbers: the Kolmogorov-Smirnov test and the population
#' stability index of the finite values.
#' @noRd
.drtnum <- function(x, y, a, bins) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (!length(x) || !length(y)) {
    return(.drtrow(
      a,
      "numeric",
      "ks",
      NA_real_,
      NA_real_,
      NA_real_,
      length(x),
      length(y),
      "no values on one side"
    ))
  }
  k <- drftks(x, y)
  .drtrow(
    a,
    "numeric",
    "ks",
    k[["statistic"]],
    k[["p_value"]],
    drftpsi(x, y, bins = bins)[["psi"]],
    length(x),
    length(y)
  )
}

#' A column of labels: the test of homogeneity of the values present.
#' @noRd
.drtlab <- function(x, y, a, seed) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  if (!length(x) || !length(y)) {
    return(.drtrow(
      a,
      "label",
      "homogeneity",
      NA_real_,
      NA_real_,
      NA_real_,
      length(x),
      length(y),
      "no values on one side"
    ))
  }
  h <- drfthomog(x, y, seed = seed)
  .drtrow(
    a,
    "label",
    "homogeneity",
    h[["statistic"]],
    h[["p_value"]],
    NA_real_,
    length(x),
    length(y),
    if (is.na(h[["p_value"]])) attr(h, "method") else ""
  )
}

#' data, n and seed of drftcal() checked.
#' @noRd
.drtcalck <- function(data, n, seed, fn) {
  if (!is.data.frame(data) || nrow(data) < 4L) {
    .ckstop(fn, "`data` must be a data frame with at least four rows")
  }
  one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one(n) || n < 1 || n > 1e6 || n != floor(n)) {
    .ckstop(fn, "`n` must be a whole number from 1 to 1000000")
  }
  if (!one(seed) || seed < 0 || seed != floor(seed) || seed >= 2^53) {
    .ckstop(fn, "`seed` must be one whole number from 0, below 2^53")
  }
  invisible(NULL)
}
