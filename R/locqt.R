#' Location quotient
#'
#' Says which kinds of event are over-represented in which area (offence
#' types by neighbourhood, charges by court, bias types by division): the
#' share a type takes of an area's events, over the share it takes in the
#' reference, with an interval for each cell. A quotient above 1 says the
#' area has more of the type than its total would lead one to expect; it
#' says nothing of the area's volume or rate of crime (Brantingham and
#' Brantingham 1997).
#'
#' With \eqn{n_{ij}}{n_ij} the events of type \eqn{j} in area \eqn{i},
#' \eqn{n_{i\cdot}}{n_i.} and \eqn{n_{\cdot j}}{n_.j} the totals of the
#' area and of the type and \eqn{n} their total,
#' \deqn{LQ_{ij} = \frac{n_{ij} / n_{i\cdot}}{n_{\cdot j} / n} =
#'   \frac{n_{ij}}{E_{ij}}, \qquad E_{ij} = \frac{n_{i\cdot} n_{\cdot
#'   j}}{n}.}{LQ_ij = (n_ij / n_i.) / (n_.j / n) = n_ij / E_ij, E_ij = n_i.
#'   n_.j / n.}
#' With `ref` the reference share of type \eqn{j} is \eqn{r_j / \sum_k
#' r_k}{r_j / sum(r)} instead of \eqn{n_{\cdot j} / n}{n_.j / n} (the
#' province's mix of offences, say): \eqn{E_{ij} = n_{i\cdot} r_j / \sum_k
#' r_k}{E_ij = n_i. r_j / sum(r)}. With `pop` the quotient compares the
#' area's share of a type with its share of a denominator \eqn{p_i}
#' (residents, or an ambient population as in Andresen 2007), which is the
#' ratio of the area's rate to the rate of all areas:
#' \deqn{LQ_{ij} = \frac{n_{ij} / n_{\cdot j}}{p_i / \sum_k p_k} =
#'   \frac{n_{ij} / p_i}{n_{\cdot j} / \sum_k p_k}, \qquad E_{ij} =
#'   n_{\cdot j} \frac{p_i}{\sum_k p_k}.}{LQ_ij = (n_ij / n_.j) / (p_i /
#'   sum(p)) = (n_ij / p_i) / (n_.j / sum(p)), E_ij = n_.j p_i / sum(p).}
#'
#' The interval of `ci = "delta"` is \eqn{LQ \exp(\pm z s)}{LQ exp(+- z s)}
#' with \eqn{s^2} the variance of \eqn{\log LQ}{log LQ} by the delta
#' method. For a table of counts drawn as one multinomial sample, the
#' area's row being part of both totals,
#' \deqn{s_{ij}^2 = \frac{1}{n_{ij}} - \frac{1}{n_{i\cdot}} -
#'   \frac{1}{n_{\cdot j}} - \frac{1}{n} + \frac{2 n_{ij}}{n_{i\cdot}
#'   n_{\cdot j}},}{s_ij^2 = 1 / n_ij - 1 / n_i. - 1 / n_.j - 1 / n + 2
#'   n_ij / (n_i. n_.j),}
#' which is 0 for an area that is the whole table, whose quotient is 1
#' whatever the counts. (The form \eqn{1/n_{ij} - 1/n_{i\cdot} + 1/n_{\cdot
#' j} - 1/n}{1 / n_ij - 1 / n_i. + 1 / n_.j - 1 / n} sometimes given is
#' that of two independent samples; it is the one used with `ref` given as
#' counts, \eqn{1/n_{ij} - 1/n_{i\cdot} + 1/r_j - 1/\sum_k r_k}{1 / n_ij -
#' 1 / n_i. + 1 / r_j - 1 / sum(r)}, and with `ref` given as shares, taken
#' as known, \eqn{s^2 = 1/n_{ij} - 1/n_{i\cdot}}{s^2 = 1 / n_ij - 1 /
#' n_i.}.) With `pop`, the counts of a type being independent Poisson
#' counts and the denominators known, \eqn{s^2 = 1/n_{ij} - 1/n_{\cdot
#' j}}{s^2 = 1 / n_ij - 1 / n_.j}. A cell of 0 has quotient 0, lower limit
#' 0 and the upper limit \eqn{-\log(\alpha / 2) / E_{ij}}{-log(alpha / 2) /
#' E_ij}, the exact Poisson limit for a count of 0 (3.69 over the expected
#' count at 95 per cent).
#'
#' `ci = "exact"` gives the Clopper-Pearson interval of the binomial share
#' behind the quotient, divided by the reference share taken as known: the
#' share \eqn{n_{ij} / n_{i\cdot}}{n_ij / n_i.} of the area's events, or
#' with `pop` the share \eqn{n_{ij} / n_{\cdot j}}{n_ij / n_.j} of the
#' type's events (exact for Poisson counts given the type's total). It
#' holds its level for small counts where the delta interval does not, and
#' without `pop` or `ref` it ignores the sampling error of the reference
#' share, which matters only for an area that is a large part of the
#' whole. `small` marks the cells with an expected count below 5, where the
#' delta interval should not be trusted.
#'
#' Missing values: an event whose `area` or `type` is missing is left out
#' and counted in `miss`; a table or a weight with a missing value is
#' refused. An area or a type without events has no quotient (`NA`).
#' Weights that are not whole numbers are allowed, but the intervals are
#' those of counts.
#'
#' Errors: `area` not labels or a numeric table of two dimensions; `type`
#' or `w` of another length; a count below 0 or not finite; no events;
#' `ref` or `pop` not one positive number per type or area, or both given;
#' `ci` not one of the two; `level` outside (0, 1).
#'
#' @section Setting and notation:
#' Areas \eqn{i}, types \eqn{j}, counts \eqn{n_{ij}}{n_ij} (rows weighted by
#' `w`), margins \eqn{n_{i\cdot}}{n_i.}, \eqn{n_{\cdot j}}{n_.j}, total
#' \eqn{n}, reference \eqn{r_j}, denominators \eqn{p_i}, expected
#' \eqn{E_{ij}}{E_ij}, \eqn{z = z_{(1 + \mathrm{level})/2}}{z = qnorm((1 +
#' level) / 2)}.
#'
#' @section Algorithm:
#' The table of counts, then closed forms for every cell.
#'
#' @section Assumptions:
#' The delta interval assumes one multinomial sample of events (or
#' independent samples with `ref` as counts) and is large-sample; events
#' recorded, not events that happened.
#'
#' @param area The area of each event (numbers, text or a factor), or,
#'   with `type` left out, the table of areas (rows) by types (columns): a
#'   numeric matrix, a 2-d table or a data frame of numeric columns, with
#'   counts from 0.
#' @param type `NULL` (the default) when `area` is a table, or the type
#'   of each event: labels, one per value of
#'   `area`.
#' @param w `NULL` (each row one event), or the count of each row of
#'   `area` and `type`: numbers from 0.
#' @param ref `NULL`, or the reference of each type: positive counts of an
#'   independent reference population (their sampling error enters the
#'   delta interval), or shares that sum to 1 (taken as known). Named
#'   values are matched to the types by name, others are in the order of
#'   the types (sorted labels, or the columns of the table).
#' @param pop `NULL`, or the denominator of each area (its population):
#'   positive numbers, matched to the areas as `ref` is to the types.
#' @param ci `"delta"` (the default) or `"exact"`.
#' @inheritParams ppmlfe
#' @return A list of class `locqt`: `tab`, a data frame with a row for each
#'   area and type, areas first (`area`, `type`, `n`, `expd` the expected
#'   count, `lq`, `se` the standard error of the log quotient, `lo`, `hi`
#'   and `small`); `lq` and `n`, the matrices of quotients and counts,
#'   areas by types; `miss`, the events left out for a missing label;
#'   `base` (`"table"`, `"ref"` or `"pop"`); `ci` and `level`.
#' @references
#'   Brantingham, P. L. and Brantingham, P. J. (1997). Mapping crime for
#'   analytic purposes: location quotients, counts and rates. In D.
#'   Weisburd and T. McEwen (eds), *Crime Mapping and Crime Prevention*,
#'   Crime Prevention Studies 8, 263-288. Criminal Justice Press, Monsey, NY.
#'
#'   Andresen, M. A. (2007). Location quotients, ambient populations, and
#'   the spatial analysis of crime in Vancouver, Canada. *Environment and
#'   Planning A*, 39(10), 2423-2444. \doi{10.1068/a38187}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial. *Biometrika*,
#'   26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#' @seealso [catcor()] for the correlation of types across areas,
#'   [dissix()] for the unevenness of two groups over areas, [cconc()] for
#'   the concentration of events in places.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' m <- matrix(c(30, 10, 5, 20, 40, 15, 10, 10, 60), 3, byrow = TRUE,
#'             dimnames = list(c("A", "B", "C"),
#'                             c("theft", "assault", "burglary")))
#' q <- locqt(m)
#' q
#' q$tab[q$tab$lo > 1, c("area", "type", "lq", "lo", "hi")]
#' # one row per event, and rates against the areas' populations
#' ev <- data.frame(area = rep(c("A", "B", "C"), c(45, 75, 80)),
#'                  type = rep(rep(colnames(m), 3), t(m)))
#' locqt(ev$area, ev$type, pop = c(A = 1000, B = 3000, C = 2500))$lq
#' op <- par(no.readonly = TRUE)
#' plot(q)
#' par(op)
#' @export
locqt <- function(area, type = NULL, w = NULL, ref = NULL, pop = NULL,
                  ci = c("delta", "exact"), level = 0.95) {
  fn <- "locqt"
  ci <- .ckmarg("ci", fn)
  .eblev(level, fn)
  if (!is.null(ref) && !is.null(pop)) {
    .ckstop(fn, "give `ref` or `pop`, not both")
  }
  m <- if (is.null(type)) .lqmat(area, w, fn) else .lqcnt(area, type, w, fn)
  n <- m[["n"]]
  if (sum(n) <= 0) .ckstop(fn, "there are no events")
  b <- .lqbase(n, ref, pop, fn)
  a <- 1 - level
  lq <- n / b[["e"]]
  lq[!is.finite(lq)] <- NA_real_
  s <- sqrt(pmax(b[["v"]], 0))
  s[is.na(lq) | n == 0] <- NA_real_
  z <- stats::qnorm(1 - a / 2)
  if (ci == "delta") {
    lo <- lq * exp(-z * s)
    hi <- lq * exp(z * s)
    zero <- !is.na(lq) & n == 0
    lo[zero] <- 0
    hi[zero] <- -log(a / 2) / b[["e"]][zero]
  } else {
    lo <- .lqcp(n, b[["tot"]], a / 2, FALSE) / b[["q"]]
    hi <- .lqcp(n, b[["tot"]], a / 2, TRUE) / b[["q"]]
    lo[is.na(lq)] <- NA_real_
    hi[is.na(lq)] <- NA_real_
  }
  dimnames(lq) <- dimnames(n)
  rn <- rownames(n)
  cn <- colnames(n)
  rc <- function(x) as.vector(t(x))
  tab <- data.frame(
    area = rep(rn, each = length(cn)), type = rep(cn, length(rn)),
    n = rc(n), expd = rc(b[["e"]]), lq = rc(lq), se = rc(s), lo = rc(lo),
    hi = rc(hi), small = rc(b[["e"]]) < 5, stringsAsFactors = FALSE
  )
  structure(
    list(tab = tab, lq = lq, n = n, miss = m[["miss"]], base = b[["base"]],
         ci = ci, level = level),
    class = "locqt"
  )
}

#' @export
print.locqt <- function(x, ...) {
  d <- dim(x[["lq"]])
  cat("locqt: ", d[1L], " areas by ", d[2L], " types, ",
      format(sum(x[["n"]])), " events",
      switch(x[["base"]], ref = "; reference shares from `ref`",
             pop = "; against the areas' shares of `pop`", ""),
      "\n", sep = "")
  if (x[["miss"]] > 0) {
    cat(format(x[["miss"]]), " events left out for a missing label\n",
        sep = "")
  }
  print(round(x[["lq"]], 3))
  t <- x[["tab"]]
  cat(sum(t[["lo"]] > 1, na.rm = TRUE), " cells above 1 and ",
      sum(t[["hi"]] < 1, na.rm = TRUE), " below at the ",
      format(100 * x[["level"]]), "% level (", x[["ci"]], " intervals); ",
      sum(t[["small"]]), " with an expected count below 5\n", sep = "")
  invisible(x)
}

#' @rdname locqt
#' @param x A `locqt` result.
#' @param ... Passed to [graphics::image()].
#' @inheritParams plotlrnz
#' @details The plot is a heat map of the base-2 log quotients (areas
#'   down, types
#'   across), each cell labelled with its quotient, and returns what it drew.
#' @export
plot.locqt <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "locqt", "lq")
  q <- x[["lq"]]
  l <- log2(q)
  l[!is.finite(l)] <- NA_real_
  .pmat(l, .pmain(main, "Location quotient"), "Type", "", div = TRUE,
        lab = round(q, 2), pal = pal, ...)
}

#' The table of areas by types given as a matrix, a 2-d table or a data
#' frame of numeric columns: counts from 0, with names for both margins.
#' @noRd
.lqmat <- function(x, w, fn) {
  if (!is.null(w)) {
    .ckstop(fn, "`w` goes with `type`: a table holds its own counts")
  }
  if (is.data.frame(x)) {
    if (!length(x) || !all(vapply(x, is.numeric, NA))) {
      .ckstop(fn, "`area` as a data frame must hold numeric columns only")
    }
    x <- as.matrix(x)
  }
  if (!is.numeric(x) || length(dim(x)) != 2L) {
    .ckstop(fn, paste("`area` must be a table of areas by types (a",
                      "numeric matrix), or labels with `type`"))
  }
  dn <- dimnames(x)
  n <- .cknum(unclass(x), "area", fn, scalar = FALSE, min = 0)
  n <- matrix(n, nrow(x), ncol(x))
  rn <- if (is.null(dn[[1L]])) seq_len(nrow(n)) else dn[[1L]]
  cn <- if (is.null(dn[[2L]])) seq_len(ncol(n)) else dn[[2L]]
  dimnames(n) <- list(as.character(rn), as.character(cn))
  list(n = n, miss = 0)
}

#' The table of areas by types counted from one row per event (or per
#' cell with the count `w`); rows with a missing label are left out.
#' @noRd
.lqcnt <- function(area, type, w, fn) {
  k <- length(area)
  if (length(type) != k) {
    .ckstop(fn, "`type` must have one label per value of `area`, %d", k)
  }
  w <- if (is.null(w)) {
    rep(1, k)
  } else {
    .cknum(w, "w", fn, scalar = FALSE, min = 0)
  }
  if (length(w) != k) {
    .ckstop(fn, "`w` must have one count per value of `area`, %d", k)
  }
  ok <- !(is.na(area) | is.na(type))
  if (!any(ok)) .ckstop(fn, "there are no events")
  a <- .eblab(area[ok], "area", fn)
  b <- .eblab(type[ok], "type", fn)
  n <- matrix(0, length(a[["lev"]]), length(b[["lev"]]),
              dimnames = list(a[["lev"]], b[["lev"]]))
  s <- rowsum(w[ok], a[["code"]] + nrow(n) * (b[["code"]] - 1))
  n[as.numeric(rownames(s))] <- s[, 1L]
  list(n = n, miss = sum(w[!ok]))
}

#' One positive number per label of `lev`, matched by name when named.
#' @noRd
.lqper <- function(v, lev, what, of, fn) {
  nm <- names(v)
  v <- .cknum(v, what, fn, scalar = FALSE, positive = TRUE)
  if (!is.null(nm)) {
    i <- match(lev, nm)
    if (anyNA(i)) {
      .ckstop(fn, "`%s` has no value for %s", what, lev[is.na(i)][1L])
    }
    return(as.vector(v)[i])
  }
  if (length(v) != length(lev)) {
    .ckstop(fn, "`%s` must have one value per %s, %d", what, of,
            length(lev))
  }
  as.vector(v)
}

#' The expected counts e, the variance v of the log quotient, and for the
#' exact interval the binomial total tot and the reference share q.
#' @noRd
.lqbase <- function(n, ref, pop, fn) {
  ri <- rowSums(n)
  cj <- colSums(n)
  tot <- sum(n)
  rr <- matrix(ri, nrow(n), ncol(n))
  cc <- matrix(cj, nrow(n), ncol(n), byrow = TRUE)
  if (!is.null(pop)) {
    p <- .lqper(pop, rownames(n), "pop", "area", fn)
    q <- matrix(p / sum(p), nrow(n), ncol(n))
    return(list(e = cc * q, v = 1 / n - 1 / cc, tot = cc, q = q,
                base = "pop"))
  }
  if (!is.null(ref)) {
    r <- .lqper(ref, colnames(n), "ref", "type", fn)
    # shares that sum to 1 are taken as known
    known <- all(r <= 1) && sum(r) <= 1 + 1e-8
    q <- matrix(r / sum(r), nrow(n), ncol(n), byrow = TRUE)
    vr <- if (known) 0 * r else 1 / r - 1 / sum(r)
    v <- 1 / n - 1 / rr + matrix(vr, nrow(n), ncol(n), byrow = TRUE)
    return(list(e = rr * q, v = v, tot = rr, q = q, base = "ref"))
  }
  q <- cc / tot
  v <- 1 / n - 1 / rr - 1 / cc - 1 / tot + 2 * n / (rr * cc)
  list(e = rr * q, v = v, tot = rr, q = q, base = "table")
}

#' A Clopper-Pearson limit of the share x / m at tail area a (the upper
#' one with `up`); NA where the total is 0.
#' @noRd
.lqcp <- function(x, m, a, up) {
  r <- x
  r[] <- NA_real_
  ok <- m > 0
  if (up) {
    r[ok] <- 1
    k <- ok & x < m
    r[k] <- stats::qbeta(1 - a, x[k] + 1, m[k] - x[k])
  } else {
    r[ok] <- 0
    k <- ok & x > 0
    r[k] <- stats::qbeta(a, x[k], m[k] - x[k] + 1)
  }
  r
}
