# Tests of randomness of a sequence by its runs (Gibbons and Chakraborti
# 2011, ch. 3). The command line and the other languages compute the same
# in C++ (cli/jw6b.inc); the cases of dev/clref-wp6b.R hold them together.

#' Runs test of randomness: above and below, or up and down
#'
#' Tests whether a sequence in time order (daily counts of calls, the
#' order of cases on a docket, hits and misses of a patrol) is random,
#' by its number of runs. `"ab"` counts the runs of a sequence of two
#' kinds: the two values of `x`, or the values above and below `thr`
#' (by default the median); `"ud"` counts the runs up and down, the runs
#' of the signs of the successive differences. Too few runs point to
#' clustering or a trend, too many to alternation. The exact null
#' distribution is computed for every sample size, and the normal
#' approximation with a continuity correction is given beside it.
#'
#' @section Notation:
#' A sequence of \eqn{n} values in the order given. For `"ab"` each value
#' is of type 1 or type 2: the first or the second of the two sorted
#' values (levels, for a factor) of a two-valued `x`, or for numbers with
#' more than two values, \eqn{x_i < thr} (type 1) and \eqn{x_i > thr}
#' (type 2); values equal to `thr` are dropped, and \eqn{n_1}, \eqn{n_2}
#' and \eqn{n = n_1 + n_2} count what is left. A run is a maximal block of
#' consecutive values of one type; \eqn{R} is the number of runs. For
#' `"ud"`, \eqn{D_i = x_{i + 1} - x_i}{D_i = x[i+1] - x[i]}; zero
#' differences are dropped, \eqn{m} is the number of non-zero differences
#' plus one, and \eqn{R} the number of runs of equal signs among them.
#' \eqn{H_0}: every arrangement of the values is equally likely (for
#' `"ab"`: every arrangement of the \eqn{n_1} and \eqn{n_2} symbols; for
#' `"ud"`: every ordering of \eqn{m} distinct values).
#'
#' @section Exact null distribution:
#' Runs above and below (Gibbons and Chakraborti 2011, eq. 3.2.3; Wald and
#' Wolfowitz 1940, eqs. 7 and 8, p. 150), for \eqn{k \ge 1}{k >= 1}:
#' \deqn{P(R = 2k) = \frac{2 \binom{n_1 - 1}{k - 1}
#'   \binom{n_2 - 1}{k - 1}}{\binom{n}{n_1}}, \qquad
#'   P(R = 2k + 1) = \frac{\binom{n_1 - 1}{k} \binom{n_2 - 1}{k - 1} +
#'   \binom{n_1 - 1}{k - 1} \binom{n_2 - 1}{k}}{\binom{n}{n_1}},}{P(R = 2k)
#'   = 2 C(n1-1, k-1) C(n2-1, k-1) / C(n, n1),  P(R = 2k+1) = [C(n1-1, k)
#'   C(n2-1, k-1) + C(n1-1, k-1) C(n2-1, k)] / C(n, n1),}
#' with \eqn{\binom{a}{b} = 0}{C(a, b) = 0} for \eqn{b < 0} or
#' \eqn{b > a}; each term is formed as the exponential of a sum of
#' logarithms of binomial coefficients, \eqn{\log \binom{a}{b} =
#' \log\Gamma(a + 1) - \log\Gamma(b + 1) - \log\Gamma(a - b + 1)}{log C(a,
#' b) = lgamma(a+1) - lgamma(b+1) - lgamma(a-b+1)}, so that no factorial
#' overflows. Runs up and down: with \eqn{P_m(r)} the probability of
#' \eqn{r} runs among the \eqn{m - 1} signs of a random ordering of
#' \eqn{m} distinct values, \eqn{P_2(1) = 1} and
#' \deqn{P_m(r) = \frac{r P_{m-1}(r) + 2 P_{m-1}(r - 1) + (m - r)
#'   P_{m-1}(r - 2)}{m}, \quad r = 1, \dots, m - 1,}{P_m(r) = [r P_{m-1}(r)
#'   + 2 P_{m-1}(r-1) + (m - r) P_{m-1}(r-2)] / m,}
#' terms outside \eqn{1, \dots, m - 2}{1, ..., m - 2} being 0 (the recursion of
#' the counts
#' of permutations by their runs up and down, André 1884, divided by
#' \eqn{m!}{m!}); it takes \eqn{O(m^2)} operations.
#'
#' @section Tests:
#' `alt = "less"` (too few runs: clustering, trend) has the exact
#' \eqn{p = P(R \le r)}{p = P(R <= r)}, `"greater"` (too many runs:
#' alternation) \eqn{p = P(R \ge r)}{p = P(R >= r)}, and `"two"` (the
#' default) \eqn{p = \min\{1, 2 \min(P(R \le r), P(R \ge r))\}}{p =
#' min(1, 2 min(P(R <= r), P(R >= r)))}, \eqn{r} the observed runs. The
#' normal approximation uses the exact moments,
#' \deqn{E R = 1 + \frac{2 n_1 n_2}{n}, \qquad \mathrm{Var}\, R = \frac{2
#'   n_1 n_2 (2 n_1 n_2 - n)}{n^2 (n - 1)}}{E R = 1 + 2 n1 n2 / n, Var R =
#'   2 n1 n2 (2 n1 n2 - n) / (n^2 (n - 1))}
#' for `"ab"` (Gibbons and Chakraborti 2011, eq. 3.2.6, 3.2.8; Wald and
#' Wolfowitz 1940, eqs. 12 and 13, p. 151) and
#' \eqn{E R = (2m - 1)/3}{E R = (2m - 1) / 3}, \eqn{\mathrm{Var}\, R = (16 m
#' - 29) / 90}{Var R = (16 m - 29) / 90} for `"ud"` (Levene and Wolfowitz
#' 1944; exact for \eqn{m \ge 4}{m >= 4}, and 2/9 is used at \eqn{m =
#' 3}), with the continuity correction of eq. 3.2.11: \eqn{z_l = (r +
#' 0.5 - E R) / \mathrm{sd}}{z_l = (r + 0.5 - E R) / sd} and
#' \eqn{p_z = \Phi(z_l)}{pz = Phi(z_l)} for `"less"`, \eqn{z_g = (r - 0.5 -
#' E R) / \mathrm{sd}}{z_g = (r - 0.5 - E R) / sd} and \eqn{p_z = 1 -
#' \Phi(z_g)}{pz = 1 - Phi(z_g)} for `"greater"`, and \eqn{p_z = \min\{1, 2
#' \min(\Phi(z_l), 1 - \Phi(z_g))\}}{pz = min(1, 2 min(Phi(z_l), 1 -
#' Phi(z_g)))} for `"two"` (`z` is then \eqn{z_l} when \eqn{r < E R} and
#' \eqn{z_g} otherwise). The exact `p` is the one to report; `pz` is for
#' comparison with software that gives only the approximation
#' (`tseries::runs.test()` gives `"ab"` at the mean of a two-valued
#' factor without the continuity correction, so its p differs).
#'
#' @section Assumptions and edge cases:
#' The test needs only the order of the values. It has power against many
#' departures (trend, clustering, cycles) and is the best against none of
#' them; for a monotone trend a rank test of trend has more power. Values
#' equal to `thr` and zero differences carry no type and are dropped (the
#' convention of the book), which conditions on their positions. Missing
#' values are refused unless `narm = TRUE`, which drops them and joins
#' the values on each side. Type 1 and type 2 can be swapped without
#' changing \eqn{R} or its distribution.
#'
#' Reproduces Gibbons and Chakraborti (2011) Example 3.2.1 (R = 6, n1 =
#' 4, n2 = 6: exact P(R >= 6) = 0.5952, P(R = 6) = 0.2857, mean 5.8, sd
#' 1.424, normal 0.5835) and Example 3.4.1, p. 94 (13 annual counts,
#' R = 2 runs up and down; the book's left-tail critical value at the 0.01
#' level is R = 4, exact level P(R <= 4) = 0.0026, so R = 2 rejects).
#'
#' Errors: `x` not numbers, text, a factor or TRUE and FALSE; missing
#' values without `narm`; `thr` not one finite number, or given for `"ud"`
#' or for labels; labels of other than two kinds; one kind only after
#' dropping the values equal to `thr`; fewer than three values with
#' non-zero differences for `"ud"`.
#'
#' @param x The sequence in time order: numbers, or labels of two kinds
#'   (text, a factor, TRUE and FALSE).
#' @param thr `NULL`, or for numbers the value that splits them into below
#'   and above (`"ab"` only); `NULL` (the default) takes the median, or the
#'   two values
#'   themselves when `x` has only two.
#' @param type `"ab"` (runs above and below, the default) or `"ud"` (runs
#'   up and down; numbers only).
#' @param alt `"two"` (the default), `"less"` (too few runs) or
#'   `"greater"` (too many).
#' @param narm `TRUE` to drop missing values; `FALSE` (the default)
#'   refuses them.
#' @return An object of class `runtst`, a list: `stat` the runs \eqn{r};
#'   `n1`, `n2` (`NA` for `"ud"`) and `n` (\eqn{m} for `"ud"`); `lab`, the
#'   two kinds (`"below"`, `"above"` for numbers split at `thr`, `"down"`,
#'   `"up"` for `"ud"`); `thr`; `mean` and `sd`, the null moments of
#'   \eqn{R}; `z` and `pz`, the corrected normal deviate and its p-value;
#'   `p`, the exact p-value; `dist`, a data frame of the exact null
#'   distribution (`r`, `prob`); `type` and `alt`.
#' @references
#'   Gibbons, J. D. and Chakraborti, S. (2011). *Nonparametric Statistical
#'   Inference*, 5th ed. Chapman and Hall/CRC, Boca Raton. Chapter 3,
#'   sections 3.2 and 3.4, pp. 76-95.
#'
#'   Wald, A. and Wolfowitz, J. (1940). On a test whether two samples are
#'   from the same population. *The Annals of Mathematical Statistics*,
#'   11(2), 147-162. \doi{10.1214/aoms/1177731909}
#'
#'   Levene, H. and Wolfowitz, J. (1944). The covariance matrix of runs up
#'   and down. *The Annals of Mathematical Statistics*, 15(1), 58-69.
#'   \doi{10.1214/aoms/1177731314}
#' @seealso [rndtst()] for a randomisation test of two groups;
#'   [stpcp()] for change points in a series.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # above (A) or below (B) the usual high, ten days in a row
#' runtst(c("A", "A", "B", "A", "B", "B", "A", "A", "A", "B"),
#'        alt = "greater")
#' # a trend in yearly counts: runs up and down
#' runtst(c(12362, 12739, 13057, 13955, 14123, 15698, 17523, 18610,
#'          19842, 20310, 22500, 23080, 21916), type = "ud", alt = "less")
#' # daily calls about the median
#' set.seed(2)
#' runtst(rpois(60, 20))$p
#' try(runtst(c("a", "b", "c")))
#' @export
runtst <- function(x, thr = NULL, type = c("ab", "ud"),
                   alt = c("two", "less", "greater"), narm = FALSE) {
  fn <- "runtst"
  type <- .ckmarg("type", fn)
  alt <- .ckmarg("alt", fn)
  narm <- .ckflag(narm, "narm", fn)
  s <- .rtseq(x, thr, type, narm, fn)
  r <- 1 + sum(s$a[-1L] != s$a[-length(s$a)])
  .runtst2(thr, type, alt, s, r)
}

#' @export
print.runtst <- function(x, ...) {
  w <- if (x$type == "ab") "above and below" else "up and down"
  cat("runtst: runs ", w, ", ", x$alt, "-sided\n", sep = "")
  if (x$type == "ab") {
    cat(sprintf("  n1 = %g (%s), n2 = %g (%s)", x$n1, x$lab[1L], x$n2,
                x$lab[2L]))
    if (!is.na(x$thr)) cat(", split at", format(x$thr))
    cat("\n")
  } else {
    cat(sprintf("  m = %g values with non-zero differences\n", x$n))
  }
  cat(sprintf("  runs = %g, null mean %.4g, sd %.4g\n", x$stat, x$mean,
              x$sd))
  cat(sprintf("  exact p = %.4g; normal z = %.4g, p = %.4g\n", x$p, x$z,
              x$pz))
  invisible(x)
}

#' log C(a, b) from log-gamma, -Inf outside 0..a
#' @noRd
.rtlch <- function(a, b) {
  o <- rep(-Inf, max(length(a), length(b)))
  a <- rep_len(a, length(o))
  b <- rep_len(b, length(o))
  k <- b >= 0 & b <= a
  o[k] <- lgamma(a[k] + 1) - lgamma(b[k] + 1) - lgamma(a[k] - b[k] + 1)
  o
}

#' the exact distribution of the runs of n1 and n2 symbols
#' @noRd
.rtab <- function(n1, n2) {
  n <- n1 + n2
  r <- seq(2, 2 * min(n1, n2) + (n1 != n2))
  lt <- .rtlch(n, n1)
  k <- r %/% 2
  p <- ifelse(
    r %% 2 == 0,
    2 * exp(.rtlch(n1 - 1, k - 1) + .rtlch(n2 - 1, k - 1) - lt),
    exp(.rtlch(n1 - 1, k) + .rtlch(n2 - 1, k - 1) - lt) +
      exp(.rtlch(n1 - 1, k - 1) + .rtlch(n2 - 1, k) - lt)
  )
  data.frame(r = r, prob = p)
}

#' the exact distribution of the runs up and down of m values
#' @noRd
.rtud <- function(m) {
  p <- 1
  if (m > 2) {
    for (j in 3:m) {
      r <- seq_len(j - 1)
      a <- c(p, 0)
      b <- c(0, p)
      cc <- c(0, 0, p)[r]
      p <- (r * a + 2 * b + (j - r) * cc) / j
    }
  }
  data.frame(r = seq_len(m - 1), prob = p)
}

#' the sequence as types: a (logical, type 2 TRUE), n1, n2, lab, thr
#' @noRd
.rtseq <- function(x, thr, type, narm, fn) {
  ok <- is.atomic(x) && !is.null(x) &&
    (is.numeric(x) || is.character(x) || is.factor(x) || is.logical(x))
  if (!ok || !length(x)) {
    .ckstop(fn, "`x` must be numbers, text, a factor or TRUE and FALSE")
  }
  if (anyNA(x)) {
    if (!narm) {
      .ckstop(fn, "`x` has missing values: give `narm = TRUE` to drop them")
    }
    x <- x[!is.na(x)]
  }
  num <- is.numeric(x) && !is.factor(x)
  if (!is.null(thr)) {
    if (!num || type == "ud") {
      .ckstop(fn, "`thr` is only for numbers and `type = \"ab\"`")
    }
    thr <- .cknum(thr, "thr", fn)
  }
  if (type == "ud") {
    return(.rtudin(x, num, fn))
  }
  if (num && !all(is.finite(x))) .ckstop(fn, "`x` must be finite")
  u <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(x))
  if (num && is.null(thr) && length(u) > 2L) thr <- stats::median(x)
  if (!is.null(thr)) {
    x <- x[x != thr]
    a <- x > thr
    lab <- c("below", "above")
  } else {
    if (length(u) != 2L) {
      .ckstop(fn, "`x` must hold labels of two kinds, not %d", length(u))
    }
    a <- as.character(x) == as.character(u[2L])
    lab <- as.character(u)
  }
  n2 <- sum(a)
  n1 <- length(a) - n2
  if (n1 == 0 || n2 == 0) {
    .ckstop(fn, paste("`x` must hold both kinds of value (after dropping",
                      "those equal to `thr`)"))
  }
  list(a = a, n1 = n1, n2 = n2, lab = lab,
       thr = if (is.null(thr)) NA_real_ else thr)
}

#' runtst() from here on, split off to keep it short.
#' @noRd
.runtst2 <- function(thr, type, alt, s, r) {
  if (type == "ab") {
    n1 <- s$n1
    n2 <- s$n2
    n <- n1 + n2
    dist <- .rtab(n1, n2)
    mu <- 1 + 2 * n1 * n2 / n
    v <- 2 * n1 * n2 * (2 * n1 * n2 - n) / (n^2 * (n - 1))
  } else {
    n1 <- NA_real_
    n2 <- NA_real_
    n <- length(s$a) + 1
    dist <- .rtud(n)
    mu <- (2 * n - 1) / 3
    v <- if (n == 3) 2 / 9 else (16 * n - 29) / 90
  }
  sd <- sqrt(v)
  pl <- sum(dist$prob[dist$r <= r])
  pg <- sum(dist$prob[dist$r >= r])
  zl <- (r + 0.5 - mu) / sd
  zg <- (r - 0.5 - mu) / sd
  if (alt == "less") {
    p <- pl
    z <- zl
    pz <- stats::pnorm(zl)
  } else if (alt == "greater") {
    p <- pg
    z <- zg
    pz <- stats::pnorm(zg, lower.tail = FALSE)
  } else {
    p <- min(1, 2 * min(pl, pg))
    z <- if (r < mu) zl else zg
    pz <- min(1, 2 * min(stats::pnorm(zl), stats::pnorm(zg,
                                                         lower.tail = FALSE)))
  }
  structure(list(stat = r, n1 = n1, n2 = n2, n = n, lab = s$lab,
                 thr = s$thr, mean = mu, sd = sd, z = z, pz = pz, p = min(p, 1),
                 dist = dist, type = type, alt = alt), class = "runtst")
}

#' .rtseq() for type "ud": the signs of the non-zero differences.
#' @noRd
.rtudin <- function(x, num, fn) {
  if (!num) .ckstop(fn, "`type = \"ud\"` needs numbers")
  if (!all(is.finite(x))) .ckstop(fn, "`x` must be finite")
  d <- diff(x)
  d <- d[d != 0]
  if (length(d) < 2L) {
    .ckstop(fn, paste("`type = \"ud\"` needs at least three values",
                      "with non-zero differences"))
  }
  list(a = d > 0, n1 = NA, n2 = NA, lab = c("down", "up"), thr = NA_real_)
}
