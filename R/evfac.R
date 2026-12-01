# Evidence factors: independent tests of one null hypothesis from one
# observational study, combined (Rosenbaum 2010, 2020 ch. 20). The command
# line and the other languages compute the same in C++ (cli/jw6b.inc).

#' Evidence factors: combine independent tests, with partial-rank factors
#'
#' An observational study has evidence factors when it gives two or more
#' tests of the same null hypothesis of no effect that are independent
#' under that null and open to different biases: tannery workers against
#' controls and, among the workers, high against low exposure; a
#' treated-minus-control difference and its rise with dose. `evfac()`
#' combines the P-values (or the upper bounds on P-values of a
#' sensitivity analysis at chosen biases \eqn{\Gamma}{Gamma}) of the
#' factors by the truncated product of Zaykin et al. (2002), Fisher's
#' method at `trunc = 1`, over every combination of the biases given, and
#' reads the result by closed testing (Karmakar et al. 2019). Given `y`,
#' blocks of individuals in ordered groups, it first forms the factors
#' itself: Renyi's partial ranks, as stratified Wilcoxon rank sum tests.
#'
#' @section Notation:
#' \eqn{K \ge 2}{K >= 2} factors with P-values (or bounds)
#' \eqn{p_1, \dots, p_K}{p_1, ..., p_K}; for a sensitivity analysis, factor
#' \eqn{k} has a bound \eqn{p_k(\Gamma_k)}{p_k(Gamma_k)} at each bias
#' \eqn{\Gamma_k}{Gamma_k} listed (the names of the vector of `p` for that
#' factor). The null hypothesis \eqn{H_0} is the same for every factor;
#' under \eqn{H_0} the factors' P-values are independent (exactly for
#' partial ranks in a randomised block design, Rosenbaum 2020, sec. 20.2.4;
#' the bounds of a sensitivity analysis combine as if independent, Prop. 20.2).
#'
#' @section Combination:
#' With \eqn{\tau}{tau} = `trunc`, \eqn{W = \prod_{k: p_k \le \tau}
#' p_k}{W = prod of the p_k <= tau} (\eqn{W = 1} when none is), the
#' truncated product P-value is the exact
#' \eqn{P(W \le w)}{P(W <= w)} for \eqn{K} independent uniforms (Zaykin et
#' al. 2002, eq. 1):
#' \deqn{P(W \le w) = \sum_{k = 1}^{K} \binom{K}{k} (1 - \tau)^{K - k}
#'   \begin{cases} w \sum_{s = 0}^{k - 1} \frac{(k \log\tau - \log w)^s}{s!}
#'   & w \le \tau^k \\ \tau^k & w > \tau^k \end{cases}}{P(W <= w) =
#'   sum_k C(K, k) (1 - tau)^(K - k) [w sum_{s < k} (k log(tau) - log(w))^s
#'   / s! if w <= tau^k, else tau^k]}
#' and 1 when no \eqn{p_k \le \tau}{p_k <= tau}. At \eqn{\tau = 1}{tau = 1} only
#' \eqn{k = K} remains: Fisher's \eqn{w \sum_{s < K} (-\log w)^s / s!}{w
#' sum_{s < K} (-log w)^s / s!}, the tail of \eqn{-2 \log W}{-2 log W} on
#' \eqn{\chi^2_{2K}}{chi-square on 2K df}. Each term is formed as
#' \eqn{\exp(\log w + s \log q - \log s!)}{exp(log w + s log q - lgamma(s +
#' 1))}, so a tiny \eqn{w} does not underflow; a \eqn{p_k = 0} gives 0.
#' Truncation (\eqn{\tau}{tau} 0.1 or 0.2) gives more power in sensitivity
#' analyses, where a bound near 1 would dilute Fisher's product (Hsu et
#' al. 2013). Closed testing (Karmakar et al. 2019): at a combination of
#' biases, \eqn{H_0} is rejected at level \eqn{\alpha}{alpha} when the
#' combined P-value is at most \eqn{\alpha}{alpha}, and the rejection is
#' corroborated by each factor whose own P-value is at most
#' \eqn{\alpha}{alpha}. For \eqn{K = 2} this controls the family-wise
#' error of the three statements; for \eqn{K > 2} the corroboration given
#' here is that of the marginal tests and does not run the full closed
#' procedure over subsets.
#'
#' @section Partial-rank factors from `y`:
#' `y` has one row per block \eqn{b = 1, \dots, B}{b = 1..B} and one
#' column per group, ordered from the most exposed (column 1) to the
#' control (column \eqn{J}). Factor \eqn{j = J, J - 1, \dots, 2}{j = J,
#' ..., 2} compares group \eqn{j} with groups \eqn{1, \dots, j}{1..j}: in
#' each block, \eqn{a_{b1}, \dots, a_{bj}}{a_b1..a_bj} are the ranks of
#' \eqn{y_{b1}, \dots, y_{bj}}{y_b1..y_bj} (mid-ranks on ties) and the
#' statistic is \eqn{T_j = \sum_b a_{bj}}{T_j = sum_b a_bj}, the
#' stratified Wilcoxon rank sum of group \eqn{j} among the first \eqn{j}.
#' Under random assignment within blocks,
#' \deqn{E T_j = \sum_b \bar a_b, \qquad \mathrm{Var}\, T_j = \sum_b
#'   \frac{1}{j} \sum_{i = 1}^{j} (a_{bi} - \bar a_b)^2,}{E T_j = sum_b
#'   abar_b, Var T_j = sum_b (1/j) sum_i (a_bi - abar_b)^2,}
#' \eqn{\bar a_b = (j + 1)/2}{abar_b = (j + 1) / 2} without ties, and
#' \eqn{p_j = \Phi((T_j - E T_j)/\sqrt{\mathrm{Var}\, T_j})}{p_j = Phi((T_j
#' - E T_j) / sqrt(Var T_j))} for `alt = "less"` (the later group lower;
#' \eqn{1 - \Phi}{1 - Phi} for `"greater"`), the normal approximation
#' Rosenbaum uses. The \eqn{J - 1} statistics are independent under
#' \eqn{H_0} in a randomised block design (Renyi's partial ranks). These
#' are randomisation tests (\eqn{\Gamma = 1}{Gamma = 1}); the sensitivity
#' bounds at \eqn{\Gamma > 1}{Gamma > 1} of each factor come from a
#' sensitivity analysis of that test (see [rswp()] for paired data) and
#' are given back through `p`. Exact null distributions are not computed.
#'
#' @section Assumptions:
#' The combination is valid when the factors are independent (or, for
#' bounds, satisfy Proposition 20.2) under the same \eqn{H_0}; factors
#' chosen after seeing several tests, or tests sharing a bias, are not
#' evidence factors and the combined P-value then means nothing. A small
#' combined P-value says that biases of the sizes given in every factor
#' together do not explain the association; it does not measure the effect.
#'
#' Reproduces Rosenbaum (2020) section 20.2.4 (Fisher's method on
#' 1.134e-8 and 0.00174 gives 5.07e-10; the tannery moments 60, 20 and
#' 45, 7.5), section 20.2.6 (0.0505 and 0.0601: 0.0206 by Fisher, 0.012
#' truncated at 0.1) and Table 20.4 (the truncated products at 0.1 of the
#' U-statistic and crosscut bounds).
#'
#' Errors: neither or both of `p` and `y`; `p` not one P-value per factor
#' or a list of two or more vectors of numbers from 0 to 1; `y` not a
#' numeric matrix of three or more columns and one or more rows, or with
#' missing values without `narm`; `trunc` not above 0 up to 1; `alpha` not
#' between 0 and 1; `alt` not one of the two.
#'
#' @param p `NULL`, or the P-values: a vector of one value per factor, or a
#'   list of one vector per factor, its values the bounds at the biases
#'   named by its names (in the order given).
#' @param y `NULL`, or a numeric matrix (or data frame) of blocks (rows)
#'   by groups (columns), from the most exposed group to the control.
#' @param trunc The truncation point \eqn{\tau}{tau}: a number above 0 up
#'   to 1; 1 (the default) is Fisher's method.
#' @param alpha The level of the closed test. Default `0.05`.
#' @param alt For `y`: `"less"` (each later group lower, the default) or
#'   `"greater"`.
#' @param narm `TRUE` to drop blocks of `y` with a missing value. Default
#'   `FALSE`.
#' @return An object of class `evfac`, a list: `fac`, a data frame of the
#'   partial-rank factors (`fac`, `stat`, `mean`, `var`, `z`, `p`; `NULL`
#'   when `p` is given); `grid`, a data frame with one row per combination
#'   of the biases (the first factor varying fastest): `g1`, ..., the bias
#'   labels, `p1`, ..., the factors' P-values, `comb`, the combined
#'   P-value, `rej` (`comb <= alpha`) and `corr`, the corroborating
#'   factors (their numbers, comma separated; `""` for none); `tab`, for
#'   two factors, the matrix of `comb` (rows the first factor's biases,
#'   columns the second's), else `NULL`; `trunc` and `alpha`.
#' @references
#'   Rosenbaum, P. R. (2020). *Design of Observational Studies*, 2nd ed.
#'   Springer, Cham. Chapter 20, pp. 415-445.
#'   \doi{10.1007/978-3-030-46405-9}
#'
#'   Rosenbaum, P. R. (2010). Evidence factors in observational studies.
#'   *Biometrika*, 97(2), 333-345. \doi{10.1093/biomet/asq019}
#'
#'   Zaykin, D. V., Zhivotovsky, L. A., Westfall, P. H. and Weir, B. S.
#'   (2002). Truncated product method for combining P-values. *Genetic
#'   Epidemiology*, 22(2), 170-185. \doi{10.1002/gepi.0042}
#'
#'   Hsu, J. Y., Small, D. S. and Rosenbaum, P. R. (2013). Effect
#'   modification and design sensitivity in observational studies.
#'   *Journal of the American Statistical Association*, 108(501), 135-148.
#'   \doi{10.1080/01621459.2012.742018}
#'
#'   Karmakar, B., French, B. and Small, D. S. (2019). Integrating the
#'   evidence from evidence factors in observational studies.
#'   *Biometrika*, 106(2), 353-367. \doi{10.1093/biomet/asz003}
#'
#'   Zubizarreta, J. R., Stuart, E. A., Small, D. S. and Rosenbaum, P. R.
#'   (eds.) (2023). *Handbook of Matching and Weighting Adjustments for
#'   Causal Inference*. Chapman and Hall/CRC. Chapter 26, Evidence factors,
#'   pp. 583 ff. ISBN 978-0-367-60952-8.
#' @seealso [rswp()] for the sensitivity bound of a paired comparison,
#'   [smdbal()] for balance.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # two factors, each a sensitivity analysis at three biases
#' f <- evfac(list(c(`1` = 0.0001, `3` = 0.0136, `3.5` = 0.0304),
#'                 c(`1` = 0.0022, `1.4` = 0.0214, `1.8` = 0.0781)),
#'            trunc = 0.1)
#' f$tab
#' # blocks of three: tannery, finishing, control
#' set.seed(1)
#' y <- cbind(e1 = rexp(30, 1 / 5), e2 = rexp(30, 1 / 3), c = rexp(30))
#' evfac(y = y)$fac
#' try(evfac(c(0.2, 1.5)))
#' @export
evfac <- function(p = NULL, y = NULL, trunc = 1, alpha = 0.05,
                  alt = c("less", "greater"), narm = FALSE) {
  fn <- "evfac"
  alt <- .ckmarg("alt", fn)
  narm <- .ckflag(narm, "narm", fn)
  if (is.null(p) == is.null(y)) .ckstop(fn, "give one of `p` and `y`")
  trunc <- .cknum(trunc, "trunc", fn, min = 0, max = 1)
  if (trunc == 0) .ckstop(fn, "`trunc` must be above 0")
  alpha <- .cknum(alpha, "alpha", fn, min = 0, max = 1)
  fac <- NULL
  if (!is.null(y)) {
    fac <- .efrank(y, alt, narm, fn)
    p <- as.list(fac$p)
  } else {
    p <- .efp(p, fn)
  }
  g <- lapply(p, function(v) {
    if (is.null(names(v))) as.character(seq_along(v)) else names(v)
  })
  k <- length(p)
  ix <- expand.grid(lapply(p, seq_along), KEEP.OUT.ATTRS = FALSE)
  pm <- vapply(seq_len(k), function(j) p[[j]][ix[[j]]], numeric(nrow(ix)))
  pm <- matrix(pm, nrow(ix))
  comb <- apply(pm, 1L, .eftpm, tau = trunc)
  gl <- lapply(seq_len(k), function(j) g[[j]][ix[[j]]])
  names(gl) <- paste0("g", seq_len(k))
  pl <- as.data.frame(pm)
  names(pl) <- paste0("p", seq_len(k))
  corr <- apply(pm <= alpha, 1L, function(r) paste(which(r), collapse = ","))
  grid <- data.frame(gl, pl, comb = comb, rej = comb <= alpha, corr = corr,
                     stringsAsFactors = FALSE)
  tab <- if (k == 2L) {
    matrix(comb, length(p[[1L]]), dimnames = list(g[[1L]], g[[2L]]))
  }
  structure(list(fac = fac, grid = grid, tab = tab, trunc = trunc,
                 alpha = alpha), class = "evfac")
}

#' @export
print.evfac <- function(x, ...) {
  cat("evfac: ", ncol(x$grid) %/% 2L - 1L, " factors, ",
      if (x$trunc == 1) "Fisher's method" else
        paste("truncated product at", format(x$trunc)), "\n", sep = "")
  if (!is.null(x$fac)) print(x$fac, row.names = FALSE)
  if (!is.null(x$tab)) print(round(x$tab, 4)) else
    print(x$grid, row.names = FALSE)
  invisible(x)
}

#' @export
plot.evfac <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "evfac", "grid")
  if (!is.null(x$tab)) {
    mn <- .pmain(main, "Combined P-value by bias in each factor")
    return(.pmat(x$tab, mn, "Bias in factor 2", "Bias in factor 1",
                 pal = pal, ...))
  }
  g <- x$grid
  k <- (ncol(g) - 3L) %/% 2L
  v <- c(unlist(g[1L, paste0("p", seq_len(k))]), g$comb[1L])
  .pbars(v, c(paste("factor", seq_len(k)), "combined"),
         .pmain(main, "P-values of the factors and combined"), "P-value",
         col = col, pal = pal, ref = x$alpha, ...)
}

#' the truncated product P-value of p at tau (Zaykin et al. 2002)
#' @noRd
.eftpm <- function(p, tau) {
  inc <- p[p <= tau]
  if (!length(inc)) return(1)
  if (any(inc == 0)) return(0)
  k <- length(p)
  lw <- sum(log(inc))
  tot <- 0
  for (j in seq_len(k)) {
    cf <- choose(k, j) * (1 - tau)^(k - j)
    if (lw <= j * log(tau)) {
      q <- j * log(tau) - lw
      s <- seq_len(j) - 1
      tm <- exp(lw + ifelse(s == 0, 0, s * log(q)) - lgamma(s + 1))
      tot <- tot + cf * sum(tm)
    } else {
      tot <- tot + cf * tau^j
    }
  }
  min(1, tot)
}

#' p as a list of vectors of P-values
#' @noRd
.efp <- function(p, fn) {
  ok <- function(v) {
    is.numeric(v) && is.null(dim(v)) && length(v) >= 1L && !anyNA(v) &&
      all(v >= 0 & v <= 1)
  }
  if (is.list(p) && !is.data.frame(p)) {
    if (length(p) < 2L || !all(vapply(p, ok, NA))) {
      .ckstop(fn, paste("`p` must be a list of two or more vectors of",
                        "P-values from 0 to 1"))
    }
    return(lapply(p, function(v) stats::setNames(as.numeric(v), names(v))))
  }
  if (!ok(p) || length(p) < 2L) {
    .ckstop(fn, "`p` must be two or more P-values from 0 to 1")
  }
  as.list(as.numeric(p))
}

#' the partial-rank factors of y (blocks by groups)
#' @noRd
.efrank <- function(y, alt, narm, fn) {
  if (is.data.frame(y)) y <- as.matrix(y)
  if (!is.matrix(y) || !is.numeric(y) || ncol(y) < 3L || nrow(y) < 1L) {
    .ckstop(fn, paste("`y` must be a numeric matrix of blocks by three or",
                      "more groups"))
  }
  bad <- !stats::complete.cases(y)
  if (any(bad)) {
    if (!narm) {
      .ckstop(fn, "`y` has missing values: give `narm = TRUE` to drop blocks")
    }
    y <- y[!bad, , drop = FALSE]
    if (!nrow(y)) .ckstop(fn, "`y` has no complete block")
  }
  if (!all(is.finite(y))) .ckstop(fn, "`y` must be finite")
  nm <- colnames(y)
  if (is.null(nm)) nm <- paste0("g", seq_len(ncol(y)))
  out <- lapply(rev(seq(2L, ncol(y))), function(j) {
    a <- t(apply(y[, seq_len(j), drop = FALSE], 1L, rank))
    am <- rowMeans(a)
    st <- sum(a[, j])
    m <- sum(am)
    v <- sum(rowSums((a - am)^2) / j)
    z <- (st - m) / sqrt(v)
    data.frame(fac = paste0(nm[j], " vs ", nm[1L], "..", nm[j]), stat = st,
               mean = m, var = v, z = z,
               p = stats::pnorm(z, lower.tail = alt == "less"),
               stringsAsFactors = FALSE)
  })
  r <- do.call(rbind, out)
  if (any(r$var == 0)) {
    .ckstop(fn, "a factor has no variance: every block is tied")
  }
  r
}
