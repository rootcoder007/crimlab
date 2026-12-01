#' Directly standardised rates from a survey
#'
#' Rates, proportions or means standardised to a fixed distribution of a
#' standardising variable (age bands, say), by group, with standard errors
#' that respect the design (linearisation over strata and first-stage
#' units, or replicate weights), and the difference and the ratio of each
#' group's standardised rate to a reference group's. It does no indirect
#' standardisation, takes the standard shares as known, and gives
#' Student intervals, not the gamma intervals used for rare events.
#'
#' @section Setting and notation:
#' A sample \eqn{s} of respondents \eqn{i} from a finite population
#' \eqn{U}, with weights \eqn{w_i} (`w`; 1 without), in first-stage units
#' \eqn{j} of design strata \eqn{h} (`psu`, `strata`). \eqn{a(i)} is the
#' level of the standardising variable `strat` and \eqn{g(i)} the group
#' `grp` of respondent \eqn{i}; \eqn{y_i} the analysis variable and
#' \eqn{x_i} the denominator `den` (1 without: a mean or a proportion).
#' \eqn{s_a \ge 0}{s_a >= 0}, \eqn{\sum_a s_a = 1}{sum_a s_a = 1}, are
#' the standard shares (`std`, divided by its total): fixed numbers. The
#' estimand for group \eqn{g} is the rate the group would have with the
#' standard distribution of `strat`,
#' \deqn{R_g = \sum_a s_a R_{ag}, \qquad R_{ag} = \frac{\sum_{i \in U:
#'   a(i) = a,\, g(i) = g} y_i}{\sum_{i \in U: a(i) = a,\, g(i) = g}
#'   x_i},}{R_g = sum_a s_a R_ag, R_ag = sum_(U, cell ag) y / sum_(U,
#'   cell ag) x,}
#' reported times `per`.
#'
#' @section Estimator:
#' \deqn{\hat R_{ag} = \frac{\sum_{i \in ag} w_i y_i}{\sum_{i \in ag} w_i
#'   x_i}, \qquad \hat R_g = \sum_a s_a \hat R_{ag},}{R_ag = sum_ag w y /
#'   sum_ag w x, R_g = sum_a s_a R_ag,}
#' the sums over the respondents of cell \eqn{(a, g)}. Against the
#' reference group \eqn{r} (`ref`): the difference \eqn{\hat\delta_g =
#' \hat R_g - \hat R_r}{delta_g = R_g - R_r} and the ratio \eqn{\hat\rho_g
#' = \hat R_g / \hat R_r}{rho_g = R_g / R_r}.
#'
#' Without `std` the shares are those of the whole weighted sample,
#' \eqn{s_a = \sum_{i: a(i) = a} w_i / \sum_i w_i}{s_a = sum_a w / sum
#' w}, taken as fixed: the rates are then comparable between the groups,
#' not with rates standardised elsewhere, and the variance leaves out the
#' sampling error of the shares.
#'
#' @section Variance by linearisation:
#' \eqn{\hat R_g}{R_g} is a smooth function of weighted totals; its
#' influence values are
#' \deqn{z_{gi} = s_{a(i)} \frac{w_i (y_i - \hat R_{a(i) g}
#'   x_i)}{\sum_{k \in a(i) g} w_k x_k}}{z_gi = s_a(i) w_i (y_i - R_a(i)g
#'   x_i) / sum_(a(i)g) w x}
#' for a respondent of group \eqn{g} and 0 for any other, and its variance
#' is the design variance of their total, as in [svymx()]:
#' \deqn{\widehat V(\hat R_g) = \sum_h (1 - f_h) \frac{n_h}{n_h - 1}
#'   \sum_{j = 1}^{n_h} (Z_{hj} - \bar Z_h)^2, \qquad Z_{hj} = \sum_{i \in
#'   (h, j)} z_{gi},}{V = sum_h (1 - f_h) n_h / (n_h - 1) sum_j (Z_hj -
#'   Zbar_h)^2, Z_hj = sum_(i in (h, j)) z_gi,}
#' \eqn{n_h} the first-stage units of stratum \eqn{h}, \eqn{\bar
#' Z_h}{Zbar_h} the mean of their totals and \eqn{f_h = n_h / N_h} with
#' \eqn{N_h} from `fpc` (0 without). The cells are not taken as
#' independent: cells and groups that share first-stage units covary, and
#' the sums over units carry that. This is the delta method on the cell
#' rates with their design covariance matrix (Korn and Graubard 1999;
#' Lumley 2010). The difference and the ratio have the influence values
#' \deqn{z_{gi} - z_{ri} \qquad \textrm{and} \qquad \frac{z_{gi} -
#'   \hat\rho_g z_{ri}}{\hat R_r},}{z_gi - z_ri and (z_gi - rho_g z_ri) /
#'   R_r,}
#' and the same variance formula. A design stratum with one first-stage
#' unit is treated by `lonely` as in [svyglr()].
#'
#' @section Variance from replicate weights:
#' With `rep`, the replicate weights of [svyrep()] (whose arguments
#' `type`, `mean`, `fay`, `scale`, `rscales`, `ctr`, `id` and `key` pass
#' through `...`: `mean = 12` for mean bootstrap weights of 12 samples),
#' or `type = "jkn"` without `rep`, every \eqn{\hat R_g}{R_g},
#' \eqn{\hat\delta_g}{delta_g} and \eqn{\hat\rho_g}{rho_g} is computed
#' again with each replicate (the shares unchanged) and its variance is
#' \eqn{c \sum_r s_r (\hat\theta_r - \bar\theta)^2}{c sum_r s_r (theta_r
#' - thetabar)^2} as in [svyrep()]; a replicate in which a cell of
#' positive share has no denominator is left out (under `empty =
#' "renorm"` the shares are rescaled in that replicate instead).
#'
#' @section Intervals and tests:
#' \eqn{\hat R_g \pm t_{1 - \alpha / 2, d} \sqrt{\widehat V}}{R_g +/- t(1
#' - alpha/2, d) sqrt(V)} and the same for the difference, with
#' \eqn{t_{p, d}}{t(p, d)} Student's quantile on \eqn{d} degrees of
#' freedom: first-stage units less strata; with replicates the
#' replicates used less 1 (units less strata for the jackknife built
#' here); or `df`. The interval of the ratio is made on the log scale,
#' \deqn{\exp\!\Big(\log \hat\rho_g \pm t_{1 - \alpha / 2, d}
#'   \frac{\mathrm{se}(\hat\rho_g)}{\hat\rho_g}\Big)}{exp(log(rho_g) +/-
#'   t(1 - alpha/2, d) se(rho_g) / rho_g)}
#' (`NA` unless \eqn{\hat\rho_g > 0}{rho_g > 0}). `stat` is
#' \eqn{\hat\delta_g / \mathrm{se}(\hat\delta_g)}{delta_g / se(delta_g)}
#' and `p` its two-sided probability under Student's \eqn{t} on \eqn{d},
#' for the null hypothesis \eqn{R_g = R_r}: an approximation. `cv` is
#' \eqn{100\, \mathrm{se} / |\hat R_g|}{100 se / |R_g|}.
#'
#' @section Algorithm:
#' Closed form: one pass over the rows for the cell totals and the
#' influence values, and the unit totals of [svymx()]; with replicates,
#' one pass per replicate.
#'
#' @section Assumptions:
#' The standard shares are known constants. The linearisation is a
#' first-order approximation, good when every cell has enough
#' respondents and the design has many first-stage units; a cell with
#' few respondents makes \eqn{\hat R_{ag}}{R_ag}, and with a large share
#' the whole rate, unstable. The first-stage units are taken as drawn
#' independently within design strata. A standardised rate is a summary
#' for comparison, not the rate observed in any group; it hides
#' differences between the groups that change sign over the levels of
#' `strat`.
#'
#' @section Edge cases:
#' A group with no respondents (or no denominator) in a cell of positive
#' share has no standardised rate: it is refused, naming the cell, or
#' with `empty = "renorm"` its shares are rescaled over the cells it has,
#' \eqn{s_a / \sum_{a' \textrm{ present}} s_{a'}}{s_a / sum_(a' present)
#' s_a'}, and `renorm` names the groups so treated (their rates are then
#' standardised to another distribution than the others'). A share of 0
#' needs no respondents. Groups and levels are sorted by their labels as
#' text. Missing values: with `narm = TRUE` a row with a missing `y`,
#' `den`, `strat` or `grp` is left out of the rates and keeps its
#' first-stage unit in the variance (counted in `nna`); otherwise it is
#' refused. `w`, `strata`, `psu`, `fpc` and `rep` must be complete.
#'
#' Errors: `y` not numeric; `w` not finite numbers from 0; `strat` or
#' `grp` not labels; `std` not positive numbers named by the levels of
#' `strat` (the names missing or unknown are listed); an empty cell; a
#' stratum with one first-stage unit under `lonely = "fail"`; `fpc` as
#' [svymx()] refuses it; `lonely` or `fpc` with replicates; `rep`
#' and its options as [svyrep()] refuses them; `per` not positive; `ref`
#' not a group; `df` below 1; `level` outside 0 to 1.
#'
#' @section Relation to other software:
#' The rates and their linearisation standard errors are those of the
#' 'survey' package's `svyby(~y, ~grp, svystandardize(design, by =
#' ~strat, over = ~grp, population = std), svymean)`, and the difference
#' its `svycontrast()`. With replicate weights 'survey' takes the ratio's
#' variance by the delta method on the replicate covariance of the two
#' rates; here it is the replicate variance of the ratio itself. [dastd()]
#' standardises counts with a Poisson variance and no design.
#'
#' @param y The analysis variable: numbers, one per respondent (0 and 1
#'   for a proportion; a count of events with `den`).
#' @param w `NULL` (default; every weight 1) or the sampling weights:
#'   finite numbers from 0.
#' @param strat The standardising variable (age band) of each respondent:
#'   labels. It must be given: the default `NULL` is refused.
#' @param grp `NULL` (one group, `"all"`) or the group of each
#'   respondent: labels.
#' @param std `NULL` (the shares of the weighted sample) or the standard
#'   population: positive numbers named by the levels of `strat`, shares
#'   or counts.
#' @param strata `NULL` (default; one stratum) or the design stratum of
#'   each respondent: labels.
#' @param psu `NULL` (each respondent its own) or the first-stage unit of
#'   each respondent: labels.
#' @param fpc `NULL` (default; no finite population correction, \eqn{f_h =
#'   0}) or the number of first-stage units in the population of each
#'   respondent's stratum.
#' @param rep `NULL` (default; linearisation, or the jackknife built here
#'   with `type = "jkn"`) or the replicate weights, as in [svyrep()].
#' @param den `NULL` (default; 1 for every respondent: a mean or a
#'   proportion) or the denominator variable of the rates (exposure, persons).
#' @param per The multiplier of the rates (1000 for rates per 1,000): one
#'   positive number (default 1).
#' @param ref The reference group of the comparisons: a label or a
#'   position; the first by default.
#' @param empty `"stop"` to refuse a group with an empty cell, `"renorm"`
#'   to rescale its shares over the cells it has (default `"stop"`).
#' @param lonely What a design stratum with one first-stage unit does to
#'   the variance by linearisation: `"fail"`, `"certainty"` (no variance
#'   from it) or `"adjust"` (its total centred at the mean of all units'
#'   totals), as in [svyglr()] (default `"fail"`).
#' @param df `NULL` (default; the degrees of freedom stated under
#'   Intervals and tests) or the degrees of freedom: one number from 1.
#' @inheritParams svyrep
#' @param narm `TRUE` to leave out the rows with a missing `y`, `den`,
#'   `strat` or `grp` (default `FALSE`).
#' @param ... With `rep` (or for `type = "jkn"`): `type`, `mean`, `fay`,
#'   `scale`, `rscales`, `ctr`, `id` and `key` of [svyrep()].
#' @return An object of class `svystd`, a list: `est`, one row per group
#'   (`grp`, `est` the standardised rate times `per`, `se`, `lo`, `hi`,
#'   `cv` in percent, `n` the respondents, `df`); `cmp`, each group
#'   against the reference (`grp`, `diff`, `se`, `lo`, `hi`, `stat`, `p`,
#'   and `ratio`, `rlo`, `rhi`; `NULL` with one group); `cell`, one row
#'   per group and level of `strat` (`grp`, `strat`, `share`, `rate` times
#'   `per`, `n`); `std`, the shares; `renorm`, the groups whose shares
#'   were rescaled; `var`, `"taylor"` or the replicate `type`; `nna`; and
#'   `level`.
#' @references
#'   Korn, E. L. and Graubard, B. I. (1999). *Analysis of Health Surveys*.
#'   Wiley, New York. \doi{10.1002/9781118032619}
#'
#'   Lumley, T. (2010). *Complex Surveys: A Guide to Analysis Using R*.
#'   Wiley, Hoboken. \doi{10.1002/9780470580066}
#' @seealso [dastd()] for standardised rates from counts (Poisson
#'   variance, no design), [svymx()] and [svyrep()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 400
#' d <- data.frame(region = rep(c("north", "south"), each = n / 2),
#'                 block = rep(1:40, each = 10),
#'                 age = sample(c("18-34", "35-64", "65+"), n, TRUE),
#'                 sex = sample(c("f", "m"), n, TRUE),
#'                 w = runif(n, 50, 150))
#' d$victim <- rbinom(n, 1, ifelse(d$age == "18-34", 0.3, 0.15))
#' std <- c("18-34" = 0.3, "35-64" = 0.5, "65+" = 0.2)
#' svystd(d$victim, d$w, d$age, d$sex, std, d$region, d$block, per = 1000)
#' try(svystd(d$victim, d$w, d$age, d$sex, std[1:2], d$region, d$block))
#' @export
svystd <- function(
  y,
  w = NULL,
  strat = NULL,
  grp = NULL,
  std = NULL,
  strata = NULL,
  psu = NULL,
  fpc = NULL,
  rep = NULL,
  den = NULL,
  per = 1,
  ref = NULL,
  empty = c("stop", "renorm"),
  lonely = c("fail", "certainty", "adjust"),
  df = NULL,
  level = 0.95,
  narm = FALSE,
  ...
) {
  fn <- "svystd"
  empty <- .ckmarg("empty", fn)
  lonely <- .ckmarg("lonely", fn)
  level <- .xpopen(level, "level", fn)
  per <- .cknum(per, "per", fn, positive = TRUE)
  df <- .srdf(df, fn)
  ro <- .srdots(list(...), fn)
  d <- .ssdat(y, w, strat, grp, den, narm, fn)
  sh <- .ssstd(std, d, fn)
  r0 <- .srref(ref, d[["gl"]], fn, "group")
  n <- length(d[["w"]])
  jk <- is.null(rep) && identical(ro[["type"]], "jkn")
  des <- if (is.null(rep) && !jk) .sgdsg(n, strata, psu, fpc, fn, lonely)
  o <- if (!is.null(rep) || jk) {
    .sgrdes(rep, d[["w"]], strata, psu, fpc, lonely, ro, fn)
  }
  f <- .ssfit(d, sh, d[["w"]], empty, fn)
  v <- if (is.null(o)) .sstay(f, d, des, r0) else .ssrep(f, d, sh, o, r0, empty)
  out <- .ssout(f, v, d, r0, df, level, per)
  out[["std"]] <- sh
  out[["renorm"]] <- d[["gl"]][f[["ren"]]]
  out[["var"]] <- if (is.null(o)) "taylor" else o[["type"]]
  out[["nna"]] <- d[["nna"]]
  out[["level"]] <- level
  class(out) <- "svystd"
  out
}

#' @export
print.svystd <- function(x, ...) {
  cat("svystd: standardised over ", length(x[["std"]]), " levels (",
      x[["var"]], ")\n", sep = "")
  print(x[["est"]], row.names = FALSE)
  if (!is.null(x[["cmp"]])) print(x[["cmp"]], row.names = FALSE)
  if (length(x[["renorm"]])) {
    cat("shares rescaled over the cells present: ",
        toString(x[["renorm"]]), "\n", sep = "")
  }
  invisible(x)
}

#' The data of svystd(): y, the denominator x (1 without), the weights,
#' the level a and the group g of each row as positions among al and gl
#' (sorted), and ok, the complete rows.
#' @noRd
.ssdat <- function(y, w, strat, grp, den, narm, fn) {
  narm <- .ckflag(narm, "narm", fn)
  if (!is.numeric(y) || !length(y) || !is.null(dim(y))) {
    .ckstop(fn, "`y` must be a numeric vector with one value at least")
  }
  n <- length(y)
  w <- if (is.null(w)) rep(1, n) else .cknum(w, "w", fn, FALSE, min = 0)
  if (length(w) != n) .ckstop(fn, "`w` must have one weight per value of `y`")
  if (!is.null(den) && (!is.numeric(den) || length(den) != n)) {
    .ckstop(fn, "`den` must be numeric, one value per value of `y`")
  }
  if (is.null(strat)) {
    .ckstop(fn, "`strat`, the standardising variable, must be given")
  }
  a <- .srlab(strat, n, "strat", fn, na = TRUE)
  g <- .srlab(grp, n, "grp", fn, na = TRUE)
  ok <- .srkeep(list(y = as.numeric(y), den = den, strat = a, grp = g), n,
                narm, fn)
  if (is.null(g)) g <- rep("all", n)
  al <- sort(unique(a[ok]), method = "radix")
  gl <- sort(unique(g[ok]), method = "radix")
  list(y = as.numeric(y), x = if (is.null(den)) rep(1, n) else den + 0,
       w = w, a = match(a, al), g = match(g, gl), al = al, gl = gl,
       ok = ok, nna = n - sum(ok))
}

#' The standard shares, named by the levels of strat and summing to 1:
#' std checked, or the shares of the weighted sample.
#' @noRd
.ssstd <- function(std, d, fn) {
  al <- d[["al"]]
  if (is.null(std)) {
    ok <- d[["ok"]]
    s <- as.vector(rowsum(d[["w"]][ok], d[["a"]][ok]))
    if (sum(s) <= 0) .ckstop(fn, "`w` must have a positive total")
    return(stats::setNames(s / sum(s), al))
  }
  nm <- names(std)
  s <- .cknum(std, "std", fn, scalar = FALSE, min = 0)
  if (is.null(nm) || anyDuplicated(nm)) {
    .ckstop(fn, "`std` must be named by the levels of `strat`, each once")
  }
  bad <- c(setdiff(al, nm), setdiff(nm, al))
  if (length(bad)) {
    .ckstop(fn, "`std` and the levels of `strat` do not match: %s",
            toString(bad))
  }
  s <- as.vector(s)[match(al, nm)]
  if (sum(s) <= 0) .ckstop(fn, "`std` must have a positive total")
  stats::setNames(s / sum(s), al)
}

#' The cell totals with the weights w and the standardised rates: num and
#' den (levels by groups), rate, S (the shares each group uses), R, and
#' ren, the groups whose shares were rescaled. NA rates for a group with
#' an empty cell when fn is NULL (a replicate) and empty is "stop";
#' the refusal with fn.
#' @noRd
.ssfit <- function(d, sh, w, empty, fn) {
  ok <- d[["ok"]]
  na <- length(d[["al"]])
  ng <- length(d[["gl"]])
  cell <- (d[["g"]][ok] - 1L) * na + d[["a"]][ok]
  tot <- function(v) {
    s <- rep(0, na * ng)
    r <- rowsum(v, cell)
    s[as.integer(rownames(r))] <- r
    matrix(s, na, ng)
  }
  num <- tot(w[ok] * d[["y"]][ok])
  den <- tot(w[ok] * d[["x"]][ok])
  S <- matrix(sh, na, ng)
  hole <- den == 0 & S > 0
  ren <- colSums(hole) > 0
  if (any(hole) && empty == "stop" && !is.null(fn)) {
    k <- which(hole, arr.ind = TRUE)[1L, ]
    .ckstop(fn, "group %s has no %s in `strat` %s: %s",
            d[["gl"]][[k[[2L]]]],
            "respondents (or no denominator)", d[["al"]][[k[[1L]]]],
            "`empty = \"renorm\"` rescales its shares")
  }
  S[hole] <- 0
  cs <- colSums(S)
  if (any(cs <= 0) && !is.null(fn)) {
    .ckstop(fn, "group %s has no cell with a denominator",
            d[["gl"]][[which(cs <= 0)[[1L]]]])
  }
  S <- S / rep(cs, each = na)
  rate <- ifelse(den == 0, 0, num / den)
  R <- colSums(S * rate)
  if (empty == "stop") R[ren] <- NA_real_
  list(num = num, den = den, rate = rate, S = S, R = R, ren = ren,
       n = tot(rep(1, sum(ok))))
}

#' The standardised rates R with the comparisons against group r0 behind
#' them: the differences, then the ratios.
#' @noRd
.sscmp <- function(R, r0) {
  k <- setdiff(seq_along(R), r0)
  c(R, R[k] - R[[r0]], R[k] / R[[r0]])
}

#' The variance by linearisation of the rates, differences and ratios:
#' the design variance of the totals of their influence values.
#' @noRd
.sstay <- function(f, d, des, r0) {
  ok <- d[["ok"]]
  ng <- length(d[["gl"]])
  Z <- matrix(0, length(ok), ng)
  i <- which(ok)
  ij <- cbind(d[["a"]][i], d[["g"]][i])
  z <- f[["S"]][ij] * d[["w"]][i] *
    (d[["y"]][i] - f[["rate"]][ij] * d[["x"]][i]) / f[["den"]][ij]
  z[f[["den"]][ij] == 0] <- 0
  Z[cbind(i, d[["g"]][i])] <- z
  R <- f[["R"]]
  k <- setdiff(seq_len(ng), r0)
  Zr <- Z[, r0]
  U <- cbind(Z, Z[, k, drop = FALSE] - Zr,
             (Z[, k, drop = FALSE] - Zr %o% (R[k] / R[[r0]])) / R[[r0]])
  list(v = diag(.sgvar(U, des)), df = des[["df"]])
}

#' The replicate variance of the rates, differences and ratios.
#' @noRd
.ssrep <- function(f, d, sh, o, r0, empty) {
  W <- o[["W"]]
  th0 <- .sscmp(f[["R"]], r0)
  TH <- matrix(NA_real_, ncol(W), length(th0))
  for (r in seq_len(ncol(W))) {
    TH[r, ] <- .sscmp(.ssfit(d, sh, W[, r], empty, NULL)[["R"]], r0)
  }
  TH[!is.finite(TH)] <- NA_real_
  v <- vapply(seq_along(th0), function(j) {
    a <- .srvar(TH[, j, drop = FALSE], th0[[j]], o)
    c(a[["v"]][[1L]], a[["r"]])
  }, c(0, 0))
  list(v = v[1L, ], df = if (is.null(o[["dfd"]])) {
    ifelse(v[2L, ] > 1, v[2L, ] - 1, NA_real_)
  } else {
    o[["dfd"]]
  })
}

#' The tables est, cmp and cell of svystd().
#' @noRd
.ssout <- function(f, v, d, r0, df, level, per) {
  gl <- d[["gl"]]
  ng <- length(gl)
  R <- f[["R"]]
  se <- sqrt(v[["v"]])
  dfv <- rep_len(if (is.null(df)) v[["df"]] else df, length(se))
  tq <- suppressWarnings(stats::qt(0.5 + level / 2, dfv))
  g <- seq_len(ng)
  est <- data.frame(
    grp = gl, est = per * R, se = per * se[g],
    lo = per * (R - tq[g] * se[g]), hi = per * (R + tq[g] * se[g]),
    cv = .ncvcv(R, se[g]), n = colSums(f[["n"]]), df = dfv[g],
    stringsAsFactors = FALSE
  )
  cmp <- NULL
  if (ng > 1L) {
    k <- setdiff(g, r0)
    jd <- ng + seq_along(k)
    jr <- ng + length(k) + seq_along(k)
    df0 <- R[k] - R[[r0]]
    rt <- R[k] / R[[r0]]
    h <- ifelse(is.finite(rt) & rt > 0, tq[jr] * se[jr] / rt, NA_real_)
    cmp <- data.frame(
      grp = gl[k], diff = per * df0, se = per * se[jd],
      lo = per * (df0 - tq[jd] * se[jd]), hi = per * (df0 + tq[jd] * se[jd]),
      stat = df0 / se[jd],
      p = suppressWarnings(2 * stats::pt(-abs(df0 / se[jd]), dfv[jd])),
      ratio = rt, rlo = rt * exp(-h), rhi = rt * exp(h),
      stringsAsFactors = FALSE
    )
  }
  na <- length(d[["al"]])
  cell <- data.frame(
    grp = rep(gl, each = na), strat = rep(d[["al"]], ng),
    share = as.vector(f[["S"]]),
    rate = per * as.vector(ifelse(f[["den"]] == 0, NA_real_, f[["rate"]])),
    n = as.vector(f[["n"]]), stringsAsFactors = FALSE
  )
  list(est = est, cmp = cmp, cell = cell)
}
