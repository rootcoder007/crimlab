#' Contraction of a lenient decision-maker's released set
#'
#' Outcomes are seen only for the cases a decision-maker released, so a
#' rule that would release someone the decision-maker detained cannot be
#' scored. A rule that only detains more of those the most lenient
#' decision-makers released can: `cntrct()` starts from the released set
#' of the most lenient leniency group, detains more of it in order of a
#' priority score (predicted risk), and compares the release and outcome
#' rates it reaches with those of each stricter group, at the same
#' detention and at the same outcome rate (Kleinberg et al. 2018, IV.B,
#' Figure V, Tables III and VI, Figure VI). Decision-makers can be judges,
#' magistrates, caseworkers or any other people who decide; the leniency
#' groups are given (`len`) or formed within cells from `dm` and `strata`.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with weights \eqn{w_i \ge 0}{w_i
#' >= 0}
#' (1 when `w` is `NULL`), the decision \eqn{r_i = 1}{r_i = 1} for
#' released (`rel`), the outcome \eqn{y_i \in \{0, 1\}}{y_i = 0 or 1}
#' (failure: a new arrest, a missed court date) seen when \eqn{r_i = 1},
#' a priority \eqn{s_i} (`pri`; larger is detained first) and a leniency
#' group \eqn{g_i \in \{1, \dots, G\}}{g_i in 1..G} (or none). For a group
#' \eqn{h} write \eqn{N_h = \sum_{g_i = h} w_i}{N_h = sum over g_i = h of
#' w_i} for its cases heard,
#' \deqn{R_h = \frac{1}{N_h} \sum_{g_i = h} w_i r_i, \qquad C_h =
#'   \frac{1}{N_h} \sum_{g_i = h} w_i r_i y_i}{R_h = sum over g_i = h of
#'   w_i r_i / N_h, C_h = sum over g_i = h of w_i r_i y_i / N_h}
#' for its release rate and its outcome rate per case heard (not per case
#' released, so that rules with different release rates compare). The
#' reference group \eqn{L} is `ref`, by default the most lenient (the
#' largest \eqn{R_h}; group `"1"` when the groups are formed here). The
#' estimands are those of the cases at hand: the outcome rate a stricter
#' rule applied to \eqn{L}'s caseload would give; they speak for the
#' other groups only under the assumptions below.
#'
#' @section Estimator:
#' Order \eqn{L}'s released cases by \eqn{s} from the largest; cases with
#' equal \eqn{s} form one block, detained together in equal proportion.
#' Detaining released cases of total weight \eqn{k} gives the jailing
#' increase \eqn{x = k / N_L}, the release rate \eqn{R_L - x} and
#' \deqn{C(x) = \frac{1}{N_L} \Big(\sum_{i \in L} w_i r_i y_i - \sum_{i
#'   \in L,\ \mathrm{detained}} w_i y_i\Big),}{C(x) = (sum over L of w_i
#'   r_i y_i - sum over L's detained of w_i y_i) / N_L,}
#' a function that is linear within each block and is given (`curve`) at
#' the block ends, \eqn{0 \le x \le R_L}{0 <= x <= R_L}; `random` is its
#' expectation when the detained are drawn at random from \eqn{L}'s
#' released, \eqn{C_L (1 - x / R_L)}. For each stricter group \eqn{h}
#' (\eqn{\Delta_h = R_L - R_h > 0}{Delta_h = R_L - R_h > 0}):
#' \deqn{\begin{aligned} \mathrm{cjail} &= C(\Delta_h), &
#'   \mathrm{rcrime} &= C_L - C(\Delta_h), \\ \mathrm{xcrime} &= \min\{x :
#'   C(x) \le C_h\}, & \mathrm{jratio} &= \mathrm{xcrime} / \Delta_h, \\
#'   \mathrm{cratio} &= \frac{C_L - C(\Delta_h)}{C_L - C_h}, &
#'   \mathrm{random} &= C_L (1 - \Delta_h / R_L): \end{aligned}}{cjail =
#'   C(Delta_h), rcrime = C_L - C(Delta_h), xcrime = min(x : C(x) <= C_h),
#'   jratio = xcrime / Delta_h, cratio = (C_L - C(Delta_h)) / (C_L - C_h),
#'   random = C_L (1 - Delta_h / R_L):}
#' the outcome rate at the same detention as \eqn{h}, the jailing needed
#' for \eqn{h}'s outcome rate, and their ratios to what \eqn{h} achieved
#' (Table III: a `jratio` below 1 or a `cratio` above 1 means the rule
#' does better than \eqn{h}). Since \eqn{C(R_L) = 0}, `xcrime` always
#' exists. Misranking (Figure VI): with \eqn{c_h} the priority of the
#' block at which the contraction reaches \eqn{\Delta_h}{Delta_h} and \eqn{T_h =
#' \{i : s_i \ge c_h\}}{T_h = (i : s_i >= c_h)}, `tail` is the share
#' \eqn{N_L^{-1} \sum_{i \in L \cap T_h} w_i}{sum over L and T_h of w_i /
#' N_L} of \eqn{L}'s caseload in that top tail of priority, and `intail`
#' the share of \eqn{h}'s extra detention that lies in it,
#' \deqn{\frac{1}{\Delta_h} \Big(\frac{1}{N_h} \sum_{g_i = h,\ i \in T_h}
#'   w_i (1 - r_i) - \frac{1}{N_L} \sum_{i \in L \cap T_h} w_i (1 -
#'   r_i)\Big).}{(sum over h and T_h of w_i (1 - r_i) / N_h - sum over L
#'   and T_h of w_i (1 - r_i) / N_L) / Delta_h.}
#' `marg` gives, in `bins` bins of equal weight of \eqn{s} over all cases
#' in groups (bin 1 the lowest), each group's release rate and its
#' difference from \eqn{L}'s.
#'
#' With `grp` (two groups of cases, the second in sorted order, \eqn{b_i
#' = 1}, the one followed), the judges' extra detention of that group per
#' case heard is \eqn{\mathrm{fjail} = N_h^{-1} \sum_{g_i = h} w_i (1 -
#' r_i) b_i - N_L^{-1} \sum_{i \in L} w_i (1 - r_i) b_i}{fjail = sum over
#' h of w_i (1 - r_i) b_i / N_h - sum over L of w_i (1 - r_i) b_i / N_L},
#' `fshare` \eqn{= \mathrm{fjail} / \Delta_h}{= fjail / Delta_h}; the
#' rule's, \eqn{B(x)} (the detained of group 2 per case heard of \eqn{L}),
#' at the same detention (`frule` \eqn{= B(\Delta_h)}{= B(Delta_h)}) and
#' at the same outcome rate (`fcrime` \eqn{= B(\mathrm{xcrime})}{=
#' B(xcrime)}); and the rule stopped at whichever comes first of the
#' judges' total or group-2 detention (Table VI), `xcap` \eqn{= \min(\Delta_h,
#' \min\{x : B(x) \ge \mathrm{fjail}\})}{= min(Delta_h, min(x : B(x) >=
#' fjail))} and its outcome rate `ccap` \eqn{= C(\mathrm{xcap})}{=
#' C(xcap)}.
#'
#' @section Variance and intervals:
#' Kleinberg et al. give no standard errors for these simulations. With
#' `nboot` above 0 (an addition, not in the paper), the decision-makers
#' are resampled with replacement within each cell (`strata`), as many
#' as the cell holds, each case's weight multiplied by the times its
#' decision-maker is drawn; the leniency group of every case is kept as
#' in the data (the intervals are conditional on the groups). `ci` holds
#' the percentile interval (type-7 quantiles at \eqn{(1 - \mathrm{level})
#' / 2}{(1 - level) / 2} and \eqn{(1 + \mathrm{level}) / 2}{(1 + level) /
#' 2} of the finite replicates, `NA` with fewer than two) of `cjail`,
#' `xcrime`, `jratio` and
#' `cratio`. Replicate \eqn{b} draws its units by the uniforms of
#' [cunif()] at a seed of its own, \eqn{\lfloor 2^{52} u_b \rfloor}{floor(2^52
#' u_b)} with \eqn{u_b} the \eqn{b}-th of `cunif(nboot, seed)`, so the
#' command line and Python give the same replicates. No test is made.
#'
#' @section Algorithm:
#' One sort of the reference group's released cases, \eqn{O(n \log
#' n)}{O(n log n)}; the comparisons read the piecewise linear curve. The
#' bootstrap repeats the computation `nboot` times.
#'
#' @section Assumptions:
#' The comparison with group \eqn{h} is a like-for-like one only if (a)
#' the groups hear cases drawn from the same distribution (quasi-random
#' assignment within cells: check with [jdgbal()]) and (b) decision-makers
#' of different leniency select alike on what the data do not show
#' (Kleinberg et al.'s \eqn{\bar z_1(x, l) = \bar z_2(x, l)}{z1(x, l) =
#' z2(x, l)}: check by calibrating a model trained on \eqn{L}'s released
#' within each stricter group, as [rskval()] can). Neither follows from
#' the result. The groups are pooled over cells as in the paper; groups
#' whose cases are spread over cells unlike \eqn{L}'s compare caseloads of
#' a different mix. The outcome of a detained case is taken as 0
#' (incapacitation), as in the paper.
#'
#' @section Edge cases and conventions:
#' Ties in `pri` are detained as one block (linear interpolation within
#' it); the result does not depend on the order of the rows. A group with
#' \eqn{R_h \ge R_L}{R_h >= R_L} is not stricter: its comparisons are
#' `NA`. A reference group that releases no case gives a curve of one
#' point. Missing `rel`, `pri`, `w`, `dm`, `strata` or `grp`, or a missing
#' `y` of a released case, is refused unless `narm = TRUE`, which drops
#' those cases (`ndrop`); `y` of a detained case is not read. A case with
#' no leniency group (missing `len`, or in a cell with fewer than `minj`
#' decision-makers) takes no part (`nout`).
#'
#' @section Leniency groups:
#' Without `len`, the groups are formed from `dm`, `rel` and `strata`: in
#' each cell the \eqn{J} decision-makers of positive weight are ordered by
#' weighted release rate, largest first (equal rates by label in byte
#' order), and the one in position \eqn{p} gets group \eqn{\lceil q p / J
#' \rceil}{ceiling(q p / J)} (group 1 the most lenient); a cell with fewer
#' than `minj` decision-makers (default `q`) gets no group (`ncell`
#' counts them). Kleinberg et al. use within-cell quintiles in cells of
#' five judges or more; their exact construction is not published in the
#' text, and this rule (quantile groups of the decision-makers, not of
#' the cases) is this package's.
#'
#' @section Relation to other functions:
#' [rernkr()] evaluates a rule that may release cases the decision-maker
#' detained, under an imputation and a sensitivity bound; [sellab()]
#' gives the assumption-free interval for such a rule; [jdgdsp()]
#' measures the disparity between decision-makers; [jdgdm()] uses the
#' contraction's companion, reranking, to decompose the gap.
#'
#' @param y The outcome: 0 or 1 (or `FALSE`/`TRUE`), one per case; read
#'   only where `rel` is `TRUE` (elsewhere it may be `NA`).
#' @param rel Released: `TRUE`/`FALSE` (or 1/0), one per case.
#' @param pri The priority for detention: numbers, one per case; larger
#'   is detained first (predicted risk).
#' @param len `NULL`, or the leniency group of each case: labels (`NA`
#'   for none).
#' @param dm `NULL`, or the decision-maker of each case: labels. Needed
#'   to form the groups when `len` is `NULL`, and for intervals.
#' @param strata `NULL` (one cell), or the cell of each case within
#'   which cases are assigned as if at random: labels.
#' @param q The number of leniency groups formed in each cell: a whole
#'   number from 2. Default `5`.
#' @param minj The fewest decision-makers a cell needs for groups: `NULL`
#'   (`q`) or a whole number from 2.
#' @param ref `NULL` (the most lenient group), or the label of the
#'   reference group.
#' @param grp `NULL` (no columns on a group of cases), or two groups of
#'   cases (race, say): labels; the second in sorted order is the one followed.
#' @param bins The bins of `marg`: a whole number from 1. Default `20`.
#' @param w `NULL` for equal weights, or one non-negative weight per case.
#' @param nboot The bootstrap replicates: a whole number from 0. Default `0`.
#' @param seed `NULL` (drawn from R's generator) or a whole number from 0:
#'   the seed of the bootstrap.
#' @param level The level of the intervals: one number in (0, 1).
#'   Default `0.95`.
#' @param narm `FALSE` refuses missing values; `TRUE` drops those cases.
#'   Default `FALSE`.
#' @return A list of class `cntrct`: `curve`, a data frame (`jail`
#'   \eqn{x}, `release`, `crime` \eqn{C(x)}, `random`, and with `grp`
#'   `fjail` \eqn{B(x)}); `cmp`, a data frame with a row per other group
#'   (`grp`, `n` its weight, `rel` \eqn{R_h}, `crime` \eqn{C_h}, `djail`
#'   \eqn{\Delta_h}{Delta_h}, `dcrime` \eqn{C_L - C_h}, `cjail`, `rcrime`,
#'   `xcrime`, `jratio`, `cratio`, `random`, `tail`, `intail`, and with
#'   `grp` `fjail`, `fshare`, `frule`, `fcrime`, `xcap`, `ccap`); `marg`,
#'   a data frame (`bin`, `grp`, `n`, `rate`, `diff` the reference rate
#'   less the group's); `ci`, with `nboot`, a data frame (`grp`, `stat`,
#'   `est`, `lo`, `hi`), else `NULL`; `ref`, `nl` \eqn{N_L}, `rl`
#'   \eqn{R_L}, `cl` \eqn{C_L}; `ncase` the cases in groups, `nout` those
#'   in none, `ncell` the cells without groups, `ndrop` the cases dropped
#'   by `narm`; `nboot`, `level` and `seed` (`NULL` without replicates).
#' @references Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#'
#'   Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2017). The selective labels problem: evaluating
#'   algorithmic predictions in the presence of unobservables. *Proceedings
#'   of the 23rd ACM SIGKDD International Conference on Knowledge Discovery
#'   and Data Mining*, 275-284. \doi{10.1145/3097983.3098066}
#' @seealso [rernkr()], [sellab()], [jdgbal()], [jdgdsp()], [jdgdm()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' n <- 3000
#' cell <- sample(paste0("c", 1:6), n, TRUE)
#' dm <- paste0(cell, "-", sample(1:5, n, TRUE))
#' risk <- runif(n)
#' len <- 0.5 + 0.08 * as.numeric(substring(dm, 4))
#' rel <- runif(n) < len * (1.2 - risk)
#' y <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
#' r <- cntrct(y, rel, risk, dm = dm, strata = cell)
#' r$cmp[, c("grp", "djail", "dcrime", "rcrime", "xcrime", "jratio")]
#' @export
cntrct <- function(y, rel, pri, len = NULL, dm = NULL, strata = NULL,
                   q = 5, minj = NULL, ref = NULL, grp = NULL, bins = 20,
                   w = NULL, nboot = 0, seed = NULL, level = 0.95,
                   narm = FALSE) {
  fn <- "cntrct"
  n <- length(rel)
  ex <- if (!is.null(grp)) list(grp = .j2l(grp, "grp", fn, n))
  z <- .j2in(fn, y, rel, pri, "pri", len, dm, strata, w, narm, q, minj, ex)
  if (is.null(z[["g"]])) {
    .ckstop(fn, "`len`, or `dm` to form the leniency groups, must be given")
  }
  d <- z[["d"]]
  if (ncol(d[["y"]]) != 1L) .ckstop(fn, "`y` must be one outcome")
  d[["y"]] <- d[["y"]][, 1L]
  bins <- .cknum(bins, "bins", fn, min = 1, max = 1e6, whole = TRUE)
  nboot <- .cknum(nboot, "nboot", fn, min = 0, max = 1e6, whole = TRUE)
  .eblev(level, fn)
  if (nboot > 0) seed <- .j2seed(seed, fn)
  g <- z[["g"]]
  fb <- .j2fb(d[["ex"]][["grp"]], g[["code"]], fn)
  ref <- .j2ref(ref, g, d[["rel"]], d[["w"]], fn)
  r <- .j2ctr(d, g[["code"]], length(g[["lev"]]), ref, fb)
  r[["cmp"]] <- cbind(grp = g[["lev"]][r[["cmp"]][["grp"]]],
                      r[["cmp"]][, -1L, drop = FALSE])
  r[["marg"]] <- .j2marg(d, g, ref, bins)
  bw <- .j2bw(d, nboot, seed, fn)
  r["ci"] <- list(.j2ctrci(d, g, ref, fb, bw, r[["cmp"]], level))
  ing <- !is.na(g[["code"]])
  structure(c(r, list(ref = g[["lev"]][ref], ncase = sum(ing),
                      nout = sum(!ing), ncell = g[["ncell"]],
                      ndrop = z[["ndrop"]], nboot = nboot, level = level,
                      seed = if (nboot > 0) seed)),
            class = "cntrct")
}

#' @export
print.cntrct <- function(x, ...) {
  cat(sprintf(paste0("cntrct: reference group %s, release %.4g, outcome",
                     " rate %.4g per case heard\n"),
              x[["ref"]], x[["rl"]], x[["cl"]]))
  print(x[["cmp"]][, c("grp", "djail", "dcrime", "rcrime", "xcrime",
                       "jratio", "cratio")], row.names = FALSE)
  invisible(x)
}

#' The followed group of grp (the second label in sorted order among the
#' cases in leniency groups) as 0/1; NULL without grp.
#' @noRd
.j2fb <- function(grp, gc, fn) {
  if (is.null(grp)) {
    return(NULL)
  }
  lev <- sort(unique(grp[!is.na(gc)]), method = "radix")
  if (length(lev) != 2L) .ckstop(fn, "`grp` must hold exactly two groups")
  as.numeric(grp == lev[[2L]])
}

#' The contraction of the reference group ref and its comparison with
#' every other group (codes 1..nl in gc, NA for none); fb the followed
#' group as 0/1 or NULL.
#' @noRd
.j2ctr <- function(d, gc, nl, ref, fb) {
  w <- d[["w"]]
  rel <- d[["rel"]]
  y <- d[["y"]] * rel
  s <- d[["s"]]
  L <- which(gc == ref)
  nL <- sum(w[L])
  i <- L[rel[L] & w[L] > 0]
  rl <- sum(w[i]) / nL
  cl <- sum(w[i] * y[i]) / nL
  u <- sort(unique(s[i]), decreasing = TRUE)
  k <- match(s[i], u)
  cs <- function(v) cumsum(c(0, if (length(i)) rowsum(v, k)[, 1L]))
  x <- cs(w[i]) / nL
  cr <- cl - cs(w[i] * y[i]) / nL
  rnd <- if (is.finite(rl) && rl > 0) cl * (1 - x / rl) else cl
  cv <- data.frame(jail = x, release = rl - x, crime = cr, random = rnd)
  bj <- NULL
  if (!is.null(fb)) {
    bj <- cs(w[i] * fb[i]) / nL
    cv[["fjail"]] <- bj
  }
  oth <- setdiff(seq_len(nl), ref)
  rows <- lapply(oth, function(h) {
    .j2cmp1(h, which(gc == h), L, nL, rl, cl, x, cr, u, bj, w, rel, y, s, fb)
  })
  cmp <- if (length(rows)) do.call(rbind, rows) else
    .j2cmp1(0L, integer(0), L, nL, rl, cl, x, cr, u, bj, w, rel, y, s,
            fb)[0L, ]
  list(curve = cv, cmp = cmp, nl = nL, rl = rl, cl = cl)
}

#' One row of the comparison of group h (cases G) with the reference.
#' @noRd
.j2cmp1 <- function(h, G, L, nL, rl, cl, x, cr, u, bj, w, rel, y, s, fb) {
  nh <- sum(w[G])
  rh <- sum(w[G] * rel[G]) / nh
  ch <- sum(w[G] * y[G]) / nh
  dj <- rl - rh
  st <- is.finite(dj) && dj > 1e-12
  cj <- if (st) .j2at(x, cr, dj) else NA_real_
  xc <- if (st) .j2inv(x, cr, ch) else NA_real_
  tl <- it <- NA_real_
  if (st) {
    m <- which(x[-1L] >= dj - 1e-12)[1L]
    tt <- s >= u[[m]]
    nd <- function(I, nn) sum(w[I] * (!rel[I]) * tt[I]) / nn
    tl <- sum(w[L] * tt[L]) / nL
    it <- (nd(G, nh) - nd(L, nL)) / dj
  }
  r <- data.frame(grp = h, n = nh, rel = rh, crime = ch, djail = dj,
                  dcrime = cl - ch, cjail = cj, rcrime = cl - cj,
                  xcrime = xc, jratio = xc / dj, cratio = (cl - cj) / (cl - ch),
                  random = if (st) cl * (1 - dj / rl) else NA_real_,
                  tail = tl, intail = it)
  if (!is.null(fb)) {
    fj <- sum(w[G] * (!rel[G]) * fb[G]) / nh -
      sum(w[L] * (!rel[L]) * fb[L]) / nL
    xi <- if (st) .j2inv(x, bj, fj, down = FALSE) else NA_real_
    xp <- if (st) min(dj, if (is.na(xi)) dj else xi) else NA_real_
    r <- cbind(r, data.frame(
      fjail = fj, fshare = fj / dj,
      frule = if (st) .j2at(x, bj, dj) else NA_real_,
      fcrime = if (st) .j2at(x, bj, xc) else NA_real_,
      xcap = xp, ccap = if (st) .j2at(x, cr, xp) else NA_real_
    ))
  }
  if (!st) r[, c("jratio", "cratio")] <- NA_real_
  r
}

#' Release rates by bin of priority for each group, and the reference
#' rate less each.
#' @noRd
.j2marg <- function(d, g, ref, bins) {
  ing <- which(!is.na(g[["code"]]))
  w <- d[["w"]][ing]
  b <- .j2bins(d[["s"]][ing], w, bins)
  gc <- g[["code"]][ing]
  nl <- length(g[["lev"]])
  key <- (b - 1L) * nl + gc
  sw <- rowsum(w, key)
  sr <- rowsum(w * d[["rel"]][ing], key)[, 1L]
  kk <- as.integer(rownames(sw))
  out <- data.frame(bin = (kk - 1L) %/% nl + 1L,
                    grp = (kk - 1L) %% nl + 1L, n = sw[, 1L],
                    rate = sr / sw[, 1L])
  isr <- out[["grp"]] == ref
  rr <- out[["rate"]][isr][match(out[["bin"]], out[["bin"]][isr])]
  out[["diff"]] <- rr - out[["rate"]]
  out[["grp"]] <- g[["lev"]][out[["grp"]]]
  rownames(out) <- NULL
  out
}

#' Percentile intervals of the comparisons over the replicate weights bw.
#' @noRd
.j2ctrci <- function(d, g, ref, fb, bw, cmp, level) {
  if (is.null(bw) || !nrow(cmp)) {
    return(NULL)
  }
  st <- c("cjail", "xcrime", "jratio", "cratio")
  nl <- length(g[["lev"]])
  b <- vapply(seq_len(ncol(bw)), function(r) {
    d[["w"]] <- bw[, r]
    v <- .j2ctr(d, g[["code"]], nl, ref, fb)[["cmp"]]
    as.numeric(as.matrix(v[, st, drop = FALSE]))
  }, numeric(nrow(cmp) * length(st)))
  ci <- .j2ci(matrix(b, ncol = ncol(bw)), level)
  data.frame(grp = rep(cmp[["grp"]], length(st)),
             stat = rep(st, each = nrow(cmp)),
             est = as.numeric(as.matrix(cmp[, st, drop = FALSE])),
             lo = ci[, 1L], hi = ci[, 2L])
}
