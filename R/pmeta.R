#' Inverse-variance meta-analysis and weighted analysis of variance
#'
#' Pools study estimates (log pAUC of lineup procedures, log diagnostic
#' ratios, log error rates) by inverse-variance weights, fixed or random
#' effects (DerSimonian-Laird), with the heterogeneity statistics, and,
#' with moderators, the sequential weighted analysis of variance of
#' Liu et al. (2020, sec. 21.8, Table 21.5); a forest plot.
#'
#' @section Setting and notation:
#' Study estimates \eqn{y_1, \dots, y_k}{y_1, ..., y_k}. With `se`,
#' \eqn{y_i \sim N(\mu_i, s_i^2)}{y_i ~ N(mu_i, s_i^2)} with known
#' \eqn{s_i}{s_i}; the random-effects model adds \eqn{\mu_i \sim N(x_i^\top
#' \beta, \tau^2)}{mu_i ~ N(x_i' beta, tau^2)}. With `w` (relative weights,
#' as the reciprocal interval lengths of Table 21.4) the variances are
#' \eqn{\sigma^2 / w_i}{sigma^2 / w_i} with \eqn{\sigma^2}{sigma^2}
#' unknown and estimated from the residuals: a weighted linear model.
#' \eqn{X} is the design of `mod`: an intercept, the columns of `mod`
#' (factors coded by treatment contrasts, first level the reference) and,
#' with `ord = 2`, every two-way interaction, in the order main effects in
#' column order, then pairs (1, 2), (1, 3), ..., (2, 3), ....
#'
#' @section Estimators:
#' Weights \eqn{w_i = 1/(s_i^2 + \hat\tau^2)}{w_i = 1 / (s_i^2 + tau2)}
#' (\eqn{\hat\tau^2 = 0}{tau2 = 0} for `"fixed"`) or the given `w`;
#' \eqn{\hat\beta = (X^\top W X)^{-1} X^\top W y}{beta = (X'WX)^-1 X'W
#' y}; without `mod`, \eqn{\hat\mu = \sum w_i y_i / \sum w_i}{mu = sum w_i
#' y_i / sum w_i}. Heterogeneity, with the fixed-effect weights
#' \eqn{v_i = 1/s_i^2}{v_i = 1 / s_i^2}: \eqn{Q = \sum v_i (y_i - \hat
#' y_i)^2}{Q = sum v_i (y_i - yhat_i)^2} on \eqn{k - p}{k - p} degrees of
#' freedom, \eqn{I^2 = \max\{0, (Q - (k - p))/Q\}}{I2 = max(0, (Q - (k -
#' p)) / Q)}, and the method-of-moments (DerSimonian and Laird 1986;
#' Raudenbush 2009 with moderators)
#' \deqn{\hat\tau^2 = \max\left\{0, \frac{Q - (k - p)}{\mathrm{tr}(V) -
#' \mathrm{tr}\{(X^\top V X)^{-1} X^\top V^2 X\}}\right\},}{tau2 = max(0,
#' (Q - (k - p)) / (tr(V) - tr((X'VX)^-1 X'V^2 X))),}
#' \eqn{V = \mathrm{diag}(v_i)}{V = diag(v_i)}, \eqn{p} the rank of
#' \eqn{X}.
#'
#' @section Variances, intervals and tests:
#' With `se`: \eqn{\mathrm{Var}(\hat\beta) = (X^\top W X)^{-1}}{Var(beta)
#' = (X'WX)^-1}, normal intervals, and for each term the sequential
#' (type I) sum of squares \eqn{SS_j = R_{j-1} - R_j}{SS_j = R_(j-1) -
#' R_j}, \eqn{R_j = \sum w_i (y_i - \hat y_i^{(j)})^2}{R_j = sum w_i (y_i
#' - yhat_i(j))^2} of the model with the first \eqn{j} terms, referred to
#' \eqn{\chi^2_{\mathrm{df}_j}}{chi-square(df_j)} (`test = "chisq"`). With
#' `w`: \eqn{\hat\sigma^2 = R / (k - p)}{sigma2 = R / (k - p)} from the full
#' model, \eqn{\mathrm{Var}(\hat\beta) = \hat\sigma^2 (X^\top W
#' X)^{-1}}{Var(beta) = sigma2 (X'WX)^-1}, t intervals on \eqn{k - p}
#' degrees of freedom, and \eqn{F_j = (SS_j/\mathrm{df}_j)/\hat\sigma^2}{F_j
#' = (SS_j / df_j) / sigma2} referred to \eqn{F_{\mathrm{df}_j, k -
#' p}}{F(df_j, k - p)} (`test = "F"`): the weighted analysis of variance of
#' [stats::anova()] on [stats::lm()] with `weights`. Sequential sums of
#' squares depend on the order of the terms.
#'
#' Reproduces Liu et al. (2020) Table 21.5 from Table 21.4 (sums of
#' squares 8.03, 2.94, 14.74, 0.60, 10.42, 34.81, residual 7.12 against the
#' printed 8.04, 2.94, 14.72, 0.59, 10.41, 34.80, 7.12, and the same
#' p-values to rounding: the printed inputs are rounded).
#'
#' @section Algorithm and assumptions:
#' Weighted least squares by the QR decomposition ([stats::lm.wfit()]),
#' once per term for the sequential sums of squares. Independent studies;
#' known within-study variances with `se` (their estimation error is
#' ignored, as in all inverse-variance methods); normal random effects for
#' `"dl"`. No restricted maximum likelihood, no Knapp-Hartung adjustment,
#' no small-sample correction of \eqn{\tau^2}{tau2}.
#'
#' @param y The study estimates: finite numbers, at least two.
#' @param se `NULL`, or the standard errors of `y`: positive numbers.
#' @param w `NULL`, or relative weights (give `se` or `w`, not both):
#'   positive numbers.
#' @param mod `NULL`, or a data frame of moderators, one row per study:
#'   factors, character or numeric columns.
#' @param ord With `mod`: 1 (main effects, the default) or 2 (and two-way
#'   interactions).
#' @param method `"fixed"` (the default) or `"dl"` (random effects; needs
#'   `se`).
#' @inheritParams cmpreg
#' @param lab `NULL`, or a label per study for the plot.
#' @return A list of class `pmeta`: `pool`, a data frame of one row: `est`,
#'   `se`, `lo`, `hi`, `stat`, `p` (the pooled mean without moderators);
#'   `het`, a data frame: `q`, `df`, `p`, `i2`, `tau2` (`NA` with `w`);
#'   `coef`, a data frame `term`, `est`, `se`, `lo`, `hi`; `anova`, a data
#'   frame `term`, `df`, `ss`, `ms`, `stat`, `p` (`NULL` without `mod`),
#'   with a residual row for `test = "F"`; `test`; `method`; `y`, `se`,
#'   `w` (the weights used), `lab`, `level`.
#'
#'   Errors: fewer than two studies; both or neither of `se` and `w`;
#'   `"dl"` with `w`; `mod` not one row per study; a design with no
#'   residual degree of freedom for `test = "F"`.
#' @references
#'   Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing new
#'   statistical approaches to eyewitness evidence. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 21, section 21.8, Tables 21.4 and 21.5. Chapman
#'   and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
#'   \doi{10.1201/9780367527709-21}
#'
#'   DerSimonian, R. and Laird, N. (1986). Meta-analysis in clinical
#'   trials. *Controlled Clinical Trials*, 7(3), 177-188.
#'   \doi{10.1016/0197-2456(86)90046-2}
#'
#'   Raudenbush, S. W. (2009). Analyzing effect sizes: random-effects
#'   models. In Cooper, H., Hedges, L. V. and Valentine, J. C. (eds.), *The
#'   Handbook of Research Synthesis and Meta-Analysis*, 2nd ed., chapter
#'   16. Russell Sage Foundation, New York.
#' @seealso [dtamet()], [lnroc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Table 21.4: 5 + log(pAUC) of 12 conditions, weights 1 / CI length
#' y <- c(1.31112, 1.72983, 0.92546, 1.87643, 1.49344, 1.22774, 1.08798,
#'        1.58875, 1.70316, 0.98262, 0.65719, 1.49344)
#' w <- c(47.6, 33.3, 55.6, 45.5, 47.6, 47.6, 52.6, 41.7, 38.5, 58.8, 66.7,
#'        55.6)
#' m <- data.frame(proc = rep(c("SIM", "Seq2", "Seq5"), each = 4),
#'                 weapon = rep(rep(c("Yes", "No"), each = 2), 3),
#'                 feature = rep(c("Yes", "No"), 6))
#' pmeta(y, w = w, mod = m, ord = 2)$anova
#' # random effects from standard errors
#' r <- pmeta(c(0.2, 0.5, 0.1, 0.4), se = c(0.1, 0.2, 0.15, 0.1),
#'            method = "dl")
#' r$pool
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' @export
pmeta <- function(y, se = NULL, w = NULL, mod = NULL, ord = 1,
                  method = c("fixed", "dl"), level = 0.95, lab = NULL) {
  fn <- "pmeta"
  method <- .ckmarg("method", fn)
  y <- .cknum(y, "y", fn, scalar = FALSE)
  k <- length(y)
  if (k < 2L || !all(is.finite(y))) {
    .ckstop(fn, "`y` must be at least two finite numbers")
  }
  if (is.null(se) == is.null(w)) .ckstop(fn, "give one of `se` and `w`")
  if (!is.null(se)) {
    se <- .pmpos(se, "se", k, fn)
    v <- 1 / se^2
    # a weight 1 / se^2 that overflows would reach lm.wfit() as Inf
    if (!all(is.finite(v))) {
      .ckstop(fn, "`se` must be large enough that 1 / se^2 is finite")
    }
  } else {
    if (method == "dl") .ckstop(fn, "random effects need `se`, not `w`")
    v <- .pmpos(w, "w", k, fn)
  }
  level <- .xpopen(level, "level", fn)
  if (!is.null(lab) && length(lab) != k) {
    .ckstop(fn, "`lab` must have one label per study")
  }
  ord <- .cknum(ord, "ord", fn, min = 1, max = 2, whole = TRUE)
  d <- .pmdes(mod, ord, k, fn)
  .pmeta2(y, se, method, level, lab, fn, k, v, d)
}

#' @rdname pmeta
#' @param main,col,pal The title, colours and palette, as for the package's
#'   other plots, for `plot.pmeta()`.
#' @param ... Further graphical arguments, for `plot.pmeta()`.
#' @param x A `pmeta` result.
#' @export
plot.pmeta <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "pmeta", c("pool", "y", "w"))
  k <- length(x$y)
  lb <- if (is.null(x$lab)) as.character(seq_len(k)) else as.character(x$lab)
  z <- stats::qnorm((1 + x$level) / 2)
  lo <- if (is.null(x$se)) x$y else x$y - z * x$se
  hi <- if (is.null(x$se)) x$y else x$y + z * x$se
  pl <- x$pool
  cl <- .pcols(2L, col, pal)
  op <- .ppar(mar = c(4.2, .plmar(c(lb, "Pooled")), 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  yy <- c(rev(seq_len(k)) + 1, 0)
  .pfrm(.prange(lo, hi, pl$lo, pl$hi), c(-0.6, k + 1.6),
        .pmain(main, "Forest plot"), "Estimate", "", yaxt = "n", ...)
  graphics::axis(2, at = yy, labels = c(lb, "Pooled"), tick = FALSE, las = 1)
  graphics::abline(v = pl$est, lty = 3, col = "#636363")
  graphics::segments(lo, yy[seq_len(k)], hi, yy[seq_len(k)], col = cl[1L])
  cx <- sqrt(x$w / max(x$w)) * 1.6
  graphics::points(x$y, yy[seq_len(k)], pch = 15, cex = cx, col = cl[1L])
  graphics::polygon(c(pl$lo, pl$est, pl$hi, pl$est), c(0, 0.3, 0, -0.3),
                    col = cl[2L], border = NA)
  invisible(data.frame(label = c(lb, "Pooled"), est = c(x$y, pl$est),
                       lo = c(lo, pl$lo), hi = c(hi, pl$hi),
                       stringsAsFactors = FALSE))
}

#' pmeta() from here on, split off to keep it short.
#' @noRd
.pmeta2 <- function(y, se, method, level, lab, fn, k, v, d) {
  x <- d$x
  p <- ncol(x)
  fe <- .pmfit(y, x, v)
  het <- data.frame(q = NA_real_, df = k - p, p = NA_real_, i2 = NA_real_,
                    tau2 = NA_real_)
  if (!is.null(se)) {
    het$q <- fe$rss
    het$p <- if (k > p) {
      stats::pchisq(fe$rss, k - p, lower.tail = FALSE)
    } else {
      NA_real_
    }
    het$i2 <- if (fe$rss > 0) max(0, (fe$rss - (k - p)) / fe$rss) else 0
    vx <- crossprod(x, x * v)
    den <- sum(v) - sum(diag(solve(vx, crossprod(x, x * v^2))))
    het$tau2 <- if (den > 0) max(0, (fe$rss - (k - p)) / den) else 0
  }
  wt <- if (method == "dl") 1 / (se^2 + het$tau2) else v
  ft <- if (method == "dl") .pmfit(y, x, wt) else fe
  isw <- is.null(se)
  if (isw && k <= p) {
    .ckstop(fn, "the moderators leave no residual degree of freedom")
  }
  s2 <- if (isw) ft$rss / (k - p) else 1
  cq <- if (isw) {
    stats::qt((1 + level) / 2, k - p)
  } else {
    stats::qnorm((1 + level) / 2)
  }
  cs <- sqrt(s2 * diag(ft$ci))
  coef <- data.frame(term = colnames(x), est = ft$b, se = cs,
                     lo = ft$b - cq * cs, hi = ft$b + cq * cs)
  r <- list(pool = .pmpool(y, wt, isw, level), het = het, coef = coef,
            anova = .pmaov(y, x, d$asg, d$tn, wt, s2, isw, k - p),
            test = if (isw) "F" else "chisq", method = method, y = y,
            se = se, w = wt, lab = lab, level = level)
  structure(r, class = "pmeta")
}

#' Positive finite numbers, one per study.
#' @noRd
.pmpos <- function(v, what, k, fn) {
  v <- .cknum(v, what, fn, scalar = FALSE)
  if (length(v) != k || !all(is.finite(v)) || any(v <= 0)) {
    .ckstop(fn, "`%s` must be positive numbers, one per study", what)
  }
  v
}

#' The design of the moderators: matrix, term of each column, term names.
#' @noRd
.pmdes <- function(mod, ord, k, fn) {
  if (is.null(mod)) {
    x <- matrix(1, k, 1L, dimnames = list(NULL, "(Intercept)"))
    return(list(x = x, asg = 0L, tn = character(0)))
  }
  mod <- as.data.frame(mod, stringsAsFactors = TRUE)
  if (nrow(mod) != k || !ncol(mod) || anyNA(mod)) {
    .ckstop(fn, "`mod` must be a data frame of one complete row per study")
  }
  for (j in seq_along(mod)) {
    if (is.character(mod[[j]])) mod[[j]] <- factor(mod[[j]])
  }
  nm <- names(mod)
  tl <- nm
  if (ord == 2L && length(nm) > 1L) {
    cb <- utils::combn(length(nm), 2L)
    tl <- c(tl, paste(nm[cb[1L, ]], nm[cb[2L, ]], sep = ":"))
  }
  bt <- vapply(strsplit(tl, ":", fixed = TRUE), function(z) {
    paste0("`", z, "`", collapse = ":")
  }, "")
  f <- stats::reformulate(bt)
  tm <- stats::terms(f, keep.order = TRUE)
  x <- stats::model.matrix(tm, stats::model.frame(tm, mod))
  if (qr(x)$rank < ncol(x)) {
    .ckstop(fn, "the moderators are collinear: drop a column or a term")
  }
  list(x = x, asg = attr(x, "assign"), tn = tl)
}

#' Weighted least squares: coefficients, residual sum, (X'WX)^-1.
#' @noRd
.pmfit <- function(y, x, w) {
  f <- stats::lm.wfit(x, y, w)
  list(b = unname(f$coefficients), rss = sum(w * f$residuals^2),
       ci = chol2inv(qr.R(f$qr)))
}

#' The pooled mean without moderators.
#' @noRd
.pmpool <- function(y, w, isw, level) {
  k <- length(y)
  m <- sum(w * y) / sum(w)
  s2 <- if (isw) sum(w * (y - m)^2) / (k - 1) else 1
  se <- sqrt(s2 / sum(w))
  q <- if (isw) {
    stats::qt((1 + level) / 2, k - 1)
  } else {
    stats::qnorm((1 + level) / 2)
  }
  z <- m / se
  p <- if (isw) 2 * stats::pt(-abs(z), k - 1) else 2 * stats::pnorm(-abs(z))
  data.frame(est = m, se = se, lo = m - q * se, hi = m + q * se, stat = z,
             p = p)
}

#' Sequential (type I) weighted sums of squares and their tests.
#' @noRd
.pmaov <- function(y, x, asg, tn, w, s2, isw, dfr) {
  if (!length(tn)) {
    return(NULL)
  }
  rs <- vapply(0:length(tn), function(j) {
    .pmfit(y, x[, asg <= j, drop = FALSE], w)$rss
  }, 0)
  df <- vapply(seq_along(tn), function(j) sum(asg == j), 0)
  ss <- -diff(rs)
  ms <- ss / df
  st <- if (isw) ms / s2 else ss
  p <- if (isw) {
    stats::pf(st, df, dfr, lower.tail = FALSE)
  } else {
    stats::pchisq(st, df, lower.tail = FALSE)
  }
  a <- data.frame(term = tn, df = df, ss = ss, ms = ms, stat = st, p = p)
  if (isw) {
    a <- rbind(a, data.frame(term = "Residuals", df = dfr, ss = rs[length(rs)],
                             ms = s2, stat = NA_real_, p = NA_real_))
  }
  a
}
