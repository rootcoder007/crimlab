# AUTOC, Qini and the TOC at the shares q, from effect scores g and
# priorities s; tied priorities share the mean of their scores.
.pqrate <- function(g, s, q) {
  n <- length(g)
  o <- order(s, decreasing = TRUE)
  g <- g[o]
  s <- s[o]
  if (anyDuplicated(s)) {
    len <- rle(s)$lengths
    id <- rep(seq_along(len), len)
    g <- rep(as.vector(rowsum(g, id)) / len, len)
  }
  cs <- cumsum(g)
  i <- seq_len(n)
  ate <- cs[n] / n
  toc <- cs / i - ate
  nq <- q * n
  k <- floor(nq + 1e-9)
  num <- c(0, cs)[k + 1L] + (nq - k) * g[pmin(k + 1L, n)]
  c(mean(toc), sum(i / n * toc) / n, num / nq - ate)
}

#' Rank-weighted average treatment effects: TOC, AUTOC and Qini
#'
#' Measures how well a prioritisation rule ranks the rows by their
#' treatment effect (Yadlowsky et al. 2025): the targeting operator
#' characteristic (TOC) curve gives the average effect among the top
#' share of rows by priority less the average effect of all; its
#' area (AUTOC) and its area weighted by the share (the Qini
#' coefficient) are rank-weighted average treatment effects (RATE).
#' Effects come from doubly robust (AIPW) scores, standard errors from
#' half-sample bootstraps. A RATE above 0 says the rule ranks rows with
#' larger effects first; a RATE of 0 that it does no better than chance.
#'
#' The priorities must come from rows other than those the scores are
#' on (a rule fitted on a training half and applied to the held-out
#' half, or a fixed covariate): the function cannot check this, and a
#' rule evaluated on the rows it was fitted on has an optimistic RATE.
#' It does not fit the rule or the nuisances.
#'
#' @section Setting and estimand:
#' Row \eqn{i} has covariates \eqn{X_i}, potential outcomes \eqn{Y_i(0),
#' Y_i(1)} (SUTVA) and a priority \eqn{S_i = S(X_i)}, larger for rows to
#' treat first, with distribution function \eqn{F_S}. For a share
#' \eqn{u \in (0, 1]}{u in (0, 1]},
#' \deqn{TOC(u) = E[Y_i(1) - Y_i(0) \mid F_S(S_i) \ge 1 - u] - E[Y_i(1)
#'   - Y_i(0)],}{TOC(u) = E[Y_i(1) - Y_i(0) | F_S(S_i) >= 1 - u] -
#'   E[Y_i(1) - Y_i(0)],}
#' \deqn{AUTOC = \int_0^1 TOC(u)\, du, \quad QINI = \int_0^1 u\,
#'   TOC(u)\, du.}{AUTOC = integral_0^1 TOC(u) du, QINI = integral_0^1 u
#'   TOC(u) du.}
#' AUTOC weights the rows of highest priority most; the Qini
#' coefficient weights the shares evenly and is the area between the
#' Qini curve \eqn{u\, TOC(u)}{u TOC(u)} and 0.
#'
#' @section Estimator:
#' With effect scores \eqn{\hat\Gamma_i}{G_i} (see [blproj()]) sorted by
#' decreasing priority, \eqn{\hat\Gamma_{(1)}, \dots,
#' \hat\Gamma_{(n)}}{G_(1), ..., G_(n)}, rows of equal priority each
#' given the mean score of their tie, and \eqn{\bar\Gamma}{Gbar} the
#' mean of all,
#' \deqn{\widehat{TOC}(j / n) = \frac{1}{j} \sum_{i \le j}
#'   \hat\Gamma_{(i)} - \bar\Gamma, \quad \widehat{AUTOC} = \frac{1}{n}
#'   \sum_{j = 1}^n \widehat{TOC}(j / n), \quad \widehat{QINI} =
#'   \frac{1}{n} \sum_{j = 1}^n \frac{j}{n}\, \widehat{TOC}(j / n).}{
#'   TOC(j / n) = mean(G_(1..j)) - Gbar, AUTOC = mean_j TOC(j / n), QINI
#'   = mean_j (j / n) TOC(j / n).}
#' At a share \eqn{u} of `q` with \eqn{k = \lfloor n u \rfloor}{k =
#' floor(n u)}, the curve interpolates within the next row:
#' \deqn{\widehat{TOC}(u) = \frac{1}{n u} \left\{\sum_{i \le k}
#'   \hat\Gamma_{(i)} + (n u - k)\, \hat\Gamma_{(k + 1)}\right\} -
#'   \bar\Gamma.}{TOC(u) = (sum(G_(1..k)) + (n u - k) G_(k+1)) / (n u) -
#'   Gbar.}
#' These are the estimates of `grf::rank_average_treatment_effect.fit()`
#' without sample weights or clusters, which this function does not
#' take.
#'
#' @section Standard errors, intervals and test:
#' Each of `nboot` replicates draws \eqn{\lfloor n / 2 \rfloor}{floor(n /
#' 2)} rows without replacement and recomputes every estimate on them;
#' the standard error is the standard deviation (divisor `nboot` - 1) of
#' the replicates, the half-sample bootstrap of 'grf' (the spread of
#' estimates on half the rows around the full-sample estimate
#' approximates the sampling spread of the full-sample estimate).
#' Intervals are the estimate \eqn{\pm z_{1 - (1 - level)/2}\,
#' \widehat{se}}{+- qnorm(1 - (1 - level) / 2) se}; `z` is the estimate
#' over its standard error and `p` the two-sided normal p-value of
#' \eqn{H_0: RATE = 0}{H0: RATE = 0}, asymptotic (Yadlowsky et al. 2025,
#' for priorities fixed in advance or fitted on other rows, with
#' cross-fitted nuisances, unconfoundedness and overlap). With `nboot =
#' 0` no standard errors are given. The bootstrap does not account for
#' the fitting of the rule.
#'
#' @section Edge cases:
#' Missing values are refused. Constant priorities give a TOC of 0
#' everywhere (every row is one tie). The estimates do not depend on the
#' order of the rows. At least four rows are needed for the bootstrap.
#'
#' @param pri The priority of each row: larger is treated first.
#' @param y The outcome: one finite number per row. Not needed with
#'   `score`.
#' @param d The treatment received: 0 or 1 per row. Not needed with
#'   `score`.
#' @param m1 The predicted outcome of each row if treated.
#' @param m0 The predicted outcome of each row if untreated.
#' @param ps The probability of treatment of each row (one number for a
#'   trial), above 0 and below 1.
#' @param score `NULL`, or the doubly robust scores: a matrix of two
#'   columns (untreated, treated), the vector of their differences, or the
#'   result of [dmlx()] with `arm = TRUE` (its `score`).
#' @param q The shares at which the TOC is reported: above 0, at most 1.
#' @param nboot The half-sample replicates: a whole number, 0 for no
#'   standard errors.
#' @param seed The seed of the replicates; the random number state is
#'   restored afterwards.
#' @param level The level of the intervals: above 0, below 1.
#' @return An object of class `ratetc`, a list: `est`, a data frame with
#'   rows `autoc` and `qini` and columns `term`, `est`, `se`, `lo`, `hi`,
#'   `z`, `p`; `toc`, a data frame with a row per share: `q`, `est`,
#'   `se`, `lo`, `hi`; `ate`, the mean score; `n`; `nboot`; `level`.
#' @note The tutorial of the Golub Capital Social Impact Lab (2023, sec.
#'   4.3.5) prints a
#'   RATE of 0.1296 with standard error 0.1262 for its welfare example
#'   (priorities from a causal forest on a random half, evaluated with a
#'   second forest on the other half, default AUTOC). On the same file
#'   and design, this function and
#'   `grf::rank_average_treatment_effect.fit()` both give about 0.065
#'   with a standard error of 0.006, twenty times smaller than printed:
#'   the printed line does not come from that design at the file's size
#'   with a current 'grf'; its cause could not be established.
#' @references
#'   Yadlowsky, S., Fleming, S., Shah, N., Brunskill, E. and Wager, S.
#'   (2025). Evaluating treatment prioritization rules via rank-weighted
#'   average treatment effects. *Journal of the American Statistical
#'   Association*, 120(549), 38-51.
#'   \doi{10.1080/01621459.2024.2393466}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [cstcrv()] when costs differ, [cateq()], [catcal()],
#'   [cfrst()] for a rule, [polval()].
#' @examples
#' set.seed(5)
#' n <- 500
#' x <- runif(n)
#' d <- rbinom(n, 1, 0.5)
#' y <- d * 2 * x + rnorm(n)
#' r <- ratetc(pri = x, y, d, m1 = 1, m0 = 0, ps = 0.5, nboot = 50)
#' r
#' plot(r)
#' @export
ratetc <- function(pri, y = NULL, d = NULL, m1 = NULL, m0 = NULL,
                   ps = NULL, score = NULL, q = seq(0.1, 1, 0.1),
                   nboot = 200, seed = 1, level = 0.95) {
  fn <- "ratetc"
  lv <- .pqlv(level, fn)
  nboot <- .cknum(nboot, "nboot", fn, min = 0, whole = TRUE)
  seed <- .ckseed(seed, "seed", fn)
  q <- as.vector(.cknum(q, "q", fn, scalar = FALSE, positive = TRUE))
  if (any(q > 1)) .ckstop(fn, "`q` must be above 0 and at most 1")
  g <- .pqdf(fn, y, d, m1, m0, ps, score)
  n <- length(g)
  pri <- .pqvec(pri, "pri", fn, n)
  if (n < 4L) .ckstop(fn, "at least four rows are needed, got %d", n)
  e <- .pqrate(g, pri, q)
  se <- rep(NA_real_, length(e))
  if (nboot > 1) {
    h <- n %/% 2L
    b <- .clseed(seed, vapply(seq_len(nboot), function(r) {
      i <- sample.int(n, h)
      .pqrate(g[i], pri[i], q)
    }, e))
    se <- apply(b, 1L, stats::sd)
  }
  ci <- .pqci(c("autoc", "qini", rep("toc", length(q))), e, se, lv,
              rep(c(TRUE, FALSE), c(2L, length(q))))
  toc <- cbind(q = q, ci[-(1:2), 2:5])
  rownames(toc) <- NULL
  structure(list(est = ci[1:2, ], toc = toc, ate = mean(g), n = n,
                 nboot = nboot, level = lv), class = "ratetc")
}

#' @rdname ratetc
#' @param x A result of `ratetc()`.
#' @param ... For `plot()`, graphical parameters passed on.
#' @export
print.ratetc <- function(x, ...) {
  cat("ratetc: rank-weighted average treatment effects, ", x[["n"]],
      " rows, ", x[["nboot"]], " half-sample replicates\n", sep = "")
  print(x[["est"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname ratetc
#' @export
plot.ratetc <- function(x, ...) {
  .pck(x, "ratetc", "toc")
  t <- x[["toc"]]
  yl <- range(0, t$est, t$lo, t$hi, na.rm = TRUE)
  graphics::plot(t$q, t$est, type = "b", pch = 19, ylim = yl,
                 xlab = "Share treated, by priority",
                 ylab = "Effect among the treated less the average effect",
                 ...)
  if (!anyNA(t$lo)) {
    graphics::lines(t$q, t$lo, lty = 2)
    graphics::lines(t$q, t$hi, lty = 2)
  }
  graphics::abline(h = 0, lty = 3)
  invisible(x)
}
