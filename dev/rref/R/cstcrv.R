#' Budget and cost curves of a treatment rule
#'
#' Traces what a rule that treats rows in order of a priority gains as
#' more rows are treated or more money is spent: the cumulative gain
#' (the sum of the doubly robust effect scores of the rows treated, per
#' row of the data) against the share treated and against the
#' cumulative cost, with half-sample bootstrap bands, and the area
#' between the normalised cost curve and the diagonal (Sun, Du and Wager
#' 2021; Golub Capital Social Impact Lab 2023, sec. 6.5). When costs
#' differ between rows, ranking by predicted effect per unit of predicted
#' cost spends a budget best: pass that ratio as `pri`.
#'
#' The priority must be fitted on rows other than those evaluated (the
#' function cannot check this). The function does not fit the rule, the
#' effects or the costs, and does not choose the budget. With one cost
#' for every row the cost curve is the Qini curve of [ratetc()].
#'
#' @section Setting and notation:
#' Row \eqn{i} has covariates \eqn{X_i}, potential outcomes \eqn{Y_i(0),
#' Y_i(1)} (SUTVA), a cost of treatment \eqn{C_i \ge 0}{C_i >= 0} and a
#' priority \eqn{S_i = S(X_i)} with distribution function \eqn{F_S}.
#' Treating the share \eqn{u} of highest priority gains and costs, per
#' row of the population,
#' \deqn{G(u) = E[\{Y_i(1) - Y_i(0)\}\, 1\{F_S(S_i) \ge 1 - u\}], \quad
#'   K(u) = E[C_i\, 1\{F_S(S_i) \ge 1 - u\}].}{G(u) = E[(Y_i(1) - Y_i(0))
#'   1(F_S(S_i) >= 1 - u)], K(u) = E[C_i 1(F_S(S_i) >= 1 - u)].}
#' The cost curve is the path \eqn{(K(u), G(u))}; a rule is better the
#' higher its curve at a given spend. Under a budget \eqn{B} the rule
#' treats up to the share \eqn{u_B} with \eqn{K(u_B) = B}; Sun, Du and
#' Wager (2021) show that the ranking \eqn{S(x) = \tau(x) /
#' \gamma(x)}{S(x) = tau(x) / gamma(x)}, effect over expected cost
#' \eqn{\gamma(x) = E[C_i \mid X_i = x]}{gamma(x) = E[C_i | X_i = x]},
#' maximises the gain for every budget. The area
#' \deqn{A = \int_0^1 \left\{\frac{G(u)}{G(1)} - \frac{K(u)}{K(1)}
#'   \right\} d\,\frac{K(u)}{K(1)}}{A = integral of (G(u) / G(1) - K(u) /
#'   K(1)) d(K(u) / K(1))}
#' between the normalised curve and the diagonal (the curve of a rule
#' that ignores the covariates) summarises it: above 0 when the rule
#' buys gain faster than at random.
#'
#' @section Estimator:
#' With effect scores \eqn{\hat\Gamma_i}{G_i} (see [blproj()]) and costs
#' \eqn{c_i} sorted by decreasing priority (rows of equal priority each
#' given the means of their tie),
#' \deqn{\hat G(j / n) = \frac{1}{n} \sum_{i \le j} \hat\Gamma_{(i)},
#'   \quad \hat K(j / n) = \frac{1}{n} \sum_{i \le j} c_{(i)},}{G(j / n)
#'   = sum(G_(1..j)) / n, K(j / n) = sum(c_(1..j)) / n,}
#' interpolated within the next row at a share \eqn{u} of `q` that is
#' not a multiple of \eqn{1 / n}, as the TOC of [ratetc()]. The area is
#' the trapezoid rule over the points \eqn{(x_j, y_j) = (\hat K(j / n) /
#' \hat K(1), \hat G(j / n) / \hat G(1))}{(x_j, y_j) = (K(j / n) / K(1),
#' G(j / n) / G(1))}, \eqn{j = 0, \dots, n}{j = 0..n}:
#' \deqn{\hat A = \sum_{j = 1}^n (x_j - x_{j - 1})\, \frac{y_j + y_{j -
#'   1}}{2} - \frac{1}{2}.}{A = sum_j (x_j - x_(j-1)) (y_j + y_(j-1)) / 2
#'   - 1 / 2.}
#' With equal costs and no ties \eqn{\hat A}{A} is the Qini coefficient
#' of [ratetc()] over the mean score. The normalisation by \eqn{\hat
#' G(1)}{G(1)}, the mean score, makes the area unstable when the average
#' effect is near 0; the curve itself is not normalised.
#'
#' `cost` is the cost of treating each row when it is known for every
#' row. When the cost is seen only for treated rows (it depends on
#' their take-up), pass a score whose expectation given \eqn{X_i} is
#' \eqn{\gamma(X_i)}{gamma(X_i)}, such as the inverse-probability
#' weighted \eqn{D_i C_i / e(X_i)} the tutorial uses.
#'
#' @section Standard errors, intervals and test:
#' As in [ratetc()]: `nboot` half-samples of \eqn{\lfloor n / 2
#' \rfloor}{floor(n / 2)} rows without replacement, the standard error
#' the standard deviation of the replicates, normal intervals; for the
#' area, `z` and the two-sided normal `p` of \eqn{H_0: A = 0}{H0: A =
#' 0}. The bands are pointwise, for the gain at a fixed share. Validity
#' needs unconfoundedness, overlap, cross-fitted nuisances and a
#' priority fitted on other rows.
#'
#' @section Algorithm:
#' (1) The scores (or `score`) and costs; (2) the rows ordered by
#' decreasing priority with ties averaged; (3) the cumulative sums, the
#' curves at `q` by interpolation and the trapezoid area; (4) the same on
#' `nboot` half-samples drawn at `seed`. \eqn{O(n \log n)}{O(n log n)} per
#' replicate.
#'
#' @section Assumptions:
#' Unconfoundedness, overlap, independent rows, nuisances cross-fitted and
#' a priority fitted on other rows; costs known (or estimated without
#' bias) for every row. The half-sample standard error is for a sample of
#' size \eqn{n}{n} by the scaling of the half-sample bootstrap; it ignores
#' the error of the fitted priority.
#'
#' @section Edge cases:
#' Missing values are refused, as are negative costs and a total cost
#' of 0, and fewer than four rows. A mean score of exactly 0 gives an area
#' that is not a number.
#' Constant priorities give the diagonal (area 0).
#'
#' @param pri The priority of each row: larger is treated first (for a
#'   budget, the predicted effect over the predicted cost).
#' @inheritParams cateq
#' @inheritParams blproj
#' @inheritParams polval
#' @param cost The cost of treating each row, or a score of it: one
#'   number for every row or one per row, none negative. Default `1`.
#' @param q The shares treated at which the curve is reported: above 0,
#'   at most 1. Default `seq(0.1, 1, 0.1)`.
#' @param nboot The half-sample replicates: a whole number, 0 or 1 for no
#'   standard errors. Default `200`.
#' @param seed The seed of the replicates; the random number state is
#'   restored afterwards. Default `1`.
#' @return An object of class `cstcrv`, a list: `curve`, a data frame
#'   with a row per share: `q`, `cost` (cumulative cost per row of the
#'   data), `cse` (its standard error), `gain` (cumulative gain per
#'   row), `se`, `lo`, `hi`; `est`, a data frame with the row `area`:
#'   `term`, `est`, `se`, `lo`, `hi`, `z`, `p`; `tot`, the mean score
#'   (`gain`) and the mean cost (`cost`); `n`; `nboot`; `level`.
#' @references
#'   Sun, H., Du, S. and Wager, S. (2021). Treatment allocation under
#'   uncertain costs. arXiv:2103.11066v1.
#'   \doi{10.48550/arXiv.2103.11066}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [ratetc()], [polval()], [poltr()], [cfrst()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' n <- 500
#' x <- runif(n)
#' d <- rbinom(n, 1, 0.5)
#' y <- d * 2 * x + rnorm(n)
#' cost <- 1 + 3 * (x > 0.7)
#' r <- cstcrv(pri = 2 * x / cost, y, d, m1 = 1, m0 = 0, ps = 0.5,
#'             cost = cost, nboot = 50)
#' r
#' plot(r)
#' @export
cstcrv <- function(pri, y = NULL, d = NULL, m1 = NULL, m0 = NULL,
                   ps = NULL, score = NULL, cost = 1,
                   q = seq(0.1, 1, 0.1), nboot = 200, seed = 1,
                   level = 0.95) {
  fn <- "cstcrv"
  lv <- .pqlv(level, fn)
  nboot <- .cknum(nboot, "nboot", fn, min = 0, whole = TRUE)
  seed <- .ckseed(seed, "seed", fn)
  q <- as.vector(.cknum(q, "q", fn, scalar = FALSE, positive = TRUE))
  if (any(q > 1)) .ckstop(fn, "`q` must be above 0 and at most 1")
  g <- .pqdf(fn, y, d, m1, m0, ps, score)
  n <- length(g)
  pri <- .pqvec(pri, "pri", fn, n)
  cs <- .pqvec(cost, "cost", fn, n)
  if (any(cs < 0)) .ckstop(fn, "`cost` must not be negative")
  if (sum(cs) <= 0) .ckstop(fn, "`cost` must be positive for some row")
  if (n < 4L) .ckstop(fn, "at least four rows are needed, got %d", n)
  e <- .pqcst(g, cs, pri, q)
  se <- rep(NA_real_, length(e))
  if (nboot > 1) {
    h <- n %/% 2L
    b <- .clseed(seed, vapply(seq_len(nboot), function(r) {
      i <- sample.int(n, h)
      .pqcst(g[i], cs[i], pri[i], q)
    }, e))
    se <- apply(b, 1L, stats::sd)
  }
  nq <- length(q)
  ci <- .pqci(c("area", rep("gain", nq)), e[seq_len(nq + 1L)],
              se[seq_len(nq + 1L)], lv, rep(c(TRUE, FALSE), c(1L, nq)))
  crv <- data.frame(q = q, cost = e[nq + 1L + seq_len(nq)],
                    cse = se[nq + 1L + seq_len(nq)], gain = ci$est[-1L],
                    se = ci$se[-1L], lo = ci$lo[-1L], hi = ci$hi[-1L])
  structure(list(curve = crv, est = ci[1L, ],
                 tot = c(gain = mean(g), cost = mean(cs)), n = n,
                 nboot = nboot, level = lv), class = "cstcrv")
}

#' @rdname cstcrv
#' @param x A result of `cstcrv()`.
#' @export
print.cstcrv <- function(x, ...) {
  cat("cstcrv: gain and cost of treating by priority, ", x[["n"]],
      " rows, ", x[["nboot"]], " half-sample replicates\n", sep = "")
  print(x[["curve"]], row.names = FALSE, digits = 4)
  print(x[["est"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname cstcrv
#' @param by For `plot()`: `"cost"` to draw the gain against the
#'   cumulative cost (the default), `"share"` against the share treated.
#' @export
plot.cstcrv <- function(x, by = c("cost", "share"), ...) {
  .pck(x, "cstcrv", c("curve", "tot"))
  by <- .ckarg(by, c("cost", "share"), "by", "cstcrv")
  t <- x[["curve"]]
  h <- if (by == "cost") t$cost else t$q
  tt <- x[["tot"]]
  end <- if (by == "cost") tt[["cost"]] else 1
  graphics::plot(c(0, h), c(0, t$gain), type = "b", pch = 19,
                 ylim = range(0, t$gain, t$lo, t$hi, na.rm = TRUE),
                 xlab = if (by == "cost") "Cost per row" else
                   "Share treated, by priority",
                 ylab = "Gain per row", ...)
  if (!anyNA(t$lo)) {
    graphics::lines(h, t$lo, lty = 2)
    graphics::lines(h, t$hi, lty = 2)
  }
  graphics::segments(0, 0, end, tt[["gain"]], lty = 3)
  invisible(x)
}

# The area, and the cumulative gain and cost per row at the shares q,
# of treating in order of priority s: g the effect scores, cs the costs.
.pqcst <- function(g, cs, s, q) {
  n <- length(g)
  o <- order(s, decreasing = TRUE)
  g <- g[o]
  cs <- cs[o]
  s <- s[o]
  if (anyDuplicated(s)) {
    len <- rle(s)$lengths
    id <- rep(seq_along(len), len)
    g <- rep(as.vector(rowsum(g, id)) / len, len)
    cs <- rep(as.vector(rowsum(cs, id)) / len, len)
  }
  cg <- c(0, cumsum(g))
  cc <- c(0, cumsum(cs))
  x <- cc / cc[n + 1L]
  y <- cg / cg[n + 1L]
  area <- sum(diff(x) * (y[-1L] + y[-(n + 1L)]) / 2) - 0.5
  nq <- q * n
  k <- floor(nq + 1e-9)
  h <- pmin(k + 1L, n)
  c(area, (cg[k + 1L] + (nq - k) * g[h]) / n,
    (cc[k + 1L] + (nq - k) * cs[h]) / n)
}
