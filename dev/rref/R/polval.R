# Policy evaluation from doubly robust scores, and the helpers the policy
# and heterogeneity family shares (blproj, cateq, catcal, ratetc, poltr,
# cstcrv, cfrst, ctrhon): the score matrix, the policy matrix, the normal
# interval. .pqsc() is the one place the AIPW scores are formed: a score
# matrix from dmlx() replaces it by passing `score`.

#' Value of a treatment policy
#'
#' Estimates the mean outcome a treatment policy would give, and the
#' difference between the values of two policies: by sample means in a
#' randomised trial, or by doubly robust (augmented inverse-probability
#' weighted, AIPW) scores from the outcome regressions and the propensity
#' (Athey and Wager 2021). A policy gives each row a probability of
#' treatment (0 or 1 for a rule, a share for a lottery); with a score
#' matrix of more than two columns it gives each row one of several actions.
#'
#' It does not learn a policy ([poltr()] does) and does not fit the
#' outcome regressions or the propensity: pass them as `m1`, `m0` and
#' `ps`, predicted for each row by learners fitted without that row's fold
#' (the `pred` of [dmlx()]), or pass the scores. A policy chosen on the
#' rows it is evaluated on has an optimistic value: evaluate on held-out rows.
#'
#' @section Setting, notation and estimand:
#' Row \eqn{i = 1, \dots, n}{i = 1..n} has covariates \eqn{X_i}, a
#' treatment \eqn{D_i \in \{0, 1\}}{D_i in {0, 1}}, potential outcomes
#' \eqn{Y_i(0), Y_i(1)} and the outcome \eqn{Y_i = Y_i(D_i)} (no
#' interference between rows and one version of each treatment: SUTVA).
#' A policy is \eqn{\pi_i \in [0, 1]}{pi_i in [0, 1]}, the probability
#' that row \eqn{i} is treated, fixed given \eqn{X_i}. Its value net of
#' the cost \eqn{c_i} of treating row \eqn{i} is
#' \deqn{V(\pi) = E[\pi_i \{Y_i(1) - c_i\} + (1 - \pi_i) Y_i(0)].}{V(pi) =
#'   E[pi_i (Y_i(1) - c_i) + (1 - pi_i) Y_i(0)].}
#' With \eqn{A} actions, potential outcomes \eqn{Y_i(a)} and a policy
#' matrix \eqn{\pi_{ia}}{pi_ia} with rows summing to 1, \eqn{V(\pi) =
#' E[\sum_a \pi_{ia} \{Y_i(a) - c_{ia}\}]}{V(pi) = E[sum_a pi_ia (Y_i(a) -
#' c_ia)]}.
#'
#' @section Sample means in a trial:
#' Used when `m1`, `m0`, `ps` and `score` are all `NULL`. The rows are
#' grouped into cells \eqn{g} of equal \eqn{(\pi_i, \pi'_i)}{(pi_i,
#' pi'_i)} (the second policy when given), cell \eqn{g} holding the share
#' \eqn{P_g = n_g / n} of the rows, \eqn{n_{dg}}{n_dg} rows of arm
#' \eqn{d} with mean \eqn{\bar Y_{dg}}{Ybar_dg} and variance
#' \eqn{s^2_{dg}}{s2_dg} (divisor \eqn{n_{dg} - 1}{n_dg - 1}):
#' \deqn{\hat V(\pi) = \sum_g P_g \{\pi_g \bar Y_{1g} + (1 - \pi_g)
#'   \bar Y_{0g}\} - n^{-1} \sum_i \pi_i c_i,}{V(pi) = sum_g P_g (pi_g
#'   Ybar_1g + (1 - pi_g) Ybar_0g) - mean(pi_i c_i),}
#' \deqn{\widehat{se}^2 = \sum_g P_g^2 \left\{\pi_g^2
#'   \frac{s^2_{1g}}{n_{1g}} + (1 - \pi_g)^2 \frac{s^2_{0g}}{n_{0g}}
#'   \right\},}{se^2 = sum_g P_g^2 (pi_g^2 s2_1g / n_1g + (1 - pi_g)^2
#'   s2_0g / n_0g),}
#' \deqn{\hat V(\pi) - \hat V(\pi') = \sum_g P_g (\pi_g - \pi'_g)
#'   (\bar Y_{1g} - \bar Y_{0g}) - n^{-1} \sum_i (\pi_i - \pi'_i) c_i,
#'   \quad \widehat{se}^2 = \sum_g P_g^2 (\pi_g - \pi'_g)^2 \left(
#'   \frac{s^2_{1g}}{n_{1g}} + \frac{s^2_{0g}}{n_{0g}}\right).}{V(pi) -
#'   V(pi') = sum_g P_g (pi_g - pi'_g) (Ybar_1g - Ybar_0g) - mean((pi_i -
#'   pi'_i) c_i), se^2 = sum_g P_g^2 (pi_g - pi'_g)^2 (s2_1g / n_1g +
#'   s2_0g / n_0g).}
#' A term with weight 0 is left out, so a rule needs treated rows only
#' where it treats. The shares \eqn{P_g} and the costs are taken as
#' fixed: the standard errors are conditional on the covariates. For a
#' 0/1 rule this is the estimator of the tutorial of the Golub Capital
#' Social Impact Lab (2023, ch. 5). It is unbiased when the treatment was
#' assigned at random with one probability for every row; with a probability
#' that varies with \eqn{X_i}, or observational data, use the scores.
#'
#' @section Doubly robust scores:
#' With \eqn{\hat m_d(x)}{m_d(x)} estimating \eqn{E[Y_i \mid X_i = x,
#' D_i = d]}{E[Y_i | X_i = x, D_i = d]} and \eqn{\hat e(x)}{e(x)}
#' estimating \eqn{P(D_i = 1 \mid X_i = x)}{P(D_i = 1 | X_i = x)},
#' \deqn{\Gamma_{i1} = \hat m_1(X_i) + \frac{D_i \{Y_i - \hat m_1(X_i)\}}{
#'   \hat e(X_i)}, \quad \Gamma_{i0} = \hat m_0(X_i) + \frac{(1 - D_i)
#'   \{Y_i - \hat m_0(X_i)\}}{1 - \hat e(X_i)},}{G_i1 = m_1(X_i) + D_i
#'   (Y_i - m_1(X_i)) / e(X_i), G_i0 = m_0(X_i) + (1 - D_i) (Y_i -
#'   m_0(X_i)) / (1 - e(X_i)),}
#' or the columns of `score` (one per action). With \eqn{v_i = \sum_a
#' \pi_{ia} (\Gamma_{ia} - c_{ia})}{v_i = sum_a pi_ia (G_ia - c_ia)},
#' \deqn{\hat V(\pi) = \frac{1}{n} \sum_i v_i, \quad \widehat{se} =
#'   \left\{\frac{1}{n (n - 1)} \sum_i (v_i - \hat V)^2\right\}^{1/2},}{
#'   V(pi) = mean(v_i), se = sd(v_i) / sqrt(n),}
#' and the difference of two policies is the same with \eqn{v_i - v'_i}.
#' The estimate is consistent and asymptotically normal when the
#' treatment is unconfounded given \eqn{X_i} (\eqn{\{Y_i(0), Y_i(1)\}}{(
#' Y_i(0), Y_i(1))} independent of \eqn{D_i} given \eqn{X_i}), the
#' propensity is bounded away from 0 and 1 (overlap), the nuisances are
#' cross-fitted and the product of their errors is of smaller order than
#' \eqn{n^{-1/2}}{1/sqrt(n)}, and the policy was not chosen on these rows
#' (Athey and Wager 2021). The propensities are used as given: none is trimmed.
#'
#' @section Assumptions:
#' SUTVA throughout; the sample-mean estimator assumes randomisation with
#' one probability of treatment for every row; the score estimator
#' assumes unconfoundedness, overlap, cross-fitted nuisances whose errors
#' multiply to \eqn{o_p(n^{-1/2})}{o_p(n^(-1/2))}, and a policy fixed
#' before these rows were seen. When the policy was learned on the same
#' rows the value is biased upward and the interval too narrow.
#'
#' @section Intervals and test:
#' Each interval is \eqn{\hat V \pm z_{1 - (1 - level)/2}\,
#' \widehat{se}}{V +- qnorm(1 - (1 - level) / 2) se}. For the difference,
#' `z` is the estimate over its standard error and `p` the two-sided
#' normal p-value of the hypothesis of equal values; both are asymptotic.
#'
#' @param y The outcome: one finite number per row. Not needed with
#'   `score`.
#' @param d The treatment received: 0 or 1 per row. Not needed with
#'   `score`.
#' @param pol The policy: the probability of treatment of each row (0 or
#'   1 or `TRUE` and `FALSE` for a rule), one number for every row, or a
#'   matrix of action
#'   probabilities with one column per action; with a `score` of more
#'   than two columns a vector is the action of each row, from 1.
#' @param pol2 `NULL`, or a second policy, as `pol`: the difference
#'   `pol` minus `pol2` is then reported.
#' @inheritParams ctrhon
#' @param score `NULL`, or the matrix of doubly robust scores, one row
#'   per observation and one column per action (untreated then treated
#'   for two), or the result of [dmlx()] with `arm = TRUE` (its `score`);
#'   `y`, `d` and the nuisances are then not used.
#' @param cost The cost of treatment in units of the outcome: one number
#'   or one per row; with more than two actions one per action or a
#'   matrix as `score`. Default 0.
#' @param level The level of the intervals: above 0, below 1. Default 0.95.
#' @return An object of class `polval`, a list: `est`, a data frame with
#'   a row per estimate (`term`: `"value"`, and with `pol2` `"value2"`
#'   and `"diff"`) and columns `est`, `se`, `lo`, `hi`, and `z` and `p`
#'   (the difference only, `NA` elsewhere); `mthd`, `"means"` or
#'   `"scores"`; `n`, the rows; `level`; `cells` (sample means only), a
#'   data frame of the cells with `share`, `n1`, `n0`, `mean1`, `mean0`,
#'   `pol` and `pol2`.
#' @references
#'   Athey, S. and Wager, S. (2021). Policy learning with observational
#'   data. *Econometrica*, 89(1), 133-161. \doi{10.3982/ECTA15732}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [poltr()] to learn a policy, [dmlx()] for the nuisances,
#'   [ratetc()] and [cstcrv()] for rules that rank.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 400
#' x <- runif(n)
#' d <- rbinom(n, 1, 0.5)
#' y <- (x - 0.5) * d + rnorm(n, sd = 0.2)
#' polval(y, d, pol = x > 0.5, pol2 = 0.5)
#' polval(y, d, pol = x > 0.5, m1 = x - 0.5, m0 = 0, ps = 0.5)
#' @export
polval <- function(y = NULL, d = NULL, pol, pol2 = NULL, m1 = NULL,
                   m0 = NULL, ps = NULL, score = NULL, cost = 0,
                   level = 0.95) {
  fn <- "polval"
  lv <- .pqlv(level, fn)
  two <- !is.null(pol2)
  sc <- !(is.null(m1) && is.null(m0) && is.null(ps) && is.null(score))
  if (sc) {
    g <- .pqsc(fn, y, d, m1, m0, ps, score)
    n <- nrow(g)
    g <- g - .pqcs(fn, cost, n, ncol(g))
    pm <- list(.pqpm(fn, pol, n, ncol(g)))
    if (two) pm[[2L]] <- .pqpm(fn, pol2, n, ncol(g), "pol2")
    r <- .pqsv(g, pm)
    cells <- NULL
  } else {
    y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
    n <- length(y)
    d <- .pqvec(d, "d", fn, n)
    if (!all(d %in% c(0, 1))) .ckstop(fn, "`d` must be 0 or 1")
    pv <- list(.pqpm(fn, as.vector(pol), n, 2L)[, 2L])
    if (two) pv[[2L]] <- .pqpm(fn, as.vector(pol2), n, 2L, "pol2")[, 2L]
    f <- .pqmn(fn, y, d, pv, .pqcs(fn, cost, n, 2L)[, 2L])
    r <- f$r
    cells <- f$cells
  }
  if (n < 2L) .ckstop(fn, "at least two rows are needed, got %d", n)
  tm <- c("value", "value2", "diff")[seq_len(ncol(r))]
  out <- list(est = .pqci(tm, r[1L, ], r[2L, ], lv, tm == "diff"),
              mthd = if (sc) "scores" else "means", n = n, level = lv)
  if (!sc) out$cells <- cells
  structure(out, class = "polval")
}

#' @rdname polval
#' @param x A result of `polval()`.
#' @export
print.polval <- function(x, ...) {
  cat("polval: value of a policy by ",
      if (x[["mthd"]] == "means") "sample means" else
        "doubly robust scores", ", ", x[["n"]], " rows\n", sep = "")
  e <- x[["est"]]
  if (all(is.na(e[["z"]]))) e <- e[, 1:5]
  print(e, row.names = FALSE, digits = 4)
  invisible(x)
}

# The n x 2 matrix of AIPW scores (columns g0, g1) from the outcome, the
# 0/1 treatment and the nuisances, or the checked `score` matrix.
.pqsc <- function(fn, y, d, m1, m0, ps, score = NULL, mina = 2L) {
  score <- .pqdml(fn, score)
  if (!is.null(score)) {
    if (!is.matrix(score) || ncol(score) < mina) {
      .ckstop(fn, "`score` must be a numeric matrix with one row per %s",
              "observation and one column per action, at least two")
    }
    g <- .cknum(score, "score", fn, scalar = FALSE)
    dimnames(g) <- list(NULL, colnames(score))
    return(g)
  }
  y <- .cknum(y, "y", fn, scalar = FALSE)
  n <- length(y)
  d <- .cknum(d, "d", fn, scalar = FALSE)
  if (length(d) != n) .ckstop(fn, "`d` must have one value per value of `y`")
  if (!all(d %in% c(0, 1))) .ckstop(fn, "`d` must be 0 or 1")
  if (is.null(m1) || is.null(m0) || is.null(ps)) {
    .ckstop(fn, "`m1`, `m0` and `ps` must all be given, or `score`")
  }
  m1 <- .pqvec(m1, "m1", fn, n)
  m0 <- .pqvec(m0, "m0", fn, n)
  ps <- .pqvec(ps, "ps", fn, n)
  if (any(ps <= 0 | ps >= 1)) {
    .ckstop(fn, "`ps` must be above 0 and below 1")
  }
  cbind(g0 = m0 + (1 - d) * (y - m0) / (1 - ps),
        g1 = m1 + d * (y - m1) / ps)
}

# The result of dmlx(arm = TRUE) given as `score`: its n x 2 scores (g0,
# g1). Anything else is returned as it is.
.pqdml <- function(fn, score) {
  if (!is.list(score) || is.data.frame(score) ||
      !all(c("psia", "psib") %in% names(score))) {
    return(score)
  }
  if (!is.matrix(score[["score"]])) {
    .ckstop(fn, "`score` from dmlx() must come from `arm = TRUE` %s %s",
            "with the average effect",
            "(\"irm\" with \"ate\", \"aipw\", \"tmle\")")
  }
  score[["score"]]
}

# One number per row, or one number for every row.
.pqvec <- function(x, what, fn, n) {
  x <- as.vector(.cknum(x, what, fn, scalar = FALSE))
  if (length(x) == 1L) x <- rep(x, n)
  if (length(x) != n) {
    .ckstop(fn, "`%s` must have one value or one per observation, %d",
            what, n)
  }
  x
}

# A policy as an n x A matrix of action probabilities.
.pqpm <- function(fn, pol, n, a, what = "pol") {
  if (is.logical(pol)) pol <- pol + 0
  p <- .cknum(pol, what, fn, scalar = FALSE)
  if (is.matrix(p)) {
    if (nrow(p) != n || ncol(p) != a) {
      .ckstop(fn, "`%s` as a matrix must have %d rows and %d columns",
              what, n, a)
    }
    if (any(p < 0) || any(abs(rowSums(p) - 1) > 1e-8)) {
      .ckstop(fn, "the rows of `%s` must be probabilities summing to 1",
              what)
    }
    return(p)
  }
  p <- .pqvec(p, what, fn, n)
  if (a == 2L) {
    if (any(p < 0 | p > 1)) {
      .ckstop(fn, "`%s` must be between 0 and 1", what)
    }
    return(cbind(1 - p, p))
  }
  if (any(p != round(p)) || any(p < 1 | p > a)) {
    .ckstop(fn, "`%s` must be an action from 1 to %d, or a matrix", what, a)
  }
  m <- matrix(0, n, a)
  m[cbind(seq_len(n), p)] <- 1
  m
}

# The cost of each action at each row, n x A: nothing for the first
# action of two.
.pqcs <- function(fn, cost, n, a) {
  cs <- .cknum(cost, "cost", fn, scalar = FALSE)
  if (is.matrix(cs)) {
    if (nrow(cs) != n || ncol(cs) != a) {
      .ckstop(fn, "`cost` as a matrix must have %d rows and %d columns",
              n, a)
    }
    return(cs)
  }
  if (a == 2L) return(cbind(0, .pqvec(cs, "cost", fn, n)))
  if (length(cs) == 1L) cs <- rep(cs, a)
  if (length(cs) != a) {
    .ckstop(fn, "`cost` must be one number, one per action (%d) or a matrix",
            a)
  }
  matrix(cs, n, a, byrow = TRUE)
}

.pqlv <- function(level, fn) {
  lv <- .cknum(level, "level", fn)
  if (lv <= 0 || lv >= 1) .ckstop(fn, "`level` must be above 0 and below 1")
  lv
}

# Estimates with normal intervals; z and two-sided p where `test`.
.pqci <- function(term, est, se, lv, test = rep(FALSE, length(est))) {
  q <- stats::qnorm(1 - (1 - lv) / 2)
  z <- ifelse(test, est / se, NA_real_)
  data.frame(term = term, est = est, se = se, lo = est - q * se,
             hi = est + q * se, z = z, p = 2 * stats::pnorm(-abs(z)),
             stringsAsFactors = FALSE)
}

# The sample-mean estimator in a trial: cells of rows with the same
# (pol, pol2); pv a list of one or two probability vectors.
.pqmn <- function(fn, y, d, pv, cs) {
  n <- length(y)
  key <- do.call(paste, c(lapply(pv, format, digits = 17), sep = "\r"))
  cl <- match(key, unique(key))
  nc <- max(cl)
  f1 <- factor(cl[d == 1], seq_len(nc))
  f0 <- factor(cl[d == 0], seq_len(nc))
  st <- function(v, f) {
    k <- as.vector(table(f))
    m <- as.vector(tapply(v, f, mean))
    s <- as.vector(tapply(v, f, stats::var))
    list(n = k, m = m, v = s / k)
  }
  a1 <- st(y[d == 1], f1)
  a0 <- st(y[d == 0], f0)
  sh <- tabulate(cl, nc) / n
  pc <- lapply(pv, function(p) p[match(seq_len(nc), cl)])
  cells <- data.frame(share = sh, n1 = a1$n, n0 = a0$n, mean1 = a1$m,
                      mean0 = a0$m)
  # a weight c1 on the treated mean and c0 on the control mean per cell
  lin <- function(c1, c0) {
    if (any(c1 != 0 & a1$n < 2) || any(c0 != 0 & a0$n < 2)) {
      .ckstop(fn, "a group of rows with one value of the policy has %s",
              "fewer than two rows in an arm it needs")
    }
    tm <- function(w, a) ifelse(w == 0, 0, w * a$m)
    tv <- function(w, a) ifelse(w == 0, 0, w^2 * a$v)
    c(sum(sh * (tm(c1, a1) + tm(c0, a0))),
      sqrt(sum(sh^2 * (tv(c1, a1) + tv(c0, a0)))))
  }
  r <- vapply(pc, function(p) lin(p, 1 - p), c(0, 0))
  for (k in seq_along(pv)) {
    r[1L, k] <- r[1L, k] - mean(pv[[k]] * cs)
    cells[[c("pol", "pol2")[k]]] <- pc[[k]]
  }
  if (length(pv) == 2L) {
    dp <- pc[[1L]] - pc[[2L]]
    df <- lin(dp, -dp)
    df[1L] <- df[1L] - mean((pv[[1L]] - pv[[2L]]) * cs)
    r <- cbind(r, df)
  }
  list(r = r, cells = cells)
}

# The score estimator: g the n x A scores net of cost, pm a list of one
# or two n x A policy matrices.
.pqsv <- function(g, pm) {
  v <- lapply(pm, function(p) rowSums(p * g))
  if (length(pm) == 2L) v[[3L]] <- v[[1L]] - v[[2L]]
  n <- nrow(g)
  vapply(v, function(u) c(mean(u), stats::sd(u) / sqrt(n)), c(0, 0))
}
