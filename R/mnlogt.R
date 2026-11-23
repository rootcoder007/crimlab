#' Multinomial logit
#'
#' An outcome with unordered categories (the result of a stop: warning,
#' citation, arrest; the release decision; the disposition; the type of
#' sentence) regressed on covariates by the baseline-category logit,
#' fitted by maximum likelihood: each category but the reference has its
#' own intercept and slopes, the log odds of that category against the
#' reference. [gologt()] and [acatlg()] need an ordered outcome; here the
#' order of the categories does not matter, and changing the reference
#' only re-expresses the same fit. Reported are the coefficients with
#' relative-risk ratios, likelihood-ratio and Wald tests of each
#' covariate, average marginal effects on each category's probability and
#' predicted probabilities at given profiles.
#'
#' It does not fit covariates that vary by category (the conditional
#' logit), does not test the independence of irrelevant alternatives,
#' and does not penalise the likelihood: under separation it reports that
#' there is no finite estimate.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i \in
#' \{1, \dots, K\}}{y_i in 1, ..., K} (category 1 the reference `ref`),
#' the row \eqn{x_i \in \mathbb{R}^p}{x_i in R^p} of the design (a 1, then
#' the covariates; a factor or text column contributes an indicator of
#' each of its levels but the first), a fixed case weight \eqn{w_i \ge
#' 0}{w_i >= 0} (1 without `w`) and, with `clus`, a cluster \eqn{g(i) \in
#' \{1, \dots, G\}}{g(i) in 1, ..., G}. \eqn{W = \sum_i w_i}{W = sum_i
#' w_i}. The outcomes are random, the covariates and weights fixed. The
#' model is
#' \deqn{\pi_{ik} = P(y_i = k \mid x_i) = \frac{\exp(x_i^\top\beta_k)}{
#' \sum_{l = 1}^{K} \exp(x_i^\top\beta_l)}, \qquad \beta_1 = 0,}{pi_ik =
#' P(y_i = k | x_i) = exp(x_i'b_k) / sum_l exp(x_i'b_l), b_1 = 0,}
#' with parameter \eqn{\theta = (\beta_2^\top, \dots,
#' \beta_K^\top)^\top}{theta = (b_2', ..., b_K')'} of length \eqn{q = (K -
#' 1)p}{q = (K - 1) p}, category by category: the order of `coef` and
#' `vcov`. Then \eqn{\log(\pi_{ik} / \pi_{i1}) = x_i^\top\beta_k}{log(pi_ik
#' / pi_i1) = x_i'b_k}, and \eqn{\exp(\beta_{kj})}{exp(b_kj)} (`rrr`, the
#' relative-risk ratio) multiplies the odds of category \eqn{k} against
#' the reference per unit of covariate \eqn{j}. With another reference
#' \eqn{r} the coefficients are \eqn{\beta_k - \beta_r}{b_k - b_r}. A
#' positive \eqn{\beta_{kj}}{b_kj} does not by itself say that
#' \eqn{\pi_{ik}}{pi_ik} rises with the covariate: that depends on the
#' other categories' slopes, and is what `ame` reports.
#'
#' @section Estimator:
#' \eqn{\hat\theta}{theta^} maximises the weighted log-likelihood
#' \deqn{\ell(\theta) = \sum_{i = 1}^{n} w_i \log \pi_{i y_i},}{l(theta) =
#' sum_i w_i log pi_(i y_i),}
#' which is concave. Its score and information (minus its Hessian, which
#' does not depend on \eqn{y}) are, in blocks for categories \eqn{k, l
#' \ge 2}{k, l >= 2},
#' \deqn{U_k = \sum_i w_i \{1(y_i = k) - \pi_{ik}\}\, x_i, \qquad A_{kl} =
#' \sum_i w_i\, \pi_{ik}\{1(k = l) - \pi_{il}\}\, x_i x_i^\top.}{U_k =
#' sum_i w_i (1(y_i = k) - pi_ik) x_i, A_kl = sum_i w_i pi_ik (1(k = l) -
#' pi_il) x_i x_i'.}
#'
#' @section Variance and intervals:
#' Without `clus`, \eqn{\hat V = A(\hat\theta)^{-1}}{V = A(theta^)^-1},
#' the inverse of the observed (here also expected) information. With
#' `clus`, the cluster sandwich
#' \deqn{\hat V = \frac{G}{G - 1}\, A^{-1} \Big(\sum_{g = 1}^{G} s_g
#' s_g^\top\Big) A^{-1}, \qquad s_g = \sum_{i:\, g(i) = g} w_i\,
#' \{1(y_i = k) - \pi_{ik}\}_{k = 2}^{K} \otimes x_i,}{V = G / (G - 1)
#' A^-1 (sum_g s_g s_g') A^-1, s_g = sum over i in g of w_i (1(y_i = k) -
#' pi_ik)_(k = 2..K) (x) x_i,}
#' at \eqn{\hat\theta}{theta^}, with no further correction for the number
#' of parameters. `se` is the square root of the diagonal; `z` \eqn{=
#' \hat\beta / se}{= b / se} and `p` \eqn{= 2\Phi(-|z|)}{= 2 pnorm(-|z|)}
#' test \eqn{\beta_{kj} = 0}{b_kj = 0} (two-sided, asymptotic normal);
#' the interval of `rrr` is \eqn{\exp(\hat\beta \pm z_{(1 + c)/2}\,
#' se)}{exp(b +- qnorm((1 + c) / 2) se)} at `level` \eqn{c}.
#'
#' @section Tests and fit statistics:
#' For covariate \eqn{j} with columns \eqn{C_j} of the design (one, or a
#' factor's indicators) and \eqn{d_j = (K - 1)|C_j|}{d_j = (K - 1) |C_j|},
#' `test` gives, for the hypothesis that all its coefficients are 0, the
#' likelihood-ratio statistic and the Wald statistic,
#' \deqn{LR_j = 2\{\ell(\hat\theta) - \ell(\hat\theta_{-j})\}, \qquad
#' W_j = \hat\theta_j^\top \hat V_{jj}^{-1} \hat\theta_j,}{LR_j = 2
#' (l(theta^) - l(theta^_(-j))), W_j = theta^_j' V_jj^-1 theta^_j,}
#' \eqn{\hat\theta_{-j}}{theta^_(-j)} the maximum without the columns
#' \eqn{C_j} (a second fit) and \eqn{\hat\theta_j}{theta^_j},
#' \eqn{\hat V_{jj}}{V_jj} the coefficients of \eqn{C_j} and their block
#' of \eqn{\hat V}{V}; both are referred to \eqn{\chi^2_{d_j}}{chi-square
#' on d_j df} (asymptotic; `p` and `pw`). `lr` is the test of all slopes,
#' \eqn{2(\ell - \ell_0)}{2 (l - l0)} on \eqn{q - (K - 1)} degrees of
#' freedom, with the log-likelihood of the model with intercepts only in
#' closed form,
#' \deqn{\ell_0 = \sum_{k = 1}^{K} W_k \log(W_k / W), \qquad W_k =
#' \sum_{i:\, y_i = k} w_i.}{l0 = sum_k W_k log(W_k / W), W_k = sum of w_i
#' over y_i = k.}
#' The likelihood-ratio tests take the rows as independent: with `clus`
#' read the Wald columns, which use the sandwich. In `fit`, McFadden's
#' \eqn{R^2 = 1 - \ell / \ell_0}{R2 = 1 - l / l0}, \eqn{AIC = -2\ell +
#' 2q}{AIC = -2 l + 2 q} and \eqn{BIC = -2\ell + q \log W}{BIC = -2 l + q
#' log W} (\eqn{W = n} without weights).
#'
#' @section Marginal effects and predicted probabilities:
#' `ame` is the average effect of each column \eqn{j} of the design on
#' each \eqn{\pi_k}{pi_k}, every other covariate as observed. For a column
#' that is not 0/1 it is the average derivative,
#' \deqn{AME_{jk} = \frac{1}{W}\sum_i w_i\, \pi_{ik}\Big(\beta_{kj} -
#' \sum_{l = 1}^{K} \pi_{il} \beta_{lj}\Big);}{AME_jk = (1 / W) sum_i w_i
#' pi_ik (b_kj - sum_l pi_il b_lj);}
#' for a 0/1 column, or the indicator of a factor's level, the average
#' discrete change
#' \deqn{AME_{jk} = \frac{1}{W}\sum_i w_i\, \{\pi_k(x_i^{(1)}) -
#' \pi_k(x_i^{(0)})\},}{AME_jk = (1 / W) sum_i w_i (pi_k(x_i^(1)) -
#' pi_k(x_i^(0))),}
#' \eqn{x_i^{(1)}}{x_i^(1)} and \eqn{x_i^{(0)}}{x_i^(0)} the row with the
#' column at 1 and at 0 (the factor's other indicators at 0 in both: the
#' level against the first level). The effects of a column sum to 0 over
#' \eqn{k}. With `at`, `prob` holds \eqn{\pi_k(x)}{pi_k(x)} at each
#' profile. Standard errors are by the delta method, \eqn{\sqrt{g^\top
#' \hat V g}}{sqrt(g' V g)}, with the analytic gradient \eqn{g} in
#' \eqn{\theta}{theta} built from
#' \deqn{\frac{\partial \pi_k(x)}{\partial \beta_l} = \pi_k(x)\{1(k = l) -
#' \pi_l(x)\}\, x,}{d pi_k(x) / d b_l = pi_k(x) (1(k = l) - pi_l(x)) x,}
#' the covariates held fixed (their sampling is not accounted for).
#' Intervals are estimate \eqn{\pm z\, se}{+- z se}, for `prob` cut at 0
#' and 1; `z` and `p` of `ame` are as for the coefficients.
#'
#' @section Algorithm:
#' Newton-Raphson on the full \eqn{q \times q}{q x q} block system,
#' \eqn{\theta \leftarrow \theta + t A^{-1} U}{theta <- theta + t A^-1 U}
#' (by the Cholesky factor of \eqn{A}), from \eqn{\theta = 0}{theta = 0},
#' with \eqn{t = 1} halved (at most 30 times) while the step lowers
#' \eqn{\ell}{l}. It stops, converged (`conv` 1), when no coefficient
#' moves by more than \eqn{10^{-10}(1 + |\theta_j|)}{1e-10 (1 +
#' |theta_j|)}; at `maxit` steps, with a warning (`conv` 0); or on
#' separation (below). The probabilities are computed by the log-sum-exp,
#' so large linear predictors do not overflow. A step costs \eqn{O(n p^2
#' K^2 + q^3)}{O(n p^2 K^2 + q^3)}; the tests of the covariates add one
#' fit each.
#'
#' @section Assumptions:
#' The rows are independent given the covariates (or, with `clus`,
#' independent between clusters, any dependence within; the sandwich
#' needs many clusters), the log odds of each category against the
#' reference are linear in \eqn{x}, and the weights are frequencies (a
#' row of weight 2 counts as two rows, in the estimates and the model
#' covariance alike; for sampling weights use the sandwich with `clus`).
#' The model implies that the odds between two categories do not depend
#' on which other categories exist (independence of irrelevant
#' alternatives); this is not tested. Tests and intervals are
#' asymptotic. With a misspecified mean the coefficients describe the
#' closest model in Kullback-Leibler divergence and only the sandwich
#' covariance remains valid.
#'
#' @section Edge cases:
#' Missing values are refused, not dropped. Rows of weight 0 are left out
#' (`n` counts the rows used). A category with no row is dropped with a
#' note; with two categories the fit is the logistic regression. The
#' categories are the levels of a factor in their order, else the sorted
#' distinct values (text in the order of its bytes, as `sort(method =
#' "radix")`, the same in every locale); a factor covariate's first level
#' is its reference, a text covariate's its first value in that order. A
#' column of the design that is constant or a combination of the others
#' is refused by name. When a covariate separates a category from the
#' reference (completely, or but for ties) the likelihood has no maximum
#' and the coefficients concerned run off: the steps stop when, twice
#' running, \eqn{\ell}{l} rose by no more than \eqn{10^{-10}(1 +
#' |\ell|)}{1e-10 (1 + |l|)} while a coefficient still moved by more than
#' \eqn{10^{-3}(1 + |\theta_j|)}{1e-3 (1 + |theta_j|)} (a heuristic sign
#' of separation, not a proof), or when \eqn{A} is no longer positive
#' definite; `conv` is 0 and a warning and `notes` name the coefficients
#' still moving, whose estimates and standard errors are not to be used.
#'
#' @section Other software:
#' The estimates are those of `nnet::multinom()` (which stops earlier by
#' default: tighten its `reltol`) and of Stata's `mlogit` with
#' `baseoutcome()` set to `ref` (Stata's default base is the most frequent
#' category; here the first), `rrr` its `rrr` option, `clus` its
#' `vce(cluster)` with the same \eqn{G / (G - 1)} factor, and `ame` and
#' `prob` what `margins, dydx(*)` and `margins, at()` report after it for
#' each outcome.
#'
#' Errors: `data` not a data frame with rows; `y`, `x`, `clus` or `w` not
#' columns of it, or with missing values; fewer than two categories with
#' rows; `ref` not a category; a column of the design that is constant or
#' a combination of the others (named); weights that are negative or all
#' 0; fewer than two clusters; `at` without a column for a covariate or
#' with a level the fit has not seen; `level` outside (0, 1); `maxit` not
#' a whole number from 1 to 10000.
#'
#' @param data A data frame, one row per decision.
#' @param y The name of the outcome column: a factor, text, or numbers;
#'   each distinct value is a category.
#' @param x The names of the covariate columns: numbers or logicals (one
#'   column each), or factors and text (an indicator of each level but the
#'   first).
#' @param ref `NULL` for the first category (the first level of a factor,
#'   else the smallest value), or the category the others are compared
#'   with.
#' @param clus `NULL`, or the name of the column of clusters (officers,
#'   judges, courts) for the cluster-robust covariance.
#' @param w `NULL`, or the name of the column of case weights, from 0.
#' @param at `NULL`, or a data frame of covariate profiles, one per row,
#'   with a column for every covariate in `x`, for predicted
#'   probabilities.
#' @param level The level of the intervals.
#' @param maxit The most Newton steps.
#' @return An object of class `mnlogt`, a list: `coef`, one row per
#'   category but the reference and term (`out`, `term`, `est`, `se`, `z`,
#'   `p`, `rrr`, and `lo`, `hi`, the interval of `rrr`); `test`, one row
#'   per covariate (`term`, `lr`, `df`, `p`, `wald`, `pw`); `lr`, the test
#'   of the model (`stat`, `df`, `p`); `fit` (`loglik`, `null`, `r2`,
#'   `aic`, `bic`, `iter`, `conv`, 1 when converged); `ame`, one row per
#'   column of the design and category (`term`, `lev`, `est`, `se`, `z`,
#'   `p`, `lo`, `hi`); `prob`, `NULL` or one row per profile of `at` and
#'   category (`prof`, `lev`, `p`, `se`, `lo`, `hi`); `vcov`, named
#'   `out:term`; `lev`, the categories, the reference first; `ref`; `n`,
#'   the rows used; `ncl`, the clusters (`NA` without `clus`); `level`;
#'   `notes`.
#' @references
#'   McFadden, D. (1974). Conditional logit analysis of qualitative choice
#'   behavior. In P. Zarembka (ed.), *Frontiers in Econometrics*, 105-142.
#'   Academic Press. (The model and its likelihood.)
#'
#'   Agresti, A. (2013). *Categorical Data Analysis* (3rd ed.), chapter 8.
#'   Wiley. (The baseline-category logit, its score and information.)
#' @seealso [gologt()] and [acatlg()] for ordered outcomes, [lgtreg()] for
#'   two categories, [mlvlgt()] for decisions nested in decision makers.
#' @examples
#' set.seed(4)
#' n <- 400
#' d <- data.frame(night = rbinom(n, 1, 0.4), age = rnorm(n))
#' e2 <- -0.3 + 0.8 * d$night - 0.4 * d$age
#' e3 <- -1 + 1.2 * d$night + 0.3 * d$age
#' u <- runif(n) * (1 + exp(e2) + exp(e3))
#' d$out <- c("warning", "citation", "arrest")[1 + (u > 1) +
#'                                               (u > 1 + exp(e2))]
#' r <- mnlogt(d, "out", c("night", "age"), ref = "warning",
#'             at = data.frame(night = 0:1, age = 0))
#' r
#' r$ame
#' r$prob
#' try(mnlogt(d, "out", "night", ref = "release"))
#' @export
mnlogt <- function(data, y, x, ref = NULL, clus = NULL, w = NULL,
                   at = NULL, level = 0.95, maxit = 100) {
  f <- "mnlogt"
  d <- .mnldat(data, y, x, ref, clus, w, f)
  level <- .xpopen(level, "level", f)
  maxit <- .cknum(maxit, "maxit", f, min = 1, max = 10000, whole = TRUE)
  xa <- if (!is.null(at)) .mdlat(at, d$ds, f)
  K <- length(d$lev)
  k <- .mnlfit(d$X, d$yc, d$w, K, maxit)
  v <- .mnlvc(d, k)
  z <- stats::qnorm(0.5 + 0.5 * level)
  nm <- paste(rep(d$lev[-1L], each = ncol(d$X)), colnames(d$X), sep = ":")
  dimnames(v) <- list(nm, nm)
  ll0 <- .mnlnul(d$yc, d$w)
  q <- length(k$b)
  lr <- 2 * (k$ll - ll0)
  nt <- c(d$notes, .mnlwrn(k, nm, maxit, f))
  out <- list(
    coef = .mnlcf(k$b, v, d, z),
    test = .mnltst(d, k, v, maxit),
    lr = c(stat = lr, df = q - (K - 1),
           p = stats::pchisq(lr, q - (K - 1), lower.tail = FALSE)),
    fit = c(loglik = k$ll, null = ll0, r2 = 1 - k$ll / ll0,
            aic = -2 * k$ll + 2 * q, bic = -2 * k$ll + q * log(sum(d$w)),
            iter = k$iter, conv = k$conv),
    ame = .mnlame(d, k, v, z),
    prob = if (!is.null(xa)) .mnlprb(xa, k, v, d$lev, z),
    vcov = v, lev = d$lev, ref = d$lev[[1L]], n = length(d$yc),
    ncl = if (is.null(d$g)) NA_integer_ else max(d$g), level = level,
    notes = as.character(nt)
  )
  structure(out, class = "mnlogt")
}

#' @rdname mnlogt
#' @param ... Not used.
#' @export
print.mnlogt <- function(x, ...) {
  f <- x[["fit"]]
  l <- x[["lr"]]
  cat("mnlogt: multinomial logit, ", x[["n"]], " rows, ",
      length(x[["lev"]]), " categories (reference ", x[["ref"]],
      "); log-likelihood ", format(signif(f[["loglik"]], 6)),
      if (f[["conv"]] != 1) " (not converged)", "\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  cat("against intercepts only: LR ", format(signif(l[["stat"]], 4)),
      " on ", l[["df"]], " df, p ", format(signif(l[["p"]], 3)),
      "; McFadden R2 ", format(signif(f[["r2"]], 3)),
      if (!is.na(x[["ncl"]])) {
        paste0("; standard errors clustered, ", x[["ncl"]], " clusters")
      }, "\n", sep = "")
  if (length(x[["notes"]])) {
    cat(paste0("note: ", x[["notes"]], "\n"), sep = "")
  }
  invisible(x)
}

# ---- the design shared by mnlogt(), mlvlgt() and qntreg() ----

#' The design of the covariates x (a data frame, or a numeric matrix) with
#' an intercept: a number or logical column enters as itself, a factor or
#' text column as an indicator of each level but the first, named by the
#' column and the level. Returns X; asg, the covariate of each column (0
#' the intercept); fac, whether the column is an indicator of a level;
#' var, the covariates; xl, the levels of each (NULL for numbers).
#' @noRd
.mdlx <- function(x, n, fn, what = "x") {
  if (is.matrix(x) && (is.numeric(x) || is.logical(x))) {
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x) || nrow(x) != n) {
    .ckstop(fn, "`%s` must be a data frame or numeric matrix with %d row(s)",
            what, n)
  }
  nm <- names(x)
  nm[!nzchar(nm)] <- paste0("x", which(!nzchar(nm)))
  if (anyDuplicated(nm)) {
    .ckstop(fn, "`%s` has two columns named %s", what, nm[anyDuplicated(nm)])
  }
  names(x) <- nm
  xl <- lapply(x, function(v) {
    if (is.factor(v)) levels(droplevels(v))
    else if (is.character(v)) sort(unique(v), method = "radix")
  })
  .mdlbld(x, xl, fn, what)
}

#' The design of x with the levels xl (.mdlx(), and the profiles of `at`).
#' @noRd
.mdlbld <- function(x, xl, fn, what) {
  n <- nrow(x)
  cols <- list(`(Intercept)` = rep(1, n))
  asg <- 0L
  fac <- FALSE
  for (j in seq_along(x)) {
    cj <- .mdlcol(x[[j]], names(x)[[j]], xl[[j]], fn, what)
    cols <- c(cols, cj)
    asg <- c(asg, rep(j, length(cj)))
    fac <- c(fac, rep(!is.null(xl[[j]]), length(cj)))
  }
  X <- do.call(cbind, cols)
  if (anyDuplicated(colnames(X))) {
    .ckstop(fn, "`%s` gives two columns named %s", what,
            colnames(X)[anyDuplicated(colnames(X))])
  }
  list(X = X, asg = asg, fac = fac, var = names(x), xl = xl)
}

#' The columns of one covariate v named k: itself (numbers, logicals), or
#' the indicators of the levels l but the first.
#' @noRd
.mdlcol <- function(v, k, l, fn, what) {
  if (is.null(l)) {
    ok <- (is.numeric(v) || is.logical(v)) && !is.object(v) &&
      all(is.finite(v))
    if (!ok) {
      .ckstop(fn, "column `%s` of `%s` must be finite numbers%s", k, what,
              if (what == "x") ", text, logicals or a factor" else "")
    }
    return(stats::setNames(list(as.numeric(v)), k))
  }
  v <- as.character(v)
  if (anyNA(v) || !all(v %in% l)) {
    .ckstop(fn, "column `%s` of `%s` must be one of %s", k, what,
            toString(l))
  }
  r <- lapply(l[-1L], function(u) as.numeric(v == u))
  stats::setNames(r, paste0(k, l[-1L]))
}

#' The design at the profiles `at`: a data frame with a column for every
#' covariate of the fit, text at levels the fit has seen.
#' @noRd
.mdlat <- function(at, ds, fn) {
  at <- .axdat(at, fn, "at")
  miss <- setdiff(ds$var, names(at))
  if (length(miss)) .ckstop(fn, "`at` has no column for %s", toString(miss))
  a <- at[ds$var]
  if (anyNA(a)) .ckstop(fn, "`at` has missing values")
  .mdlbld(a, ds$xl, fn, "at")$X
}

#' Refuses a design whose columns are not linearly independent, naming
#' those that are constant or a combination of the ones before them.
#' @noRd
.mdlrk <- function(X, fn) {
  q <- qr(X)
  if (q$rank < ncol(X)) {
    bad <- colnames(X)[sort(q$pivot[-seq_len(q$rank)])]
    .ckstop(
      fn,
      "column(s) %s of the design: constant, or a combination of the others",
      toString(bad)
    )
  }
  invisible(X)
}

#' Case weights: NULL (1 for every row) or one number from 0 per row, not
#' all 0.
#' @noRd
.mdlw <- function(w, n, fn) {
  if (is.null(w)) return(rep(1, n))
  w <- .cknum(w, "w", fn, scalar = FALSE, min = 0)
  if (length(w) != n) .ckstop(fn, "`w` must have one value per row")
  if (!any(w > 0)) .ckstop(fn, "`w` is 0 throughout")
  as.vector(w)
}

# ---- mnlogt() ----

#' The data of mnlogt(): the design X, the outcome codes yc (0 the
#' reference), the categories lev (reference first), the weights, the
#' cluster codes g (NULL without), the design's description ds and notes.
#' Rows of weight 0 are left out.
#' @noRd
.mnldat <- function(data, y, x, ref, clus, w, f) {
  dd <- .axdat(data, f)
  .axcols(dd, y, "y", f, n = 1L)
  .axcols(dd, x, "x", f)
  .axcols(dd, clus, "clus", f, n = 1L, null = TRUE)
  .axcols(dd, w, "w", f, n = 1L, null = TRUE)
  wt <- .mdlw(if (!is.null(w)) dd[[w]], nrow(dd), f)
  dd <- dd[wt > 0, , drop = FALSE]
  wt <- wt[wt > 0]
  yv <- dd[[y]]
  if (!is.atomic(yv) && !is.factor(yv)) {
    .ckstop(f, "column `%s` must be a factor, text or numbers", y)
  }
  all <- if (is.factor(yv)) {
    levels(yv)
  } else {
    as.character(sort(unique(yv), method = "radix"))
  }
  s <- as.character(yv)
  lev <- all[all %in% s]
  notes <- if (length(lev) < length(all)) {
    sprintf("categor%s with no rows dropped: %s",
            if (length(all) - length(lev) > 1L) "ies" else "y",
            toString(setdiff(all, lev)))
  }
  if (length(lev) < 2L) {
    .ckstop(f, "column `%s` must have at least two categories with rows", y)
  }
  lev <- .mnlref(ref, lev, f)
  ds <- .mdlx(dd[x], nrow(dd), f)
  .mdlrk(ds$X, f)
  g <- if (!is.null(clus)) as.integer(factor(.clkey(dd[[clus]])))
  if (!is.null(g) && max(g) < 2L) {
    .ckstop(f, "column `%s` must hold at least two clusters", clus)
  }
  list(X = ds$X, yc = match(s, lev) - 1L, lev = lev, w = wt, g = g, ds = ds,
       notes = notes)
}

#' The categories with the reference first.
#' @noRd
.mnlref <- function(ref, lev, f) {
  if (is.null(ref)) return(lev)
  ok <- is.atomic(ref) && length(ref) == 1L && !is.na(ref) &&
    as.character(ref) %in% lev
  if (!ok) {
    .ckstop(f, "`ref` must be one of the categories: %s", toString(lev))
  }
  c(as.character(ref), setdiff(lev, as.character(ref)))
}

#' The probabilities (n x K, the reference first) at the coefficients B (p
#' x (K - 1)) and the log of each, by the log-sum-exp.
#' @noRd
.mnlp <- function(X, B) {
  e <- cbind(0, X %*% B)
  m <- do.call(pmax, as.data.frame(e))
  lp <- e - m - log(rowSums(exp(e - m)))
  list(p = exp(lp), lp = lp)
}

#' The weighted log-likelihood at B.
#' @noRd
.mnlll <- function(X, B, yc, w) {
  sum(w * .mnlp(X, B)$lp[cbind(seq_along(yc), yc + 1L)])
}

#' The information matrix at the probabilities P, category-major.
#' @noRd
.mnlinf <- function(X, P, w) {
  p <- ncol(X)
  J <- ncol(P) - 1L
  A <- matrix(0, p * J, p * J)
  for (a in seq_len(J)) {
    for (b in seq_len(a)) {
      h <- crossprod(X * (w * P[, a + 1L] * ((a == b) - P[, b + 1L])), X)
      ia <- (a - 1L) * p + seq_len(p)
      ib <- (b - 1L) * p + seq_len(p)
      A[ia, ib] <- h
      A[ib, ia] <- t(h)
    }
  }
  A
}

#' The residuals y - p of the categories but the reference (n x (K - 1)).
#' @noRd
.mnlres <- function(P, yc) {
  J <- ncol(P) - 1L
  outer(yc, seq_len(J), "==") - P[, -1L, drop = FALSE]
}

#' Newton-Raphson for the multinomial logit: b (category-major), the
#' log-likelihood, iter, conv (1 converged, 0 not), sep (the indices of
#' the coefficients still moving when the log-likelihood had stopped
#' rising: separation), sing (the information was not positive definite).
#' @noRd
.mnlfit <- function(X, yc, w, K, maxit) {
  p <- ncol(X)
  J <- K - 1L
  B <- matrix(0, p, J)
  ll <- .mnlll(X, B, yc, w)
  st <- list(conv = 0, sep = integer(0), sing = FALSE, flat = 0L)
  it <- 0L
  while (it < maxit && st$conv == 0 && !st$sing && !length(st$sep)) {
    it <- it + 1L
    P <- .mnlp(X, B)$p
    g <- as.vector(crossprod(X, w * .mnlres(P, yc)))
    L <- tryCatch(chol(.mnlinf(X, P, w)), error = function(e) NULL)
    if (is.null(L)) {
      st$sing <- TRUE
      break
    }
    s <- backsolve(L, backsolve(L, g, transpose = TRUE))
    h <- .mnlhalf(X, B, s, yc, w, ll)
    mv <- abs(h$B - B) / (1 + abs(B))
    st <- .mnlstop(st, mv, h$ll - ll, ll)
    B <- h$B
    ll <- h$ll
  }
  list(b = as.vector(B), B = B, ll = ll, iter = it, conv = st$conv,
       sep = st$sep, sing = st$sing)
}

#' The step s from B, halved while it lowers the log-likelihood.
#' @noRd
.mnlhalf <- function(X, B, s, yc, w, ll) {
  t <- 1
  for (k in 0:30) {
    B1 <- B + t * s
    l1 <- .mnlll(X, B1, yc, w)
    if (is.finite(l1) && l1 >= ll - 1e-12 * (1 + abs(ll))) break
    t <- t / 2
  }
  if (!is.finite(l1) || l1 < ll - 1e-12 * (1 + abs(ll))) {
    return(list(B = B, ll = ll))
  }
  list(B = B1, ll = l1)
}

#' The state after a step that moved the coefficients by mv (relative) and
#' the log-likelihood by dl: converged when nothing moves; separated when,
#' twice running, the log-likelihood has stopped rising while a
#' coefficient still moves by more than 1e-3 (1 + |b|).
#' @noRd
.mnlstop <- function(st, mv, dl, ll) {
  if (max(mv) <= 1e-10) {
    st$conv <- 1
    return(st)
  }
  if (dl <= 1e-10 * (1 + abs(ll)) && max(mv) > 1e-3) {
    st$flat <- st$flat + 1L
    if (st$flat >= 2L) st$sep <- which(as.vector(mv) > 1e-3)
  } else {
    st$flat <- 0L
  }
  st
}

#' The covariance: the inverse information, or the cluster sandwich; NA
#' throughout when the information is not positive definite.
#' @noRd
.mnlvc <- function(d, k) {
  P <- .mnlp(d$X, k$B)$p
  A <- .mnlinf(d$X, P, d$w)
  L <- tryCatch(chol(A), error = function(e) NULL)
  if (is.null(L)) return(matrix(NA_real_, nrow(A), ncol(A)))
  v <- chol2inv(L)
  if (is.null(d$g)) return(v)
  r <- d$w * .mnlres(P, d$yc)
  S <- do.call(cbind, lapply(seq_len(ncol(r)), function(a) d$X * r[, a]))
  S <- rowsum(S, d$g)
  G <- nrow(S)
  v %*% crossprod(S) %*% v * (G / (G - 1))
}

#' The log-likelihood with intercepts only.
#' @noRd
.mnlnul <- function(yc, w) {
  W <- drop(rowsum(w, yc))
  sum(W * log(W / sum(W)))
}

#' The warning and the note of a fit that did not converge.
#' @noRd
.mnlwrn <- function(k, nm, maxit, f) {
  if (k$conv == 1) return(NULL)
  m <- if (length(k$sep)) {
    sprintf(paste0(
      "the outcome is separated: %s had no finite estimate after %d ",
      "steps (the log-likelihood had stopped rising)"
    ), toString(nm[k$sep]), k$iter)
  } else if (k$sing) {
    sprintf(paste0(
      "the information matrix was not positive definite at step %d: ",
      "the outcome is separated, or a category has too few rows"
    ), k$iter)
  } else {
    sprintf("no convergence in %d steps: raise `maxit`", maxit)
  }
  warning(f, ": ", m, ".", call. = FALSE)
  m
}

#' The table of coefficients.
#' @noRd
.mnlcf <- function(b, v, d, z) {
  se <- unname(sqrt(diag(v)))
  data.frame(
    out = rep(d$lev[-1L], each = ncol(d$X)),
    term = rep(colnames(d$X), length(d$lev) - 1L),
    est = b, se = se, z = b / se, p = 2 * stats::pnorm(-abs(b / se)),
    rrr = exp(b), lo = exp(b - z * se), hi = exp(b + z * se)
  )
}

#' The tests of each covariate: likelihood ratio (a fit without it) and
#' Wald (with the covariance v).
#' @noRd
.mnltst <- function(d, k, v, maxit) {
  p <- ncol(d$X)
  J <- length(d$lev) - 1L
  r <- lapply(seq_along(d$ds$var), function(j) {
    cj <- which(d$ds$asg == j)
    k0 <- .mnlfit(d$X[, -cj, drop = FALSE], d$yc, d$w, J + 1L, maxit)
    i <- as.vector(outer(cj, (seq_len(J) - 1L) * p, "+"))
    wd <- tryCatch(
      sum(k$b[i] * solve(v[i, i, drop = FALSE], k$b[i])),
      error = function(e) NA_real_
    )
    c(max(2 * (k$ll - k0$ll), 0), length(i), wd)
  })
  r <- do.call(rbind, r)
  data.frame(
    term = d$ds$var, lr = r[, 1L], df = r[, 2L],
    p = stats::pchisq(r[, 1L], r[, 2L], lower.tail = FALSE),
    wald = r[, 3L],
    pw = stats::pchisq(r[, 3L], r[, 2L], lower.tail = FALSE)
  )
}

#' The gradient in the coefficients (category-major) of sum_i wt_i P_ik at
#' the design X: for category l, X'(wt p_k (d_kl - p_l)).
#' @noRd
.mnlgr <- function(X, P, k, wt) {
  J <- ncol(P) - 1L
  unlist(lapply(seq_len(J), function(l) {
    colSums(X * (wt * P[, k] * ((k == l + 1L) - P[, l + 1L])))
  }))
}

#' The average effect of column j on each category and its gradients (K
#' rows): the difference of the probabilities at 1 and at 0 for a 0/1
#' column or a factor's level (its other levels at 0), else the average
#' derivative.
#' @noRd
.mnlam1 <- function(j, d, B, wn) {
  X <- d$X
  K <- ncol(B) + 1L
  p <- ncol(X)
  v <- X[, j]
  if (d$ds$fac[[j]] || all(v %in% c(0, 1))) {
    X0 <- X
    if (d$ds$fac[[j]]) X0[, d$ds$asg == d$ds$asg[[j]]] <- 0
    X1 <- X0
    X0[, j] <- 0
    X1[, j] <- 1
    P0 <- .mnlp(X0, B)$p
    P1 <- .mnlp(X1, B)$p
    return(list(
      est = colSums(wn * (P1 - P0)),
      g = t(vapply(seq_len(K), function(k) {
        .mnlgr(X1, P1, k, wn) - .mnlgr(X0, P0, k, wn)
      }, numeric(p * (K - 1L))))
    ))
  }
  P <- .mnlp(X, B)$p
  bj <- c(0, B[j, ])
  dv <- matrix(bj, nrow(X), K, byrow = TRUE) - drop(P %*% bj)
  g <- t(vapply(seq_len(K), function(k) {
    unlist(lapply(seq_len(K - 1L), function(l) {
      a <- wn * P[, k] * (((k == l + 1L) - P[, l + 1L]) * dv[, k] -
                            P[, l + 1L] * dv[, l + 1L])
      e <- colSums(X * a)
      e[[j]] <- e[[j]] + sum(wn * P[, k] * ((k == l + 1L) - P[, l + 1L]))
      e
    }))
  }, numeric(p * (K - 1L))))
  list(est = colSums(wn * P * dv), g = g)
}

#' The table of average marginal effects.
#' @noRd
.mnlame <- function(d, k, v, z) {
  wn <- d$w / sum(d$w)
  js <- seq_len(ncol(d$X))[-1L]
  r <- lapply(js, function(j) {
    a <- .mnlam1(j, d, k$B, wn)
    cbind(a$est, sqrt(pmax(rowSums((a$g %*% v) * a$g), 0)))
  })
  r <- do.call(rbind, r)
  K <- length(d$lev)
  data.frame(
    term = rep(colnames(d$X)[js], each = K), lev = rep(d$lev, length(js)),
    est = r[, 1L], se = r[, 2L], z = r[, 1L] / r[, 2L],
    p = 2 * stats::pnorm(-abs(r[, 1L] / r[, 2L])),
    lo = r[, 1L] - z * r[, 2L], hi = r[, 1L] + z * r[, 2L]
  )
}

#' The probabilities at the profiles xa with delta-method intervals, cut
#' at 0 and 1.
#' @noRd
.mnlprb <- function(xa, k, v, lev, z) {
  P <- .mnlp(xa, k$B)$p
  K <- length(lev)
  np <- nrow(xa)
  se <- matrix(0, np, K)
  for (i in seq_len(np)) {
    for (m in seq_len(K)) {
      g <- .mnlgr(xa[i, , drop = FALSE], P[i, , drop = FALSE], m, 1)
      se[i, m] <- sqrt(max(sum(g * (v %*% g)), 0))
    }
  }
  est <- as.vector(t(P))
  se <- as.vector(t(se))
  data.frame(prof = rep(seq_len(np), each = K), lev = rep(lev, np),
             p = est, se = se, lo = pmax(0, est - z * se),
             hi = pmin(1, est + z * se))
}
