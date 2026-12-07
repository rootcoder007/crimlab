#' Quantile regression
#'
#' The conditional quantiles of an outcome (sentence length, bail amount,
#' days to disposition, loss) as linear functions of covariates (Koenker
#' and Bassett 1978), for one or several quantiles, solved exactly as a
#' linear programme. Where least squares describes the mean, the
#' coefficients at \eqn{\tau = 0.5}{tau = 0.5} describe the median and
#' those at 0.9 the top of the distribution, so that a disparity that
#' differs between typical and long sentences shows (Britt 2009).
#' Reported are the coefficients at each `tau` with standard errors by
#' the bootstrap (rows or clusters) or by the iid or sandwich formulas,
#' Wald tests that the slopes are equal across `tau`, the goodness of fit
#' \eqn{R^1}{R1}, and a `plot()` of a coefficient against `tau`.
#'
#' It does not handle censored outcomes (a sentence capped at a
#' maximum), gives no rank-inversion intervals, and does not prevent the
#' fitted quantiles of different `tau` from crossing.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i}, the
#' row \eqn{x_i \in \mathbb{R}^p}{x_i in R^p} of the design \eqn{X} (a 1,
#' then the covariates; a factor contributes an indicator of each level
#' but the first) and a fixed case weight \eqn{w_i \ge 0}{w_i >= 0} (1
#' without `w`). For \eqn{0 < \tau < 1}{0 < tau < 1} the estimand is the
#' coefficient vector of the conditional quantile, assumed linear,
#' \deqn{Q_\tau(y \mid x) = \inf\{q : P(y \le q \mid x) \ge \tau\} =
#' x^\top\beta(\tau).}{Q_tau(y | x) = inf(q : P(y <= q | x) >= tau) =
#' x'b(tau).}
#' \eqn{\beta_j(\tau)}{b_j(tau)} is the change of the
#' \eqn{\tau}{tau}-quantile of \eqn{y} per unit of covariate \eqn{j}, the
#' others fixed; under a pure location shift it is the same at every
#' \eqn{\tau}{tau}.
#'
#' @section Estimator:
#' \deqn{\hat\beta(\tau) \in \arg\min_{b} \sum_{i = 1}^{n} w_i\,
#' \rho_\tau(y_i - x_i^\top b), \qquad \rho_\tau(e) = e\,\{\tau - 1(e <
#' 0)\}}{b^(tau) in argmin_b sum_i w_i rho_tau(y_i - x_i'b), rho_tau(e) =
#' e (tau - 1(e < 0))}
#' (`obj` is the minimum). As \eqn{w \rho_\tau(e) = \rho_\tau(w e)}{w
#' rho_tau(e) = rho_tau(w e)}, this is the unweighted problem on the rows
#' \eqn{\tilde y_i = w_i y_i}{y~_i = w_i y_i}, \eqn{\tilde x_i = w_i
#' x_i}{x~_i = w_i x_i}, written \eqn{y}, \eqn{X} below. It is a linear
#' programme whose dual is \eqn{\max_a y^\top a}{max_a y'a} subject to
#' \eqn{X^\top a = (1 - \tau) X^\top 1}{X'a = (1 - tau) X'1}, \eqn{a \in
#' [0, 1]^n}{a in [0, 1]^n}. A minimum is attained at a vertex \eqn{b =
#' X_h^{-1} y_h}{b = X_h^-1 y_h}, the fit through a set \eqn{h} of \eqn{p}
#' rows, and a vertex with residuals \eqn{r = y - Xb} is a minimum if and
#' only if, with \eqn{a_i = 1} where \eqn{r_i > 0} and \eqn{a_i = 0} where
#' \eqn{r_i < 0} (for a row off \eqn{h} with \eqn{r_i = 0}, some choice
#' of 0 or 1),
#' \deqn{a_h = X_h^{-\top}\Big\{(1 - \tau) X^\top 1 - \sum_{i \notin h}
#' a_i x_i\Big\} \in [0, 1]^p.}{a_h = X_h^-T ((1 - tau) X'1 - sum_(i not
#' in h) a_i x_i) in [0, 1]^p.}
#' The fit returned satisfies this certificate (to \eqn{10^{-10}}{1e-10}),
#' so it is an exact minimum and does not rest on a tolerance of
#' convergence. On data in general position the minimum is unique and is
#' the one any exact method gives. It may not be unique when a component
#' of \eqn{a_h} is at 0 or 1 (as for the median of an even number of
#' rows): `uniq` is then `FALSE`, `obj` is still the minimum, the vertex
#' reported is the one the algorithm below reaches, and another order of
#' the rows may give another minimiser.
#'
#' @section Algorithm:
#' A simplex method on the vertices, started from the first \eqn{p}
#' linearly independent rows in the order of the pivoted QR decomposition
#' of \eqn{X^\top}{X'} (for the second and later `tau`, from the vertex of
#' the `tau` before). At a vertex that fails the certificate, the row
#' \eqn{l} of \eqn{h} whose \eqn{a_l} lies furthest outside
#' \eqn{[0, 1]}{[0, 1]} leaves; \eqn{b} moves along the edge on which the
#' other rows of \eqn{h} still fit, in the direction that lowers the
#' objective (its slope there is \eqn{1 - a_l} when \eqn{a_l > 1} and
#' \eqn{a_l} when \eqn{a_l < 0}), past every row whose residual changes
#' sign while the slope, which rises by \eqn{|x_i^\top d|}{|x_i'd|} at
#' each such row (\eqn{d} the direction), is still negative; the row
#' where it turns non-negative enters \eqn{h}. This is the weighted-median
#' line search of Barrodale and Roberts (1973), here in the form of a dual
#' simplex step with bound flipping. A residual within \eqn{10^{-10}
#' \max(1, \max_i |y_i|)}{1e-10 max(1, max_i |y_i|)} of 0 is taken as 0;
#' after a step of length 0 (possible only with ties) the lowest-numbered
#' row outside \eqn{[0, 1]}{[0, 1]} leaves and ties between entering rows
#' go to the lowest row, against cycling. A step costs \eqn{O(np + n \log
#' n + p^3)}{O(n p + n log n + p^3)}; the number of steps (`iter`) grows
#' slowly with \eqn{n}, so tens of thousands of rows are practical. Should
#' the steps not end within \eqn{50n + 1000}{50 n + 1000} (not seen), an
#' error is raised: no uncertified fit is returned.
#'
#' @section Variance and intervals:
#' `se` chooses the covariance \eqn{\hat V}{V} of the stacked
#' coefficients \eqn{(\hat\beta(\tau_1), \dots, \hat\beta(\tau_m))}{
#' (b^(tau_1), ..., b^(tau_m))} (`vcov`); `z` \eqn{= \hat\beta / se}{= b /
#' se}, `p` \eqn{= 2\Phi(-|z|)}{= 2 pnorm(-|z|)} and the interval
#' \eqn{\hat\beta \pm z_{(1 + c)/2}\, se}{b +- qnorm((1 + c) / 2) se} at
#' `level` \eqn{c} are asymptotic normal.
#'
#' `"boot"`: the pairs bootstrap. For \eqn{r = 1, \dots, B}{r = 1, ...,
#' B} (`nboot`), \eqn{n} rows \eqn{(y_i, x_i, w_i)} are drawn with
#' replacement, row \eqn{\lfloor n u \rfloor + 1}{floor(n u) + 1} for the
#' uniforms \eqn{u} of [cunif()] from `seed` in order, and every `tau` is
#' refitted; \eqn{\hat V}{V} is the sample covariance (divisor \eqn{B -
#' 1}) of the \eqn{B} stacked replicates. With `clus`, the \eqn{G}
#' clusters are drawn instead, \eqn{G} of them with replacement, each
#' with all its rows (the cluster bootstrap), which keeps the dependence
#' within a judge or a court. A sample whose design is not of full rank
#' (a rare level absent) is left out and counted in `notes`.
#'
#' `"iid"`: errors \eqn{y_i - x_i^\top\beta(\tau)}{y_i - x_i'b(tau)} with
#' one distribution whatever \eqn{x} (Koenker and Bassett 1978),
#' \deqn{\hat V(\tau) = \tau(1 - \tau)\, \hat s(\tau)^2\, (X^\top X)^{-1},
#' \qquad \hat s(\tau) = \frac{\hat Q(\tau + h) - \hat Q(\tau - h)}{2h},}{
#' V(tau) = tau (1 - tau) s(tau)^2 (X'X)^-1, s(tau) = (Q(tau + h) - Q(tau
#' - h)) / (2 h),}
#' \eqn{\hat s}{s} the difference-quotient estimate (Siddiqui 1960) of
#' the sparsity \eqn{s(\tau) = 1 / f(F^{-1}(\tau))}{s(tau) = 1 /
#' f(F^-1(tau))}, with \eqn{\hat Q}{Q} the sample quantile (type 7 of
#' [stats::quantile()]) of the residuals \eqn{|r_i| \ge
#' \sqrt{\epsilon}}{|r_i| >= sqrt(eps)} (\eqn{\epsilon}{eps} the machine
#' precision: the \eqn{p} or more residuals that are 0 at the fit are set
#' aside).
#'
#' `"nid"`: errors whose density at the quantile varies with \eqn{x},
#' the sandwich (Hendricks and Koenker 1992; Koenker 2005)
#' \deqn{\hat V(\tau) = \tau(1 - \tau)\, H^{-1} X^\top X H^{-1}, \quad H =
#' \sum_i \hat f_i\, x_i x_i^\top, \quad \hat f_i = \max\Big[0,
#' \frac{2h}{x_i^\top\{\hat\beta(\tau + h) - \hat\beta(\tau - h)\} -
#' \sqrt{\epsilon}}\Big],}{V(tau) = tau (1 - tau) H^-1 X'X H^-1, H = sum_i
#' f_i x_i x_i', f_i = max(0, 2 h / (x_i'(b^(tau + h) - b^(tau - h)) -
#' sqrt(eps))),}
#' from two further fits at \eqn{\tau \pm h}{tau +- h}.
#'
#' In both, \eqn{h} is the bandwidth of Hall and Sheather (1988) at
#' \eqn{\alpha = 0.05}{alpha = 0.05},
#' \deqn{h = n^{-1/3}\, z_{0.975}^{2/3} \left[\frac{1.5\,
#' \phi(\Phi^{-1}(\tau))^2}{2\, \Phi^{-1}(\tau)^2 + 1}\right]^{1/3},}{h =
#' n^(-1/3) qnorm(0.975)^(2/3) (1.5 dnorm(qnorm(tau))^2 / (2 qnorm(tau)^2
#' + 1))^(1/3),}
#' halved until \eqn{0 < \tau - h}{0 < tau - h} and \eqn{\tau + h < 1}{tau
#' + h < 1}; with weights the formulas are applied to the rows multiplied
#' by their weights (\eqn{y}, \eqn{X}, \eqn{r} as redefined above). The
#' covariance between two quantiles is
#' \deqn{\widehat{Cov}\{\hat\beta(\tau_1), \hat\beta(\tau_2)\} =
#' \{\min(\tau_1, \tau_2) - \tau_1\tau_2\}\, H_1^{-1} X^\top X
#' H_2^{-1},}{Cov(b^(tau_1), b^(tau_2)) = (min(tau_1, tau_2) - tau_1
#' tau_2) H_1^-1 X'X H_2^-1,}
#' with \eqn{H^{-1} = \hat s(\tau) (X^\top X)^{-1}}{H^-1 = s(tau)
#' (X'X)^-1} for `"iid"` (Koenker and Bassett 1978 for iid errors;
#' Koenker 2005 for the general form). When \eqn{\hat s}{s} or \eqn{H}
#' cannot be formed (an exact fit; \eqn{H} not positive definite) the
#' standard errors at that `tau` are `NA`, with a note.
#'
#' @section Tests and fit statistics:
#' With several `tau`, `eq` tests for each column \eqn{j \ge 2}{j >= 2}
#' of the design \eqn{H_0: \beta_j(\tau_1) = \dots = \beta_j(\tau_m)}{H0:
#' b_j(tau_1) = ... = b_j(tau_m)} (the covariate shifts the location
#' only), and in the row `(all)` the same for every \eqn{j \ge 2}{j >= 2}
#' jointly, by the Wald statistic
#' \deqn{W = (R\hat\beta)^\top (R \hat V R^\top)^{-1} (R\hat\beta),}{W =
#' (R b)' (R V R')^-1 (R b),}
#' \eqn{R} taking the differences between successive `tau`, referred to
#' \eqn{\chi^2}{chi-square} on the rows of \eqn{R} (\eqn{m - 1}, or
#' \eqn{(m - 1)(p - 1)}; asymptotic). `fit` has, for each `tau`, `obj`,
#' the minimum `obj0` with an intercept only, and the goodness of fit of
#' Koenker and Machado (1999),
#' \deqn{R^1(\tau) = 1 - \frac{\min_b \sum_i w_i \rho_\tau(y_i -
#' x_i^\top b)}{\min_q \sum_i w_i \rho_\tau(y_i - q)}:}{R1(tau) = 1 -
#' min_b sum_i w_i rho_tau(y_i - x_i'b) / min_q sum_i w_i rho_tau(y_i -
#' q):}
#' the share of the weighted check loss at `tau` that the covariates
#' remove, a local measure not comparable with least squares'
#' \eqn{R^2}{R2} (`NA` when `obj0` is 0). `ols` holds the (weighted)
#' least-squares coefficients, which `plot()` draws as a dashed line
#' beside the coefficient of one term against `tau` with its intervals.
#'
#' @section Assumptions:
#' The conditional quantile is linear in \eqn{x} at each `tau`; the rows
#' are independent (`"iid"`, `"nid"`, the pairs bootstrap) or independent
#' between clusters (the cluster bootstrap); the outcome has a positive
#' density at the quantile (a heavily tied outcome, such as sentences in
#' whole years, strains the `"iid"` and `"nid"` formulas: prefer the
#' bootstrap). `"iid"` further assumes that the covariates shift the
#' location only, and is not valid otherwise. The weights are
#' frequencies of rows. No distribution is assumed for the errors. If
#' the quantile is not linear, the fit is the best linear approximation
#' in a weighted mean-square sense (Angrist, Chernozhukov and
#' Fernandez-Val 2006) and the bootstrap remains valid for it.
#'
#' @section Edge cases:
#' Missing values are refused. Rows of weight 0 are left out. `tau` is
#' reported in increasing order. The levels of a text covariate are in
#' the order of their bytes (`sort(method = "radix")`), the first its
#' reference. A column of the design that is constant
#' or a combination of the others is refused by name; there must be more
#' rows than columns. Ties and repeated rows are handled exactly (the
#' objective is the minimum), with `uniq` `FALSE` and a note where the
#' minimiser may not be unique. An outcome fitted exactly has `obj` 0,
#' \eqn{R^1 = 1}{R1 = 1} and no `"iid"` or `"nid"` standard errors.
#'
#' @section Other software:
#' The coefficients are those of `quantreg::rq(method = "br")` whenever
#' the minimum is unique, and `se = "nid"` reproduces
#' `summary(rq(...), se = "nid")`, weights included. `se = "iid"` uses
#' the sparsity estimate above, not the one 'quantreg' uses (the slope of
#' a median regression through the ordered residuals nearest 0), so its
#' standard errors are close to but not equal to `summary(..., se =
#' "iid")`. `se = "boot"` is the scheme of `bsmethod = "xy"` with another
#' generator. `eq` is the Wald statistic of `anova(rq1, rq2, ..., se =
#' "nid")` (its `Tn` times the numerator degrees of freedom), which
#' 'quantreg' refers to an F distribution and this function to
#' chi-square.
#'
#' Errors: `y` not finite numbers; `x` not a data frame or numeric matrix
#' of as many rows, or with a column that is constant or a combination of
#' the others (named); no more rows than columns; `tau` not distinct
#' numbers strictly between 0 and 1; `se` not one of the three; `nboot`
#' not a whole number from 2 to 100000; `clus` with `se` other than
#' `"boot"`, with a missing label or fewer than two clusters; weights
#' negative or all 0; `seed` not a whole number from 0 below
#' \eqn{2^{53}}{2^53}; `level` outside (0, 1); fewer than two bootstrap
#' samples of full rank.
#'
#' @param y The outcome: numbers, one per row.
#' @param x The covariates: a data frame (numbers and logicals as they
#'   are, factors and text as indicators of each level but the first) or a
#'   numeric matrix, one row per outcome; an intercept is added.
#' @param tau The quantiles: distinct numbers strictly between 0 and 1
#'   (reported in increasing order). Default `c(0.25, 0.5, 0.75)`.
#' @param se `"boot"` (the default), `"iid"` or `"nid"`: how the standard
#'   errors are found.
#' @param nboot The bootstrap samples, for `se = "boot"`. Default 200.
#' @param clus `NULL`, or the cluster of each row, for the cluster
#'   bootstrap (`se = "boot"` only).
#' @param w `NULL` or a case weight from 0 for each row.
#' @param seed The seed of the bootstrap, a whole number from 0 below
#'   \eqn{2^{53}}{2^53}; `NULL` draws one from R's generator.
#' @param level The confidence level of each interval. Default 0.95.
#' @return An object of class `qntreg`, a list: `coef`, one row per `tau`
#'   and term (`tau`, `term`, `est`, `se`, `z`, `p`, `lo`, `hi`); `fit`,
#'   one row per `tau` (`tau`, `obj`, `obj0`, `r1`, `iter` the simplex
#'   steps, `uniq`); `eq`, `NULL` for one `tau`, else the tests of equal
#'   coefficients across `tau` (`term`, `stat`, `df`, `p`); `ols`, the
#'   least-squares coefficients; `vcov`, the joint covariance, named
#'   `tau:term`; `n`, the rows used; `se`; `nboot`, the bootstrap samples
#'   used (`NA` otherwise); `seed` (`NA` otherwise); `ncl`, the clusters
#'   (`NA` without `clus`); `level`; `notes`.
#' @references
#'   Koenker, R. and Bassett, G. (1978). Regression quantiles.
#'   *Econometrica*, 46(1), 33-50. \doi{10.2307/1913643} (The estimator;
#'   the iid covariance, within and between quantiles.)
#'
#'   Koenker, R. (2005). *Quantile Regression*. Cambridge University
#'   Press. \doi{10.1017/CBO9780511754098} (The linear programme and its
#'   dual; the sandwich covariance.)
#'
#'   Barrodale, I. and Roberts, F. D. K. (1973). An improved algorithm for
#'   discrete \eqn{l_1}{l1} linear approximation. *SIAM Journal on
#'   Numerical Analysis*, 10(5), 839-848. \doi{10.1137/0710069}
#'
#'   Hall, P. and Sheather, S. J. (1988). On the distribution of a
#'   studentized quantile. *Journal of the Royal Statistical Society
#'   Series B*, 50(3), 381-391. (The bandwidth.)
#'   \doi{10.1111/j.2517-6161.1988.tb01735.x}
#'
#'   Hendricks, W. and Koenker, R. (1992). Hierarchical spline models for
#'   conditional quantiles and the demand for electricity. *Journal of the
#'   American Statistical Association*, 87(417), 58-68. (The densities of
#'   `"nid"`.) \doi{10.1080/01621459.1992.10475175}
#'
#'   Siddiqui, M. M. (1960). Distribution of quantiles in samples from a
#'   bivariate population. *Journal of Research of the National Bureau of
#'   Standards*, 64B(3), 145-150. (The sparsity estimate.)
#'   \doi{10.6028/jres.064b.017}
#'
#'   Koenker, R. and Machado, J. A. F. (1999). Goodness of fit and related
#'   inference processes for quantile regression. *Journal of the American
#'   Statistical Association*, 94(448), 1296-1310.
#'   \doi{10.1080/01621459.1999.10473882}
#'
#'   Angrist, J., Chernozhukov, V. and Fernandez-Val, I. (2006). Quantile
#'   regression under misspecification, with an application to the U.S.
#'   wage structure. *Econometrica*, 74(2), 539-563.
#'   \doi{10.1111/j.1468-0262.2006.00671.x}
#'
#'   Britt, C. L. (2009). Modeling the distribution of sentence length
#'   decisions under a guidelines system: an application of quantile
#'   regression models. *Journal of Quantitative Criminology*, 25(4),
#'   341-370. \doi{10.1007/s10940-009-9066-x}
#' @seealso [oaxbd()] for differences in means, [cntreg()] for counts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(8)
#' n <- 300
#' d <- data.frame(prior = rpois(n, 2), trial = rbinom(n, 1, 0.3))
#' # months: the penalty for a trial grows towards the top
#' mo <- 6 + 4 * d$prior + (2 + 10 * d$trial) * rexp(n)
#' r <- qntreg(mo, d, tau = c(0.25, 0.5, 0.9), nboot = 50, seed = 1)
#' r
#' r$eq
#' plot(r, term = "trial")
#' qntreg(mo, d, tau = 0.5, se = "nid")$coef
#' try(qntreg(mo, d, tau = 1))
#' @export
qntreg <- function(y, x, tau = c(0.25, 0.5, 0.75),
                   se = c("boot", "iid", "nid"), nboot = 200, clus = NULL,
                   w = NULL, seed = NULL, level = 0.95) {
  f <- "qntreg"
  se <- .ckmarg("se", f)
  tau <- .qnttau(tau, f)
  level <- .xpopen(level, "level", f)
  d <- .qntdat(y, x, w, clus, se, f)
  bt <- se == "boot"
  if (bt) {
    nboot <- .cknum(nboot, "nboot", f, min = 2, max = 1e5, whole = TRUE)
    seed <- .lanseed(seed, f)
  }
  ft <- .qntfit(d, tau, f)
  vc <- if (bt) .qntbt(d, tau, nboot, seed, f) else .qntan(d, tau, ft, se)
  nm <- colnames(d$X)
  lab <- paste(rep(.qntft(tau), each = length(nm)), nm, sep = ":")
  dimnames(vc$v) <- list(lab, lab)
  z <- stats::qnorm(0.5 + 0.5 * level)
  out <- list(
    coef = .qntcf(ft$B, vc$v, tau, nm, z),
    fit = data.frame(tau = tau, obj = ft$obj, obj0 = ft$obj0,
                     r1 = ifelse(ft$obj0 > 0, 1 - ft$obj / ft$obj0, NA),
                     iter = ft$iter,
                     uniq = ft$uniq),
    eq = if (length(tau) > 1L) .qnteq(ft$B, vc$v, nm),
    ols = stats::setNames(
      qr.coef(qr(sqrt(d$w) * d$X), sqrt(d$w) * d$y), nm
    ),
    vcov = vc$v, n = length(d$y), se = se,
    nboot = if (bt) vc$nb else NA_real_, seed = if (bt) seed else NA_real_,
    ncl = if (is.null(d$g)) NA_integer_ else max(d$g), level = level,
    notes = as.character(c(
      if (!all(ft$uniq)) sprintf(paste0(
        "tau %s: the minimum may not be unique (a dual value at its ",
        "bound); the vertex reported depends on the order of the rows"
      ), toString(.qntft(tau[!ft$uniq]))),
      vc$notes
    ))
  )
  structure(out, class = "qntreg")
}

#' @rdname qntreg
#' @param ... Not used by `print()`; passed to the plot by `plot()`.
#' @export
print.qntreg <- function(x, ...) {
  cat("qntreg: quantile regression, ", x[["n"]], " rows; standard errors ",
      switch(x[["se"]],
             boot = paste0(
               "from ", x[["nboot"]],
               if (!is.na(x[["ncl"]])) " cluster", " bootstrap samples"
             ),
             iid = "for errors of one distribution (iid)",
             nid = "for errors that vary with the covariates (nid)"),
      "\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  ft <- x[["fit"]]
  cat("R1: ", paste0(format(signif(ft[["r1"]], 3)), " (tau ",
                     format(ft[["tau"]]), ")", collapse = ", "), "\n",
      sep = "")
  e <- x[["eq"]]
  if (!is.null(e)) {
    k <- nrow(e)
    cat("equal slopes across tau: Wald ", format(signif(e$stat[k], 4)),
        " on ", e$df[k], " df, p ", format(signif(e$p[k], 3)), "\n",
        sep = "")
  }
  if (length(x[["notes"]])) {
    cat(paste0("note: ", x[["notes"]], "\n"), sep = "")
  }
  invisible(x)
}

#' @rdname qntreg
#' @param term The term to draw; `NULL` for the first covariate's.
#' @param main The title, or `NULL` for the default.
#' @param col,pal Two colours (the quantile coefficients, the
#'   least-squares line), or a palette of the package to take them from.
#' @details `plot()` returns, invisibly, the rows drawn: `tau`, `est`,
#'   `lo`, `hi` and `ols`.
#' @export
plot.qntreg <- function(x, ..., term = NULL, main = NULL, col = NULL,
                        pal = NULL) {
  .pck(x, "qntreg", c("coef", "ols"))
  tm <- names(x$ols)
  if (is.null(term)) term <- tm[[min(2L, length(tm))]]
  if (!is.character(term) || length(term) != 1L || !term %in% tm) {
    stop("plot: `term` must be one of ", toString(tm), ".", call. = FALSE)
  }
  r <- x$coef[x$coef$term == term, ]
  ol <- x$ols[[term]]
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(r$tau), .prange(r$est, r$lo, r$hi, ol),
        .pmain(main, paste("Quantile coefficients of", term)),
        "Quantile (tau)", "Coefficient", ...)
  graphics::abline(h = ol, lty = 2, col = cl[2L], lwd = 1.6)
  ok <- is.finite(r$lo) & is.finite(r$hi)
  graphics::segments(r$tau[ok], r$lo[ok], r$tau[ok], r$hi[ok], col = cl[1L],
                     lwd = 1.6)
  graphics::lines(r$tau, r$est, col = cl[1L], lty = 3)
  graphics::points(r$tau, r$est, pch = 19, col = cl[1L], cex = 1.2)
  .pkey("topleft", c("quantile regression", "least squares"), cl,
        lty = c(1, 2))
  invisible(data.frame(tau = r$tau, est = r$est, lo = r$lo, hi = r$hi,
                       ols = ol))
}

#' A tau as text, the same in every language.
#' @noRd
.qntft <- function(t) sprintf("%.7g", t)

#' The quantiles: distinct, strictly between 0 and 1, sorted.
#' @noRd
.qnttau <- function(tau, f) {
  tau <- .cknum(tau, "tau", f, scalar = FALSE)
  if (any(tau <= 0 | tau >= 1) || anyDuplicated(tau)) {
    .ckstop(f, "`tau` must be distinct numbers strictly between 0 and 1")
  }
  sort(as.vector(tau))
}

#' The data of qntreg(): y, the design X, the weights, the rows times
#' their weights (Xs, ys), the cluster codes g; rows of weight 0 left out.
#' @noRd
.qntdat <- function(y, x, w, clus, se, f) {
  y <- as.vector(.cknum(y, "y", f, scalar = FALSE))
  n <- length(y)
  w <- .mdlw(w, n, f)
  ds <- .mdlx(x, n, f)
  g <- NULL
  if (!is.null(clus)) {
    if (se != "boot") {
      .ckstop(f, "`clus` is for the cluster bootstrap: use `se = \"boot\"`")
    }
    if (!is.atomic(clus) || length(clus) != n || anyNA(clus)) {
      .ckstop(f, "`clus` must give a cluster for every row")
    }
    g <- clus
  }
  on <- w > 0
  X <- ds$X[on, , drop = FALSE]
  y <- y[on]
  w <- w[on]
  .mdlrk(X, f)
  if (length(y) <= ncol(X)) {
    .ckstop(f, "%d row(s) for %d columns of the design: too few", length(y),
            ncol(X))
  }
  if (!is.null(g)) {
    k <- .clkey(g[on])
    g <- match(k, unique(k))
    if (max(g) < 2L) .ckstop(f, "`clus` must hold at least two clusters")
  }
  list(y = y, X = X, w = w, Xs = X * w, ys = y * w, g = g)
}

#' The exact minimiser of sum_i rho_tau(y_i - x_i'b) by the simplex method
#' described in qntreg(): b, the basis h, the residuals r, the steps iter,
#' and uniq (no dual value at a bound). NULL when X is not of full column
#' rank, or (never seen) the steps do not end.
#' @noRd
.qntlp <- function(X, y, tau, h = NULL) {
  n <- nrow(X)
  p <- ncol(X)
  if (is.null(h)) {
    q <- qr(t(X))
    if (q$rank < p) return(NULL)
    h <- q$pivot[seq_len(p)]
  }
  tol <- 1e-10 * max(1, max(abs(y)))
  cs <- (1 - tau) * colSums(X)
  a <- rep(1, n)
  bland <- FALSE
  for (it in seq_len(50L * n + 1000L)) {
    Bi <- tryCatch(solve(X[h, , drop = FALSE]), error = function(e) NULL)
    if (is.null(Bi)) return(NULL)
    b <- drop(Bi %*% y[h])
    r <- y - drop(X %*% b)
    r[h] <- 0
    a[r > tol] <- 1
    a[r < -tol] <- 0
    a[h] <- 0
    ah <- drop(crossprod(Bi, cs - drop(crossprod(X, a))))
    v <- pmax(-ah, ah - 1)
    if (max(v) <= 1e-10) {
      return(list(b = b, h = h, r = r, iter = it - 1L,
                  uniq = all(pmin(ah, 1 - ah) > 1e-8)))
    }
    s <- .qntpiv(X, Bi, r, a, ah, v, h, bland)
    if (is.null(s)) return(NULL)
    a[s$pass] <- 1 - a[s$pass]
    a[h[[s$l]]] <- s$al
    h[[s$l]] <- s$ent
    bland <- s$deg
  }
  NULL
}

#' One pivot of .qntlp(): the leaving position l (the dual value furthest
#' outside the unit interval; after a step of length 0 the lowest row
#' among those outside, against cycling), its new status al, the rows
#' passed (pass), the entering row ent, and deg, whether the step had
#' length 0.
#' @noRd
.qntpiv <- function(X, Bi, r, a, ah, v, h, bland) {
  out <- which(v > 1e-10)
  l <- if (bland) out[[which.min(h[out])]] else which.max(v)
  up <- ah[[l]] > 1
  g <- drop(X %*% Bi[, l]) * if (up) -1 else 1
  g[h] <- 0
  cand <- which((2 * a - 1) * g > 1e-9 * max(abs(g)))
  t <- pmax(r[cand] / g[cand], 0)
  o <- order(t, cand)
  cum <- (if (up) 1 - ah[[l]] else ah[[l]]) + cumsum(abs(g[cand[o]]))
  k <- which(cum >= -1e-10)[1L]
  if (is.na(k)) return(NULL)
  list(l = l, al = as.numeric(up), pass = cand[o[seq_len(k - 1L)]],
       ent = cand[o[[k]]], deg = t[o[[k]]] <= 0)
}

#' The check function summed.
#' @noRd
.qntrho <- function(r, tau) sum(r * (tau - (r < 0)))

#' The fits at every tau (each started from the basis of the one before):
#' B (p x m), the objectives, those of the intercept alone, the steps and
#' uniqueness, and the residuals R (n x m) of the rows times their
#' weights.
#' @noRd
.qntfit <- function(d, tau, f) {
  m <- length(tau)
  p <- ncol(d$X)
  B <- matrix(0, p, m)
  R <- matrix(0, length(d$y), m)
  obj <- obj0 <- it <- numeric(m)
  uq <- logical(m)
  h <- NULL
  for (i in seq_len(m)) {
    k <- .qntlp(d$Xs, d$ys, tau[[i]], h)
    k0 <- .qntlp(matrix(d$w), d$ys, tau[[i]])
    if (is.null(k) || is.null(k0)) {
      .ckstop(f, "the simplex did not end at tau %s", .qntft(tau[[i]]))
    }
    h <- k$h
    B[, i] <- k$b
    R[, i] <- k$r
    obj[[i]] <- .qntrho(k$r, tau[[i]])
    obj0[[i]] <- .qntrho(k0$r, tau[[i]])
    it[[i]] <- k$iter
    uq[[i]] <- k$uniq
  }
  list(B = B, R = R, obj = obj, obj0 = obj0, iter = it, uniq = uq)
}

#' The bandwidth of Hall and Sheather (1988) at tau for n rows, halved
#' until tau +- h is inside (0, 1).
#' @noRd
.qntbw <- function(tau, n) {
  x0 <- stats::qnorm(tau)
  h <- n^(-1 / 3) * stats::qnorm(0.975)^(2 / 3) *
    (1.5 * stats::dnorm(x0)^2 / (2 * x0^2 + 1))^(1 / 3)
  while (tau - h <= 0 || tau + h >= 1) h <- h / 2
  h
}

#' The matrix H^-1 of the sandwich at tau: s(tau) (X'X)^-1 with the
#' sparsity from the residuals r ("iid"), or (X'FX)^-1 with the densities
#' from the fits at tau +- h ("nid"); NULL when it cannot be found.
#' @noRd
.qnthi <- function(d, tau, r, xxi, se) {
  n <- length(r)
  h <- .qntbw(tau, n)
  if (se == "iid") {
    e <- r[abs(r) >= sqrt(.Machine$double.eps)]
    if (length(e) < 2L) return(NULL)
    q <- stats::quantile(e, c(tau - h, tau + h), names = FALSE, type = 7)
    return((q[[2L]] - q[[1L]]) / (2 * h) * xxi)
  }
  hi <- .qntlp(d$Xs, d$ys, tau + h)
  lo <- .qntlp(d$Xs, d$ys, tau - h)
  if (is.null(hi) || is.null(lo)) return(NULL)
  dy <- drop(d$Xs %*% (hi$b - lo$b))
  fi <- pmax(0, 2 * h / (dy - sqrt(.Machine$double.eps)))
  L <- tryCatch(chol(crossprod(sqrt(fi) * d$Xs)), error = function(e) NULL)
  if (is.null(L)) NULL else chol2inv(L)
}

#' The joint covariance of the coefficients at every tau by the "iid" or
#' "nid" formula: block (i, j) is (min(tau_i, tau_j) - tau_i tau_j) Hi^-1
#' X'X Hj^-1; NA where an H^-1 cannot be found, with a note.
#' @noRd
.qntan <- function(d, tau, ft, se) {
  m <- length(tau)
  p <- ncol(d$X)
  J <- crossprod(d$Xs)
  xxi <- chol2inv(chol(J))
  hi <- lapply(seq_len(m), function(i) {
    .qnthi(d, tau[[i]], ft$R[, i], xxi, se)
  })
  v <- matrix(NA_real_, m * p, m * p)
  for (i in seq_len(m)) {
    for (j in seq_len(m)) {
      if (is.null(hi[[i]]) || is.null(hi[[j]])) next
      om <- min(tau[[i]], tau[[j]]) - tau[[i]] * tau[[j]]
      v[(i - 1L) * p + seq_len(p), (j - 1L) * p + seq_len(p)] <-
        om * hi[[i]] %*% J %*% hi[[j]]
    }
  }
  bad <- vapply(hi, is.null, NA)
  list(v = v, notes = if (any(bad)) sprintf(paste0(
    "tau %s: no standard errors (the density at the quantile cannot be ",
    "estimated from these rows); try `se = \"boot\"`"
  ), toString(.qntft(tau[bad]))))
}

#' The joint covariance by the bootstrap: rows, or with clusters whole
#' clusters, drawn with replacement by cunif() from seed; the samples
#' whose design is not of full rank are left out.
#' @noRd
.qntbt <- function(d, tau, nboot, seed, f) {
  n <- length(d$y)
  rows <- if (is.null(d$g)) {
    as.list(seq_len(n))
  } else {
    unname(split(seq_len(n), d$g))
  }
  G <- length(rows)
  u <- cunif(nboot * G, seed)
  p <- ncol(d$X)
  est <- matrix(NA_real_, nboot, p * length(tau))
  for (r in seq_len(nboot)) {
    pick <- pmin(floor(u[(r - 1L) * G + seq_len(G)] * G) + 1, G)
    i <- unlist(rows[pick], use.names = FALSE)
    X <- d$Xs[i, , drop = FALSE]
    y <- d$ys[i]
    h <- NULL
    b <- NULL
    for (t in tau) {
      k <- .qntlp(X, y, t, h)
      if (is.null(k)) break
      h <- k$h
      b <- c(b, k$b)
    }
    if (length(b) == ncol(est)) est[r, ] <- b
  }
  ok <- !is.na(est[, 1L])
  if (sum(ok) < 2L) {
    .ckstop(f, "fewer than two bootstrap samples have a design of full rank")
  }
  list(v = stats::cov(est[ok, , drop = FALSE]), nb = sum(ok),
       notes = if (!all(ok)) sprintf(
         "%d bootstrap sample(s) left out: design not of full rank",
         sum(!ok)
       ))
}

#' The table of coefficients, tau by tau.
#' @noRd
.qntcf <- function(B, v, tau, nm, z) {
  b <- as.vector(B)
  se <- unname(sqrt(diag(v)))
  data.frame(tau = rep(tau, each = length(nm)),
             term = rep(nm, length(tau)), est = b, se = se, z = b / se,
             p = 2 * stats::pnorm(-abs(b / se)), lo = b - z * se,
             hi = b + z * se)
}

#' The Wald tests that a column's coefficient is equal at every tau, and
#' (all) that every column's but the intercept's is.
#' @noRd
.qnteq <- function(B, v, nm) {
  p <- nrow(B)
  m <- ncol(B)
  b <- as.vector(B)
  one <- function(js) {
    R <- matrix(0, (m - 1L) * length(js), p * m)
    k <- 0L
    for (i in seq_len(m - 1L)) {
      for (j in js) {
        k <- k + 1L
        R[k, (i - 1L) * p + j] <- -1
        R[k, i * p + j] <- 1
      }
    }
    e <- drop(R %*% b)
    st <- tryCatch(sum(e * solve(R %*% v %*% t(R), e)),
                   error = function(err) NA_real_)
    c(st, nrow(R))
  }
  js <- seq_len(p)[-1L]
  r <- do.call(rbind, c(lapply(js, one), list(one(js))))
  data.frame(term = c(nm[js], "(all)"), stat = r[, 1L], df = r[, 2L],
             p = stats::pchisq(r[, 1L], r[, 2L], lower.tail = FALSE))
}
