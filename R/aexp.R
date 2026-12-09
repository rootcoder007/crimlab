#' Exposure-response estimate with a bootstrap sensitivity interval
#'
#' Fits the partially linear exposure-response model (the effect of an
#' exposure on an outcome, the confounders partialled out by cross-fitted
#' regressions), or any estimator with the same interface, then re-fits it
#' on \code{nboot} non-parametric resamples of the rows for a percentile
#' interval (Efron and Tibshirani 1993, chapter 13). The bootstrap interval
#' does not lean on the estimator's own standard error, so it is a check on
#' it: when the two disagree, the analytic one should not be trusted alone.
#'
#' In environmental criminology the exposure is a pollutant or heat and the
#' outcome a count of offences or victimisations by place and period, with
#' the neighbourhood's population and deprivation as confounders: the
#' estimate is the change in the outcome per unit of exposure.
#'
#' @details
#' The built-in estimator (\code{estr = NULL}) is the partially linear
#' regression \eqn{y = \theta d + g(x) + e}{y = theta d + g(x) + e} fitted by
#' double machine
#' learning with cross-fitting (the DML2 estimator of Chernozhukov et al.
#' 2018): the rows with every column present are split at random into five
#' folds, the outcome and the exposure are each regressed on the confounders
#' by ordinary least squares on four folds and predicted on the fifth, and
#' \eqn{\theta}{theta} is the regression of the outcome's residuals on the
#' exposure's, with the heteroskedasticity-robust standard error:
#' \deqn{\hat\theta = \frac{\sum_i \tilde v_i \tilde u_i}{\sum_i \tilde
#'   v_i^2}, \qquad se(\hat\theta) = \frac{\sqrt{\sum_i \tilde v_i^2
#'   (\tilde u_i - \hat\theta \tilde v_i)^2}}{\sum_i \tilde v_i^2},}{
#'   theta = sum v_i u_i / sum v_i^2, se = sqrt(sum v_i^2 (u_i - theta v_i)^2) /
#'   sum v_i^2,}
#' with \eqn{\tilde u_i = y_i - \hat\ell(x_i)}{u_i = y_i - l(x_i)} and
#' \eqn{\tilde v_i = d_i - \hat m(x_i)}{v_i = d_i - m(x_i)} the residuals
#' of the outcome and the exposure on the confounders (with a constant),
#' each predicted from the four folds that do not hold row \eqn{i}.
#' \eqn{\hat\theta}{theta} is the change in the mean outcome per unit of
#' exposure at fixed confounders, causal only if the confounders hold
#' every common cause of the two and their effect on both is linear (OLS
#' nuisances). The folds
#' are drawn from R's generator seeded with 1 for every fit, the stream then
#' restored, so the estimate does not depend on the session. It refuses a
#' column that is not numeric, fewer than ten complete rows, and an exposure
#' with no variation left after the confounders are partialled out.
#'
#' Each resample draws \code{nrow(data)} rows with replacement and calls
#' \code{estr(resample, y, expo, confs)}; a resample on which the estimator
#' fails is skipped, and the run stops if fewer than 10 succeed. With the
#' built-in estimator the rows of a resample with a missing value are then
#' left out (so resamples differ in size), and a resample with fewer than
#' ten complete rows is skipped. The interval
#' is the 2.5% and 97.5% type-7 quantiles of the replicate estimates, and
#' \code{seboot} their standard deviation. Resampling uses R's generator
#' seeded with \code{rstate} and restores R's own random stream afterwards.
#' The cost is \code{nboot + 1} estimator calls; the built-in estimator runs
#' in the compiled core.
#'
#' Refusals: column names that are not strings, an \code{nboot} that is not a
#' single non-negative whole number, an estimator that is not a function, and
#' the estimator's own errors on the full sample.
#'
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n} (the complete rows of
#' `data` in the columns named), outcome \eqn{y_i}{y_i} (`y`), exposure
#' \eqn{d_i}{d_i} (`expo`; the treatment \eqn{D_i}{D_i} of the shared
#' notation, here continuous) and confounders \eqn{x_i \in
#' \mathbb{R}^p}{x_i} (`confs`). The model is \eqn{y_i = \theta d_i +
#' g(x_i) + e_i}{y_i = theta d_i + g(x_i) + e_i}, \eqn{E[e_i \mid d_i,
#' x_i] = 0}{E[e_i | d_i, x_i] = 0}; the estimand is \eqn{\theta}{theta}.
#' The nuisances \eqn{\ell(x) = E[y \mid x]}{l(x) = E[y | x]} and \eqn{m(x)
#' = E[d \mid x]}{m(x) = E[d | x]} are fitted by least squares on
#' \eqn{(1, x_i^\top)}{(1, t(x_i))}. Folds \eqn{k(i) \in \{1, \dots,
#' 5\}}{k(i) in 1..5}; \eqn{\hat\ell_{-k}, \hat m_{-k}}{l_-k, m_-k} the
#' fits on the rows outside fold \eqn{k}{k}. Bootstrap replicates
#' \eqn{\hat\theta^*_b}{theta*_b}, \eqn{b = 1, \dots, B}{b = 1, ..., B}
#' (\eqn{B}{B} those that succeeded, `nboot` in the result).
#'
#' @section Estimator and standard errors:
#' \eqn{\hat\theta}{theta_hat} and \eqn{\mathrm{se}(\hat\theta)}{se} are
#' the formulas above, with \eqn{\tilde u_i = y_i -
#' \hat\ell_{-k(i)}(x_i)}{u_i = y_i - l_-k(i)(x_i)} and \eqn{\tilde v_i =
#' d_i - \hat m_{-k(i)}(x_i)}{v_i = d_i - m_-k(i)(x_i)}. The standard error
#' is the plug-in sandwich \eqn{\{\hat J^{-2} n^{-1} \sum_i
#' \hat\psi_i^2 / n\}^{1/2}}{sqrt(J^-2 mean(psi^2) / n)} with \eqn{\hat
#' J = n^{-1} \sum_i \tilde v_i^2}{J = mean(v^2)} and \eqn{\hat\psi_i =
#' (\tilde u_i - \hat\theta \tilde v_i) \tilde v_i}{psi_i = (u_i - theta
#' v_i) v_i}: no degrees-of-freedom correction. Then
#' \deqn{\mathrm{se}_{boot} = \Big\{\frac{1}{B - 1} \sum_b
#' (\hat\theta^*_b - \bar\theta^*)^2\Big\}^{1/2}, \qquad [\hat
#' Q^*(0.025), \hat Q^*(0.975)],}{se_boot = sqrt(sum_b (theta*_b -
#' mean(theta*))^2 / (B - 1)), [Q*(0.025), Q*(0.975)],}
#' \eqn{\hat Q^*(p)}{Q*(p)} the type-7 quantile of the replicates: with the
#' sorted replicates \eqn{\theta^*_{(1)} \le \dots \le
#' \theta^*_{(B)}}{theta*_(1) <= ... <= theta*_(B)} and \eqn{h = 1 + (B -
#' 1) p}{h = 1 + (B - 1) p}, \eqn{\hat Q^*(p) = \theta^*_{(\lfloor h
#' \rfloor)} + (h - \lfloor h \rfloor)(\theta^*_{(\lceil h \rceil)} -
#' \theta^*_{(\lfloor h \rfloor)})}{Q*(p) = theta*_(floor h) + (h - floor
#' h) (theta*_(ceil h) - theta*_(floor h))}. The interval is on the scale
#' of \eqn{\theta}{theta}; nothing is transformed.
#'
#' @section Algorithm:
#' (1) The complete rows are kept (at least 10). (2) The folds are
#' `sample(rep_len(1:5, m))` for a sample of \eqn{m}{m} rows, drawn with
#' `set.seed(1)` (so every sample of the same size gets the same fold
#' pattern by position). (3) The resamples are `sample.int(n, n, replace =
#' TRUE)` for \eqn{b = 1, \dots,}{b = 1, ...} `nboot` after `set.seed(rstate)`
#' (`n = nrow(data)`), each then cut to its complete rows and skipped
#' below 10. (4) For each sample and fold, \eqn{y}{y} and \eqn{d}{d} are
#' regressed on the intercept and the confounders of the other folds: by
#' the Cholesky factor of the cross-products of the design with the
#' confounders centred and scaled by their mean and root mean square
#' deviation in the sample, or, when that factor fails or its reciprocal
#' 1-norm condition number is below \eqn{10^{-5}}{1e-5}, by the
#' Householder QR with limited pivoting of `lm.fit()` (tolerance
#' \eqn{10^{-7}}{1e-7}, aliased coefficients 0). (5) The residuals of the
#' held-out fold are formed and \eqn{\hat\theta}{theta_hat} and its
#' standard error computed (sums in long double). A sample with \eqn{\sum_i
#' \tilde v_i^2 \le 10^{-10} \max\{1, \sum_i (d_i - \bar d)^2\}}{sum v_i^2
#' <= 1e-10 max(1, sum (d_i - dbar)^2)} has no estimate: an error for the
#' full sample, a skipped replicate otherwise. Cost \eqn{O((B + 1)\, 5\,
#' m p^2)}{O((B + 1) 5 m p^2)}. With `estr` given, steps (2) to (5) are
#' that function's, called on `data[idx, ]` (the incomplete rows kept).
#'
#' @section Assumptions:
#' \eqn{\hat\theta}{theta_hat} is consistent for \eqn{\theta}{theta} and
#' asymptotically normal when \eqn{g}{g} and \eqn{m}{m} are linear in
#' \eqn{x}{x} (the least squares nuisances are then correctly specified;
#' otherwise the estimate is the partialling-out coefficient of the linear
#' projection, not \eqn{\theta}{theta}), the rows are independent, and
#' \eqn{\mathrm{Var}(d \mid x) > 0}{Var(d | x) > 0}. A causal reading also
#' needs no unmeasured confounding and a constant effect per unit of
#' exposure. The row bootstrap assumes independent rows: with areas
#' observed over several periods or spatially dependent units it
#' understates the variability, as does the analytic error. With five
#' folds and least squares nuisances the cross-fitting changes little
#' against ordinary regression of `y` on `expo` and `confs`; it is the
#' building block for other learners in [dmlx()].
#'
#' @param data A data frame, one row per unit (an area and period, a person).
#' @param y,expo,confs Column names: the outcome and the exposure (single
#'   strings) and the confounders (one or more strings).
#' @param nboot Number of resamples, a whole number up to 1,000,000
#'   (default 100); at least 10 must succeed, so a smaller `nboot` is an error.
#' @param rstate Seed for the resampling (default 42), a whole number from
#'   -2147483647 to \eqn{2^{53} - 1}.
#' @param estr \code{NULL} (the default) for the built-in cross-fitted
#'   partially linear regression, or a function (or the name of one)
#'   \code{(data, outcome, treatment, covariates)} returning a list with
#'   \code{ate} and \code{se} (and optionally \code{method}).
#' @param x A result of \code{exprspplr()}.
#' @inheritParams freqtbl
#' @return A list of class \code{exprspplr} with \code{ate} (the
#'   full-sample estimate), \code{seana} (the estimator's standard error),
#'   \code{seboot} (the standard deviation of the replicates), \code{cilobs}
#'   and \code{ciupbs} (the 95% percentile interval), \code{nboot} (the
#'   number of successful resamples) and \code{method} (the estimator's
#'   \code{method}, or \code{"exposure-response"} when it gives none, with
#'   \code{" + percentile bootstrap"}).
#' @references Efron, B. and Tibshirani, R. J. (1993). \emph{An Introduction
#'   to the Bootstrap}. New York: Chapman and Hall.
#'   \doi{10.1007/978-1-4899-4541-9}
#'
#'   Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C.,
#'   Newey, W. and Robins, J. (2018). Double/debiased machine learning for
#'   treatment and structural parameters. \emph{The Econometrics Journal},
#'   21(1), C1-C68. \doi{10.1111/ectj.12097}
#' @seealso \code{\link{dmlx}} for double machine learning with other
#'   learners and models.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated areas: exposure driven by x1, the outcome by the exposure and
#' # x2
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200))
#' d$exposure <- 20 + 2 * d$x1 + rnorm(200)
#' d$asthma <- 5 + 0.3 * d$exposure + d$x2 + rnorm(200)
#' r <- exprspplr(d, y = "asthma", expo = "exposure", confs = c("x1", "x2"),
#'                nboot = 20)
#' r$ate
#' c(r$cilobs, r$ciupbs)
#'
#' # Any estimator with the same interface: here an ordinary regression.
#' ols <- function(data, outcome, treatment, covariates) {
#'   f <- stats::reformulate(c(treatment, covariates), outcome)
#'   cf <- summary(stats::lm(f, data = data))$coefficients
#'   list(ate = cf[treatment, 1], se = cf[treatment, 2], method = "OLS")
#' }
#' exprspplr(d, "asthma", "exposure", c("x1", "x2"), nboot = 20,
#'           estr = ols)$method
#'
#' # Fewer than 10 resamples cannot give an interval.
#' try(exprspplr(d, "asthma", "exposure", c("x1", "x2"), nboot = 5))
#' @export
exprspplr <- function(
  data,
  y,
  expo,
  confs,
  nboot = 100L,
  rstate = 42L,
  estr = NULL
) {
  f <- "exprspplr"
  if (!is.data.frame(data)) .ckstop(f, "`data` must be a data frame")
  .colnm(y, "y", f)
  .colnm(expo, "expo", f)
  .colnm(confs, "confs", f, several = TRUE)
  estr <- .esfun(estr, f)
  rstate <- .ckseed(rstate, "rstate", f)
  nboot <- .esnb(nboot, f)
  r <- if (is.null(estr)) {
    .plrfit(data, y, expo, confs, nboot, rstate, f)
  } else {
    .esuser(data, y, expo, confs, nboot, rstate, estr, f)
  }
  .esout(r$base, r$boot, f)
}

#' @rdname exprspplr
#' @export
print.exprspplr <- function(x, ...) {
  cat(
    "Exposure-response estimate: ", format(x$ate, digits = 4), "\n",
    "  Analytic standard error: ", format(x$seana, digits = 4), "\n",
    "  Bootstrap standard error: ", format(x$seboot, digits = 4),
    " (", x$nboot, " resamples)\n",
    "  95% percentile interval: ", format(x$cilobs, digits = 4), " to ",
    format(x$ciupbs, digits = 4), "\n",
    "  Method: ", x$method, "\n",
    sep = ""
  )
  invisible(x)
}

#' The built-in estimator on the full sample and the resamples: the rows and
#' folds drawn here with R's generator, the fits in the core.
#' @noRd
.plrfit <- function(data, y, expo, confs, nboot, rstate, fn) {
  keep <- .plrkeep(data, c(y, expo, confs), fn)
  n <- nrow(data)
  yv <- as.numeric(data[[y]])
  dv <- as.numeric(data[[expo]])
  xm <- matrix(
    as.numeric(unlist(data[confs], use.names = FALSE)),
    nrow = n
  )
  folds <- .plrfolds()
  rows0 <- which(keep)
  idx <- .clseed(rstate, lapply(seq_len(nboot), function(b) {
    sample.int(n, n, replace = TRUE)
  }))
  rb <- lapply(idx, function(i) i[keep[i]])
  ok <- lengths(rb) >= 10L
  smp <- c(list(rows0), rb[ok])
  fit <- .Call(
    C_clab_r_plr, yv, dv, xm, as.integer(unlist(smp)),
    as.integer(lengths(smp)),
    as.integer(unlist(lapply(lengths(smp), folds)))
  )
  if (is.na(fit[[1L]][1L])) {
    .ckstop(
      fn,
      paste(
        "the treatment has no variation left after partialling out the",
        "covariates"
      )
    )
  }
  est <- fit[[1L]][-1L]
  list(
    base = list(
      ate = fit[[1L]][1L],
      se = fit[[2L]][1L],
      method = "partially linear regression, DML2 cross-fitting, OLS nuisances"
    ),
    boot = est[!is.na(est)]
  )
}

#' exprspplr(): `estr` as a function (a name looked up), or NULL
#' @noRd
.esfun <- function(estr, f) {
  if (is.character(estr) && length(estr) == 1L && !is.na(estr)) {
    nm <- estr
    estr <- tryCatch(match.fun(estr), error = function(e) {
      .ckstop(f, "`estr` names no function: \"%s\"", nm)
    })
  }
  if (!is.null(estr) && !is.function(estr)) {
    .ckstop(
      f,
      "`estr` must be a function (one like the built-in estimator), or NULL"
    )
  }
  estr
}

#' `nboot` checked as a whole number of resamples up to a million, as an
#'   integer.
#' @noRd
.esnb <- function(nboot, f) {
  nboot <- .polsc(nboot, "nboot", f)
  if (nboot != round(nboot) || nboot > 1e6) {
    .ckstop(f, "`nboot` must be a whole number of resamples, at most 1000000")
  }
  as.integer(nboot)
}

#' exprspplr(): the caller's estimator on the full sample and the resamples
#' (a resample it fails on is left out)
#' @noRd
.esuser <- function(data, y, expo, confs, nboot, rstate, estr, f) {
  n <- nrow(data)
  base <- tryCatch(estr(data, y, expo, confs), error = function(e) {
    if (.istl(e)) stop(e)
    .ckstop(
      f,
      paste(
        "`estr` failed on the full sample, called as",
        "estr(data, y, expo, confs): %s"
      ),
      sub("\\.$", "", conditionMessage(e))
    )
  })
  if (!is.list(base) || !is.numeric(base[["ate"]])) {
    .ckstop(f, paste("`estr` must return a list with the estimate `ate`,",
                     "as the built-in estimator does"))
  }
  boot <- .clseed(rstate, {
    out <- numeric(0)
    for (b in seq_len(nboot)) {
      idx <- sample.int(n, n, replace = TRUE)
      rb <- tryCatch(
        estr(data[idx, , drop = FALSE], y, expo, confs),
        error = .tlerr(NULL)
      )
      if (is.list(rb) && is.numeric(rb[["ate"]])) {
        out <- c(out, as.numeric(rb[["ate"]]))
      }
    }
    out
  })
  list(base = base, boot = boot)
}

#' exprspplr(): the result from the estimate and its resampled estimates
#' @noRd
.esout <- function(base, boot, f) {
  if (length(boot) < 10L) {
    .ckstop(
      f,
      paste0(
        "Only %d successful bootstrap fits; need >=10. Inspect the ",
        "model's convergence on your resamples"
      ),
      length(boot)
    )
  }
  s <- .Call(C_clab_r_bootci, as.numeric(boot), c(0.025, 0.975))
  structure(
    list(
      ate = as.numeric(base$ate),
      seana = as.numeric(base$se),
      seboot = s[1L],
      cilobs = s[2L],
      ciupbs = s[3L],
      nboot = length(boot),
      method = paste0(
        if (is.null(base$method)) "exposure-response" else base$method,
        " + percentile bootstrap"
      )
    ),
    class = c("exprspplr", "list")
  )
}

#' .plrfit(): the complete rows of the columns, each column checked
#' @noRd
.plrkeep <- function(data, cols, fn) {
  miss <- setdiff(cols, names(data))
  if (length(miss)) {
    .ckstop(fn, "data is missing columns: %s", toString(miss))
  }
  keep <- stats::complete.cases(data[, cols, drop = FALSE])
  for (cl in cols) {
    if (!is.numeric(data[[cl]][keep])) {
      .ckstop(
        fn,
        paste0(
          "column `%s` must be numeric (a factor or character column is ",
          "not a code)"
        ),
        cl
      )
    }
  }
  if (sum(keep) < 10L) {
    .ckstop(
      fn,
      "need at least 10 complete rows for 5 folds; have %d",
      sum(keep)
    )
  }
  keep
}

#' the folds plrcf() draws: seed 1 for every fit, so one set per size
#' @noRd
.plrfolds <- function() {
  fd <- new.env(parent = emptyenv())
  function(m) {
    k <- as.character(m)
    if (is.null(fd[[k]])) {
      fd[[k]] <- .clseed(1L, sample(rep_len(seq_len(5L), m)))
    }
    fd[[k]]
  }
}
