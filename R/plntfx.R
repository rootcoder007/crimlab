#' Does the analysis recover a planted effect?
#'
#' Plants effects of known size in the real data and checks that the
#' analysis finds them: the outcome is shuffled across rows, which removes
#' whatever association it had with the treatment and the covariates
#' while keeping its distribution, an effect `eff` is added to the treated
#' (\eqn{y^*_i = y_{\pi(i)} + \delta d_i}{y*_i = y_pi(i) + eff d_i}, with
#' \eqn{\pi}{pi} a random permutation of the rows and \eqn{\delta}{eff} the
#' planted effect), and the analysis is run again, `nrep` times for each
#' effect. An analysis that is biased, or whose intervals are too narrow,
#' shows it here on data where the truth is known: a positive control,
#' the counterpart of the negative controls of Lipsitch, Tchetgen
#' Tchetgen and Cohen (2010).
#'
#' The analysis is the coefficient of `d` in the least squares fit of the
#' outcome on an intercept, `x` and `d`, with a classical or HC1 standard
#' error and Student's t interval at `level`, as [falsctl()] fits it. With
#' \eqn{\tilde d}{d~} and \eqn{\tilde y}{y~} the residuals of `d` and of
#' the outcome on the intercept and `x` (Frisch-Waugh-Lovell), \eqn{e} the
#' residuals of the fit and \eqn{q} the coefficients (`x`, the intercept
#' and `d`), \deqn{\hat\beta = \frac{\sum_i \tilde d_i \tilde
#' y_i}{\sum_i \tilde d_i^2}, \quad V_{iid} = \frac{\sum_i e_i^2 / (n -
#' q)}{\sum_i \tilde d_i^2}, \quad V_{hc1} = \frac{n}{n - q}
#' \frac{\sum_i \tilde d_i^2 e_i^2}{(\sum_i \tilde d_i^2)^2},}{
#' b = sum_i d~_i y~_i / sum_i d~_i^2,
#' V_iid = (sum_i e_i^2 / (n - q)) / sum_i d~_i^2,
#' V_hc1 = n / (n - q) sum_i d~_i^2 e_i^2 / (sum_i d~_i^2)^2,}
#' and the interval \eqn{\hat\beta \pm t_{n - q} \sqrt V}{b +/- t_(n -
#' q) sqrt(V)}. For
#' each effect, over the \eqn{R} = `nrep` estimates \eqn{\hat\beta_r}{b_r}:
#' `mean` \eqn{\bar\beta}{bbar} and `sd` (divisor \eqn{R - 1}) of the
#' estimates, `bias` \eqn{= \bar\beta - \delta}{= bbar - eff}, `rmse`
#' \eqn{= \sqrt{\sum_r (\hat\beta_r - \delta)^2 / R}}{= sqrt(sum_r (b_r -
#' eff)^2 / R)}, `cover` (the share of intervals holding `eff`), `rej`
#' (the share rejecting 0 at `1 - level`: the power at `eff`, the size at
#' 0), and `ok`, whether `|bias|` is at most `tol`. By default `tol` is
#' three Monte Carlo standard errors of the mean, \eqn{3\, \mathrm{sd} /
#' \sqrt R}{3 sd / sqrt(R)} (Morris, White and Crowther 2019). One
#' shuffle serves every effect, and
#' the shuffles come from the package's generator.
#'
#' \strong{Setting and notation.} Rows \eqn{i = 1, \dots, n}{i = 1,
#' ..., n} with outcome \eqn{y_i}, treatment \eqn{d_i} and covariates
#' \eqn{x_i}; \eqn{q = p + 2} coefficients (\eqn{p} the columns of
#' `x`); \eqn{\delta}{eff} a planted effect, \eqn{r = 1, \dots, R}{r =
#' 1, ..., R} the shuffles. The interval of shuffle \eqn{r} covers when
#' \eqn{|\hat\beta_r - \delta| \le t_{n-q, (1+\mathrm{level})/2}
#' \sqrt{V_r}}{|b_r - eff| <= t_(n - q, (1 + level) / 2) sqrt(V_r)}, and
#' rejects 0 when \eqn{|\hat\beta_r| > t_{n-q, (1+\mathrm{level})/2}
#' \sqrt{V_r}}{|b_r| > t sqrt(V_r)}.
#'
#' \strong{Algorithm.} The projection off \eqn{[1, x]} is formed once;
#' each shuffle is a Fisher-Yates pass over the previous order (a uniform
#' permutation) with one xorshift64* stream from `seed`, and the residual
#' of \eqn{y^*} is that of the shuffled \eqn{y} plus \eqn{\delta \tilde
#' d}{eff d~}, so one projection serves every effect. Since \eqn{\tilde
#' d}{d~} is fixed, \eqn{\hat\beta_r(\delta) = \hat\beta_r(0) + \delta}{b_r(eff)
#' = b_r(0) + eff} and \eqn{V_r} does not depend on \eqn{\delta}{eff}:
#' `bias`, `sd`, `rmse` and `cover` are the same for every effect up to
#' rounding, and only `rej` changes. Means and variances by Welford's
#' updates; \eqn{O(R n (p + m))}{O(R n (p + m))} for \eqn{m} effects.
#'
#' \strong{Assumptions.} The check is valid for the linear analysis
#' named; the shuffled data satisfy the null of no association by
#' construction (exchangeable outcomes), so it tests the estimator and its
#' standard error, not the identifying assumptions of the real analysis.
#'
#' The check is a necessary condition, not proof of a sound analysis:
#' shuffling breaks every link between the outcome and the covariates, so
#' confounding that lives in those links is absent from the planted data.
#' A failed check (bias or coverage off) shows a problem in the estimator
#' or its standard error; a passed one does not rule out confounding in
#' the real data.
#'
#' Errors: `y`, `d` or `x` not naming numeric columns of `data`, or naming
#' one column twice, a `d` that does not vary or is a combination of `x`,
#' no more rows than covariates plus two, `eff` not finite numbers,
#' `nrep`, `level` or `tol` out of range.
#'
#' @inheritParams cemtch
#' @inheritParams rndalc
#' @inheritParams ifesc
#' @param d The name of the treatment column (numbers; it must vary).
#' @param x `NULL` or the names of the covariate columns (numbers); for
#'   `print()`, an object of class `plntfx`.
#' @param eff The effects to plant, in the outcome's units: finite numbers.
#' @param nrep The shuffles per effect: a whole number from 2 to 1000000.
#'   Default 200.
#' @param se `"hc1"` (the default) or `"iid"`.
#' @param level The level of the intervals: one number strictly between 0
#'   and 1. Default 0.95.
#' @param tol `NULL` (three Monte Carlo standard errors) or the largest
#'   `|bias|` accepted: one number from 0.
#' @return An object of class `plntfx`, a list: `tab`, a data frame with
#'   one row per effect (`eff`, `mean`, `bias`, `sd`, `rmse`, `cover`,
#'   `rej`, `tol`, `ok`); and `nrep`, `se`, `level` and `seed`.
#' @references
#'   Lipsitch, M., Tchetgen Tchetgen, E. and Cohen, T. (2010). Negative
#'   controls: a tool for detecting confounding and bias in observational
#'   studies. *Epidemiology*, 21(3), 383-388.
#'   \doi{10.1097/EDE.0b013e3181d61eeb}
#'
#'   Morris, T. P., White, I. R. and Crowther, M. J. (2019). Using
#'   simulation studies to evaluate statistical methods. *Statistics in
#'   Medicine*, 38(11), 2074-2102. \doi{10.1002/sim.8086}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' d <- data.frame(age = runif(200, 18, 60), t = rbinom(200, 1, 0.4))
#' d$y <- 0.02 * d$age + rnorm(200)
#' plntfx(d, "y", "t", x = "age", eff = c(0, 0.25, 0.5), nrep = 200,
#'        seed = 1)
#' @export
plntfx <- function(
  data,
  y,
  d,
  x = NULL,
  eff,
  nrep = 200,
  se = c("hc1", "iid"),
  level = 0.95,
  tol = NULL,
  seed = NULL
) {
  f <- "plntfx"
  dd <- .axdat(data, f)
  .axcols(dd, y, "y", f, n = 1L)
  .axcols(dd, d, "d", f, n = 1L)
  .axcols(dd, x, "x", f, null = TRUE)
  if (d == y || any(c(y, d) %in% x)) {
    .ckstop(f, "`y`, `d` and `x` must name different columns")
  }
  se <- .ckmarg("se", f)
  yv <- .axmat(dd, y, f)[, 1L]
  dv <- .axmat(dd, d, f)[, 1L]
  xm <- .axmat(dd, x, f)
  if (nrow(dd) <= length(x) + 2L) {
    .ckstop(f, "`data` needs more rows than covariates plus two")
  }
  if (all(dv == dv[1L])) .ckstop(f, "column `%s` must vary", d)
  eff <- .cknum(eff, "eff", f, scalar = FALSE)
  nrep <- .cknum(nrep, "nrep", f, min = 2, max = 1e6, whole = TRUE)
  level <- .xpopen(level, "level", f)
  if (!is.null(tol)) tol <- .cknum(tol, "tol", f, min = 0)
  seed <- .xpseed(seed, f)
  o <- .Call(C_clab_r_plntfx, xm, yv, dv, eff, as.integer(nrep), se == "hc1",
             level, seed)
  m <- length(eff)
  mn <- o[seq_len(m)]
  sdv <- o[m + seq_len(m)]
  tl <- if (is.null(tol)) 3 * sdv / sqrt(nrep) else rep(tol, m)
  tab <- data.frame(eff = eff, mean = mn, bias = mn - eff, sd = sdv,
                    rmse = o[2L * m + seq_len(m)],
                    cover = o[3L * m + seq_len(m)],
                    rej = o[4L * m + seq_len(m)], tol = tl,
                    ok = abs(mn - eff) <= tl)
  structure(list(tab = tab, nrep = nrep, se = se, level = level, seed = seed),
            class = "plntfx")
}

#' @rdname plntfx
#' @inheritParams cemtch
#' @export
print.plntfx <- function(x, ...) {
  t <- x[["tab"]]
  cat("plntfx: ", sum(t$ok), " of ", nrow(t),
      " planted effect(s) recovered within tolerance over ",
      format(x[["nrep"]], scientific = FALSE), " shuffles\n", sep = "")
  print(t, row.names = FALSE, digits = 4)
  invisible(x)
}
