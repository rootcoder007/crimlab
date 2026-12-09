#' Alert complexity and placement volatility, pooled or by fiscal year
#'
#' The analysis of Ruhela (2026) on any release of Ontario's restrictive
#' confinement records: from the person-year table ([otpyr()]) it gives,
#' for the years pooled or for each fiscal year, the share of person-years
#' with complex alert profiles (`cx = 1`), mean placement volatility by
#' group, the crude Poisson rate ratio (the ratio of the two means,
#' infinite when every count without complex alerts is 0), the one-to-one
#' nearest-neighbour propensity matching without replacement of each
#' complex person-year to a control on age group, gender and fiscal year
#' ([cbatt()], in 'MatchIt''s default order), the count model on the
#' matched frame with a random intercept per regional cluster
#' ([cntmix()]), and the bounds on the average effect on the matched
#' frame with no assumption and under monotone treatment response and
#' selection ([mtrbnd()]).
#'
#' It asks whether person-years with complex alert profiles see more
#' regional placement changes than comparable person-years without. In
#' symbols, with \eqn{\bar v_1}{vbar1} and \eqn{\bar v_0}{vbar0}
#' the mean
#' changes (`vm`) of person-years with and without complex alerts,
#' `crude` is \eqn{\bar v_1 / \bar v_0}{vbar1 / vbar0} on the whole
#' sample. On the matched frame (`nm` rows), the count model is
#' \deqn{\log E(v_{ij} \mid u_j) = \alpha + \beta \, cx_{ij} + w_{ij}'\gamma
#'   + u_j,}{log E(v_ij | u_j) = a + b cx_ij + w_ij'g + u_j,}
#' \eqn{w} the indicators of age group, gender and (with `yterm`) fiscal
#' year, and \eqn{u_j} the normal random intercept of regional cluster
#' \eqn{j} (Poisson or negative binomial, [cntmix()]); `irr` is
#' \eqn{\exp(\hat\beta)}{exp(b)}, with `lo` and `hi` its interval from
#' [cntmix()]. With \eqn{m_1} and \eqn{m_0} the matched means (`vm1m`,
#' `vm0m`), \eqn{q_1} and \eqn{q_0 = 1 - q_1} the matched shares of the
#' two groups (one half each after one-to-one matching) and \eqn{K} the
#' largest matched count (`ymax`), the no-assumption bounds on the
#' average effect are
#' \deqn{[\, q_1 m_1 - q_0 m_0 - q_1 K, \ q_1 m_1 + q_0 K - q_0 m_0 \,]}{[q1
#'   m1 - q0 m0 - q1 K, q1 m1 + q0 K - q0 m0]}
#' (`mlo`, `mhi`; Manski 1990), and under monotone treatment response and
#' monotone treatment selection together the bounds are \eqn{[0, m_1 -
#' m_0]} (`bhi` the upper end; Manski and Pepper 2000). A `bhi` below 0
#' means the data contradict the two assumptions together.
#'
#' Read `irr` as the ratio of expected changes, complex against not, among
#' matched person-years of the same age group, gender and year: above 1,
#' more changes with complex alerts. It is an association adjusted for
#' those covariates, not the effect of alerts on any one person; alerts
#' and placements share causes (behaviour, needs, institution) that the
#' records do not hold, which is why the bounds are reported beside it.
#'
#' A single fiscal year cannot identify a year term: `by = "pool"` with one
#' year and `yterm = TRUE` is refused; `by = "year"` drops the term in each
#' year and says so. A sample with no complex person-year, or none without,
#' is refused, naming it. A covariate with one value in a sample (one
#' gender in a year, say) is left out of that sample's models; a sample
#' with one value of every covariate is refused.
#'
#' @section Setting and notation:
#' Person-years \eqn{i}{i} in regional clusters \eqn{j}{j}, with
#' \eqn{cx_{ij} \in \{0, 1\}}{cx_ij in {0, 1}} (the treatment
#' \eqn{D}{D}), the count of regional changes \eqn{v_{ij}}{v_ij} (`vm`), and
#' covariates \eqn{w_{ij}}{w_ij}; the matched frame of `nm` rows; the
#' symbols above. The target of the count model is \eqn{\beta}{b}, the log
#' rate ratio of complex alerts given the covariates and the cluster.
#'
#' @section Algorithm:
#' For the pooled sample or each year: (1) the group means and the crude
#' ratio; (2) the propensity of `cx` on the covariates by the logistic
#' regression of [cbatt()] and greedy one-to-one matching without
#' replacement (no caliper), treated units in decreasing propensity; (3)
#' [cntmix()] on the matched frame (Laplace approximation, BFGS); (4) the
#' bounds of [mtrbnd()] from the matched means, shares and largest count.
#' Each step's own convergence rules apply.
#'
#' `proof("cxvol")` names the machine-checked theorems behind this measure.
#'
#' @param x A person-year table from [otpyr()], or what [otpyr()] takes (a
#'   data frame of the release or a table key).
#' @param by `"pool"` (the default) for the years together, `"year"` for
#'   each year.
#' @param yterm `TRUE` to adjust for the fiscal year in the pooled
#'   propensity and count models. Default `TRUE`.
#' @param fam The family of [cntmix()]: `"nb"` (the default) or
#'   `"poisson"`.
#' @param ... Passed to [otpyr()] when `x` is not a person-year table.
#' @return An object of class `cxvol`, a list: `res`, one row per sample
#'   (`sample`, `n`, `n1`, `share`, `vm`, `vm1`, `vm0`, `crude`, `nm`,
#'   `vm1m`, `vm0m`, `irr`, `lo`, `hi`, `est`, `se`, `p`, `ncl`, `fam`,
#'   `mlo`, `mhi`, `bhi`: the Manski bounds and the upper bound under both
#'   monotonicity assumptions, whose lower bound is 0; `ymax`, the largest
#'   count on the matched frame, the range used by the bounds; `note`, why
#'   the rate ratio has no estimate when it has none, such as a group whose
#'   counts on the matched frame are all 0, else `""`); `fits`, the
#'   [cntmix()] fits; `by`; `yterm`.
#' @references Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data
#'   Capsules with Provenance. R package version 1.1.1.
#'   \doi{10.32614/CRAN.package.rmoriebricklayer}
#'
#'   Ruhela, V. S. (2026). Alert complexity and placement volatility in
#'   Ontario restrictive confinement data. Major research paper, Centre
#'   for Criminology and Sociolegal Studies, University of Toronto.
#'
#'   Manski, C. F. (1990). Nonparametric bounds on treatment effects.
#'   *American Economic Review*, 80(2), 319-323.
#'
#'   Manski, C. F. and Pepper, J. V. (2000). Monotone instrumental
#'   variables: with an application to the returns to schooling.
#'   *Econometrica*, 68(4), 997-1010. \doi{10.1111/1468-0262.00144}
#' @seealso [otpyr()] for the person-year table, [cbatt()], [cntmix()],
#'   [mtrbnd()], [cxdml()], [cxyoy()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' n <- 600
#' p <- data.frame(year = sample(2025:2026, n, TRUE),
#'                 gender = sample(c("Male", "Female"), n, TRUE, c(9, 1)),
#'                 age = sample(c("18 to 24", "25 to 49", "50+"), n, TRUE),
#'                 rc = sample(c("A", "B", "A + B", "C"), n, TRUE),
#'                 cx = rbinom(n, 1, 0.2))
#' p$vm <- rpois(n, exp(-2 + 0.3 * p$cx + (p$rc == "A + B")))
#' cxvol(p, fam = "poisson")
#' @export
cxvol <- function(
  x,
  by = c("pool", "year"),
  yterm = TRUE,
  fam = c("nb", "poisson"),
  ...
) {
  fn <- "cxvol"
  by <- .ckmarg("by", fn)
  fam <- .ckmarg("fam", fn)
  yterm <- .ckflag(yterm, "yterm", fn)
  p <- .cxpy(x, fn, ...)
  s <- .cxsplit(p, by, yterm, fn)
  out <- lapply(names(s), function(nm) {
    .cxone(s[[nm]]$d, s[[nm]]$yt, fam, nm, fn)
  })
  structure(
    list(
      res = do.call(rbind, lapply(out, `[[`, "row")),
      fits = stats::setNames(lapply(out, `[[`, "fit"), names(s)),
      by = by,
      yterm = yterm
    ),
    class = "cxvol"
  )
}

#' @export
print.cxvol <- function(x, ...) {
  cat(
    "cxvol: alert complexity (cx) and placement volatility (vm), ",
    if (x$by == "pool") "years pooled" else "each fiscal year (no year term)",
    if (x$by == "pool" && !x$yterm) ", no year term",
    "\n",
    sep = ""
  )
  r <- x$res
  print(
    data.frame(
      sample = r$sample,
      n = r$n,
      cx = r$share,
      vm1 = r$vm1,
      vm0 = r$vm0,
      crude = r$crude,
      matched = r$nm,
      irr = r$irr,
      lo = r$lo,
      hi = r$hi,
      p = signif(r$p, 3),
      bound = r$bhi
    ),
    row.names = FALSE,
    digits = 4
  )
  cat(
    "irr: rate ratio of the matched count model (",
    r$fam[1L],
    "); bound: upper end of [0, bound] under monotone response and\n",
    "selection (below 0, the data contradict the two assumptions)\n",
    sep = ""
  )
  nt <- nzchar(r$note)
  if (any(nt)) {
    cat(paste0("note (", r$sample[nt], "): ", r$note[nt], "\n"), sep = "")
  }
  invisible(x)
}

#' Double machine learning of the effect of alert complexity
#'
#' The interactive regression model of Chernozhukov et al. (2018) for the
#' effect of complex alert profiles (`cx`) on placement volatility (`vm`)
#' on the person-year table, by [dmlx()]: random forests (or another
#' learner of [dmlx()]) for the outcome regressions and the propensity,
#' `nfold`-fold cross-fitting, propensities kept within `trim` of 0 and 1,
#' covariates gender, age group, regional cluster and (pooled, with
#' `yterm`) fiscal year. Both the average effect (ATE) and the effect on
#' the treated (ATTE) are given, from one set of cross-fitted nuisances.
#' The same refusals as [cxvol()] apply, and a sample with fewer
#' person-years than `nfold` in either group is refused.
#'
#' With \eqn{\hat g_d(X)}{g_d(X)} the cross-fitted outcome regressions for
#' \eqn{cx = d}, \eqn{\hat m(X)}{m(X)} the cross-fitted propensity (kept in
#' \eqn{[trim, 1 - trim]}) and \eqn{D} the indicator of complex alerts,
#' the ATE is the mean of the orthogonal score
#' \deqn{\hat g_1(X) - \hat g_0(X) + \frac{D (Y - \hat g_1(X))}{\hat m(X)} -
#'   \frac{(1 - D)(Y - \hat g_0(X))}{1 - \hat m(X)},}{g1(X) - g0(X) + D (Y -
#'   g1(X)) / m(X) - (1 - D)(Y - g0(X)) / (1 - m(X)),}
#' and the ATTE the solution of the score of the treated (Chernozhukov et
#' al. 2018, sec. 5.1), both with the standard errors of [dmlx()] and
#' intervals \eqn{\hat\theta \pm 1.96 \, se}{est +- 1.96 se}. The effects
#' are differences in expected changes per person-year (additive), not
#' ratios as in [cxvol()]. They rest on the covariates holding every
#' common cause of alerts and changes, which records of this kind do not
#' guarantee.
#'
#' @section Setting and notation:
#' Person-years with outcome \eqn{Y}{Y} (`vm`), treatment \eqn{D}{D}
#' (`cx`) and covariates \eqn{X}{X} (gender, age group, cluster and the
#' year); estimands \eqn{\theta_{ATE} = E[Y(1) - Y(0)]}{theta_ATE = E[Y(1) -
#' Y(0)]} and \eqn{\theta_{ATTE} = E[Y(1) - Y(0) \mid D = 1]}{theta_ATTE =
#' E[Y(1) - Y(0) | D = 1]}; \eqn{\hat g_d}{g_d} and \eqn{\hat m}{m} the
#' cross-fitted nuisances.
#'
#' @section Algorithm:
#' [dmlx()] with the interactive model: `nfold` folds drawn at `seed`, the
#' learners fitted on each fold's complement and predicted on the fold,
#' propensities clipped to \eqn{[trim, 1 - trim]}{[trim, 1 - trim]}, then
#' the two scores' means (the ATTE as the ratio of the summed score of the
#' treated to the treated share) and their standard errors from the
#' scores' variance.
#'
#' @section Assumptions:
#' Unconfoundedness given \eqn{X}{X}, overlap (the trimming hides its
#' failure rather than curing it), independent person-years (a person
#' over several years is not independent: the standard errors are then
#' too small), and learners whose errors shrink fast enough.
#'
#' `proof("cxdml")` names the machine-checked theorems behind this measure.
#'
#' @inheritParams cxvol
#' @param lrn The learner of [dmlx()], for both nuisances. Default `"forest"`.
#' @param ntree The trees of a forest. Default `500`.
#' @param nfold The folds of the cross-fitting: a whole number from 2.
#'   Default `3`.
#' @param trim Propensities are kept within `trim` of 0 and 1. Default `0.01`.
#' @param seed The seed of the folds and of the learners. Default `1`.
#' @return An object of class `cxdml`: a data frame with one row per sample
#'   and estimand (`sample`, `n`, `estimand`, `est`, `se`, `lo`, `hi`).
#' @references Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E.,
#'   Hansen, C., Newey, W. and Robins, J. (2018). Double/debiased machine
#'   learning for treatment and structural parameters. *The Econometrics
#'   Journal*, 21(1), C1-C68. \doi{10.1111/ectj.12097}
#' @seealso [dmlx()], [cxvol()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' n <- 400
#' p <- data.frame(year = sample(2025:2026, n, TRUE),
#'                 gender = sample(c("Male", "Female"), n, TRUE),
#'                 age = sample(c("18 to 24", "25 to 49"), n, TRUE),
#'                 rc = sample(c("A", "B"), n, TRUE), cx = rbinom(n, 1, 0.3))
#' p$vm <- rpois(n, exp(-1.5 + 0.4 * p$cx))
#' cxdml(p, lrn = "glm")
#' @export
cxdml <- function(
  x,
  by = c("pool", "year"),
  yterm = TRUE,
  lrn = "forest",
  ntree = 500,
  nfold = 3,
  trim = 0.01,
  seed = 1,
  ...
) {
  fn <- "cxdml"
  by <- .ckmarg("by", fn)
  yterm <- .ckflag(yterm, "yterm", fn)
  nfold <- .cknum(nfold, "nfold", fn, min = 2, max = 1e6, whole = TRUE)
  seed <- .ckseed(seed, "seed", fn)
  s <- .cxsplit(.cxpy(x, fn, ...), by, yterm, fn)
  out <- do.call(
    rbind,
    lapply(names(s), function(nm) {
      .cxdone(s[[nm]]$d, s[[nm]]$yt, nm, lrn, ntree, nfold, trim, seed, fn)
    })
  )
  structure(out, class = c("cxdml", "data.frame"))
}

#' @export
print.cxdml <- function(x, ...) {
  cat("cxdml: interactive model, effect of cx on vm (additive scale)\n")
  print(as.data.frame(unclass(x)), row.names = FALSE, digits = 4)
  invisible(x)
}

#' Placement volatility events by fiscal year
#'
#' The year-over-year table of placement volatility (Ruhela 2026,
#' Appendix E, Table E15) from the person-year table: for each fiscal year
#' the regional changes (`vm` summed), placements, person-years, the rates
#' of changes per 1,000 placements and per 1,000 person-years with exact
#' Poisson intervals, each year's share of all changes, and the percent
#' changes from the previous year of the count and of both rates. With
#' \eqn{n} the year's changes, \eqn{E} its placements (or person-years)
#' and \eqn{\alpha = 1 - level}{alpha = 1 - level}, the rate and its exact
#' (Garwood 1936)
#' interval are
#' \deqn{1000 \, \frac{n}{E}, \qquad \Big[\, 1000 \,
#'   \frac{G^{-1}(\alpha/2; n)}{E}, \ 1000 \, \frac{G^{-1}(1 - \alpha/2;
#'   n + 1)}{E} \,\Big],}{1000 n / E, [1000 qgamma(a/2, n) / E, 1000
#'   qgamma(1 - a/2, n + 1) / E],}
#' \eqn{G^{-1}(p; s)} the \eqn{p} quantile of the gamma distribution of
#' shape \eqn{s} and scale 1, so a count of 0 has lower limit 0. The
#' percent change of a value \eqn{v} is \eqn{100 (v_t / v_{t-1} -
#' 1)}{100 (v_t / v_(t-1) - 1)}, `NA` in the first year. A year with no
#' placement is refused: its rate per placement has no denominator.
#'
#' The two rates can disagree in direction: placements per person-year
#' move too, and the placement denominator absorbs their growth.
#'
#' @section Setting and notation:
#' Fiscal years \eqn{t}{t}, changes \eqn{n_t}{n_t}, placements and
#' person-years \eqn{E_t}{E_t}, \eqn{\alpha}{alpha} as above; the share of
#' a year is \eqn{n_t / \sum_s n_s}{n_t / sum_s n_s}.
#'
#' @section Algorithm:
#' Sums by year, the rates, the gamma quantiles (`qgamma()`) for the
#' limits, and the percent changes from the year before in the table's
#' order. Closed forms.
#'
#' @section Assumptions:
#' The interval treats the year's changes as a Poisson count with the
#' denominator fixed; changes cluster in people (one person moved many
#' times), which makes the counts overdispersed and the intervals too narrow.
#'
#' `proof("cxyoy")` names the machine-checked theorems behind this measure.
#'
#' @inheritParams cxvol
#' @param level The confidence level of the gamma intervals of both rates:
#'   one number strictly between 0 and 1. Default `0.95`.
#' @return A data frame of class `cxyoy`, one row per fiscal year: `year`,
#'   `vm`, `np`, `py`, `rnp`, `rnplo`, `rnphi` (per 1,000 placements),
#'   `rpy`, `rpylo`, `rpyhi` (per 1,000 person-years), `share`, `dvm`,
#'   `drnp`, `drpy` (percent changes from the previous year).
#' @references Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data
#'   Capsules with Provenance. R package version 1.1.1.
#'   \doi{10.32614/CRAN.package.rmoriebricklayer}
#'
#'   Ruhela, V. S. (2026). Alert complexity and placement volatility in
#'   Ontario restrictive confinement data. Major research paper, Centre
#'   for Criminology and Sociolegal Studies, University of Toronto.
#'
#'   Garwood, F. (1936). Fiducial limits for the Poisson distribution.
#'   *Biometrika*, 28(3-4), 437-442. \doi{10.1093/biomet/28.3-4.437}
#' @seealso [cxvol()], [otpyr()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' p <- data.frame(year = rep(2024:2026, c(50, 60, 70)), vm = rpois(180, 0.2),
#'                 np = rpois(180, 20) + 1)
#' cxyoy(p)
#' @export
cxyoy <- function(x, level = 0.95, ...) {
  fn <- "cxyoy"
  level <- .xpopen(level, "level", fn)
  .cktxt(x, "x", fn)
  p <- if (is.data.frame(x) && all(c("year", "vm", "np") %in% names(x))) {
    x
  } else {
    .clas(fn, otpyr(x, ...))
  }
  p <- .cyck(p, fn)
  y <- factor(p$year, sort(unique(p$year)))
  vm <- as.vector(tapply(p$vm, y, sum))
  np <- as.vector(tapply(p$np, y, sum))
  py <- as.vector(table(y))
  a <- (1 - level) / 2
  lo <- ifelse(vm == 0, 0, stats::qgamma(a, vm))
  hi <- stats::qgamma(1 - a, vm + 1)
  pc <- function(v) c(NA, 100 * (v[-1L] / v[-length(v)] - 1))
  out <- data.frame(
    year = levels(y),
    vm = vm,
    np = np,
    py = py,
    rnp = 1000 * vm / np,
    rnplo = 1000 * lo / np,
    rnphi = 1000 * hi / np,
    rpy = 1000 * vm / py,
    rpylo = 1000 * lo / py,
    rpyhi = 1000 * hi / py,
    share = vm / sum(vm),
    dvm = pc(vm),
    drnp = pc(vm / np),
    drpy = pc(vm / py)
  )
  structure(out, class = c("cxyoy", "data.frame"))
}

#' @export
print.cxyoy <- function(x, ...) {
  cat("cxyoy: regional changes per fiscal year\n")
  print(as.data.frame(unclass(x)), row.names = FALSE, digits = 4)
  invisible(x)
}

#' cxyoy()'s table checked: a person-year or more, every year given, the
#' counts of changes and of placements whole numbers from 0, and each
#' year with a placement (the denominator of its rate).
#' @noRd
.cyck <- function(p, fn) {
  if (!nrow(p) || anyNA(p$year)) {
    .ckstop(fn, "`x` must have a person-year or more, each with its `year`")
  }
  p$vm <- .cknum(p$vm, "vm", fn, scalar = FALSE, min = 0, whole = TRUE)
  p$np <- .cknum(p$np, "np", fn, scalar = FALSE, min = 0, whole = TRUE)
  np <- tapply(p$np, p$year, sum)
  if (any(np == 0)) {
    .ckstop(fn, "year %s has no placement: no rate per placement",
            names(np)[np == 0][1L])
  }
  p
}

#' The person-year table, built when x is not one; its columns checked.
#' @noRd
.cxpy <- function(x, fn, ...) {
  p <- if (
    inherits(x, "otpyr") ||
      (is.data.frame(x) &&
        all(
          c("year", "vm", "cx", "gender", "age", "rc") %in% names(x)
        ))
  ) {
    x
  } else {
    .clas(fn, otpyr(x, ...))
  }
  need <- c("year", "vm", "cx", "gender", "age", "rc")
  if (!all(need %in% names(p)) || anyNA(p[need])) {
    .ckstop(
      fn,
      "`x` must be a person-year table with %s, none missing",
      toString(need)
    )
  }
  if (is.logical(p$cx)) {
    p$cx <- as.numeric(p$cx)
  }
  if (!is.numeric(p$cx) || !all(p$cx %in% 0:1)) {
    .ckstop(fn, "`cx` must be 0 or 1 (or TRUE or FALSE) in every person-year")
  }
  p$vm <- .cknum(p$vm, "vm", fn, scalar = FALSE, min = 0, whole = TRUE)
  p
}

#' The samples: all years, or one per year; whether each takes a year term.
#' @noRd
.cxsplit <- function(p, by, yterm, fn) {
  yrs <- sort(unique(p$year))
  if (by == "pool") {
    if (yterm && length(yrs) < 2L) {
      .ckstop(
        fn,
        paste0(
          "one fiscal year (%s) cannot identify a year term: ",
          "set yterm = FALSE, or by = \"year\""
        ),
        yrs
      )
    }
    nm <- if (length(yrs) > 1L) {
      paste(range(yrs), collapse = "-")
    } else {
      as.character(yrs)
    }
    return(stats::setNames(
      list(list(d = p, yt = yterm && length(yrs) > 1L)),
      nm
    ))
  }
  stats::setNames(
    lapply(yrs, function(y) list(d = p[p$year == y, ], yt = FALSE)),
    as.character(yrs)
  )
}

#' One sample: descriptives, crude ratio, matching, count model, bounds.
#' @noRd
.cxone <- function(d, yt, fam, nm, fn) {
  # cx is 0 or 1 in every row (.cxpy()), never missing
  if (!any(d$cx == 1) || !any(d$cx == 0)) {
    .ckstop(
      fn,
      "sample %s has no person-year with cx = %d: no contrast can be estimated",
      nm,
      if (any(d$cx == 1)) 0L else 1L
    )
  }
  ds <- .cxdes(d[c("age", "gender", if (yt) "year")], nm, fn)
  cv <- ds$cv
  X <- ds$X
  m <- .clas(fn, cbatt(d$vm, d$cx, X, est = "psm", tgt = "att", reps = 0))
  rows <- c(m$match$focal, m$match$match)
  md <- d[rows, ]
  fit <- .clas(
    fn,
    cntmix(
      md$vm,
      data.frame(cx = md$cx, cv[rows, , drop = FALSE]),
      md$rc,
      fam = fam
    )
  )
  list(fit = fit, row = .cxrow(d, md, fit, nm, fn))
}

#' The row of one sample: descriptives, crude ratio, model and bounds.
#' @noRd
.cxrow <- function(d, md, fit, nm, fn) {
  z <- factor(md$cx, 0:1)
  b0 <- .clas(fn, mtrbnd(md$vm, z, 0, max(md$vm), "none"))$bnd
  b2 <- .clas(fn, mtrbnd(md$vm, z, 0, max(md$vm), "both"))$bnd
  t1 <- fit$coef[fit$coef$term == "cx", ]
  data.frame(
    sample = nm,
    n = nrow(d),
    n1 = sum(d$cx),
    share = mean(d$cx),
    vm = mean(d$vm),
    vm1 = mean(d$vm[d$cx == 1]),
    vm0 = mean(d$vm[d$cx == 0]),
    crude = mean(d$vm[d$cx == 1]) / mean(d$vm[d$cx == 0]),
    nm = nrow(md),
    vm1m = mean(md$vm[md$cx == 1]),
    vm0m = mean(md$vm[md$cx == 0]),
    t1[c("irr", "lo", "hi", "est", "se", "p")],
    ncl = fit$ngrp,
    fam = fit$fam,
    mlo = b0$atelo[2L],
    mhi = b0$atehi[2L],
    bhi = b2$atehi[2L],
    ymax = max(md$vm),
    note = paste(grep("(^|, )cx(, |: )", fit$notes, value = TRUE),
                 collapse = "; "),
    row.names = NULL
  )
}

#' The covariates as factors (cv) and as indicator columns (X). A covariate
#' with one value in the sample (one gender in a year, say) tells nothing
#' apart and is left out of both; model.matrix() would stop on it.
#' @noRd
.cxdes <- function(cv, nm, fn) {
  cv[] <- lapply(cv, function(v) factor(as.character(v)))
  cv <- cv[vapply(cv, nlevels, 1L) > 1L]
  if (!length(cv)) {
    .ckstop(
      fn,
      "sample %s has one value of every covariate: nothing to adjust for",
      nm
    )
  }
  X <- .dsgn(cv, fn)[, -1L, drop = FALSE]
  list(cv = cv, X = X[, apply(X, 2L, stats::var) > 0, drop = FALSE])
}

#' One sample's ATE and ATTE, the nuisances learned once.
#' @noRd
.cxdone <- function(d, yt, nm, lrn, ntree, nfold, trim, seed, fn) {
  if (sum(d$cx == 1) < nfold || sum(d$cx == 0) < nfold) {
    .ckstop(
      fn,
      "sample %s has too few person-years in a group for %d folds",
      nm,
      nfold
    )
  }
  X <- .cxdes(d[c("gender", "age", "rc", if (yt) "year")], nm, fn)$X
  fold <- .clseed(seed, sample(rep_len(seq_len(nfold), nrow(d))))
  a <- .clas(
    fn,
    dmlx(
      d$vm,
      d$cx,
      X,
      "irm",
      fold,
      score = "ate",
      lrn = lrn,
      lrnd = lrn,
      ntree = ntree,
      trim = trim,
      seed = seed
    )
  )
  b <- .clas(
    fn,
    dmlx(d$vm, d$cx, X, "irm", fold, score = "atte", pred = a$pred, trim = trim)
  )
  z <- stats::qnorm(0.975)
  data.frame(
    sample = nm,
    n = nrow(d),
    estimand = c("ATE", "ATTE"),
    est = c(a$coef, b$coef),
    se = c(a$se, b$se),
    lo = c(a$coef, b$coef) - z * c(a$se, b$se),
    hi = c(a$coef, b$coef) + z * c(a$se, b$se)
  )
}
