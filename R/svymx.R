#' Design-based estimates from a complex survey
#'
#' Means, totals, proportions, ratios and variances from a stratified,
#' clustered, weighted sample (a victimisation survey, say), with
#' standard errors by linearisation that respect the design, by domain and
#' with the differences between domains; and a description of the design.
#'
#' Each estimate \eqn{\hat\theta}{theta} is a smooth function of weighted totals
#' over the respondents \eqn{i} of a domain \eqn{D}, with \eqn{w_i} the
#' weight (1 without `w`), \eqn{y_i} the analysis variable and \eqn{x_i}
#' the denominator `den`:
#' \deqn{\hat T = \sum_{i \in D} w_i y_i, \qquad
#'   \hat\mu = \frac{\sum_{i \in D} w_i y_i}{\sum_{i \in D} w_i},
#'   \qquad \hat R = \frac{\sum_{i \in D} w_i y_i}{\sum_{i \in D} w_i
#'   x_i}}{T = sum_D w y, mu = sum_D w y / sum_D w, R = sum_D w y / sum_D w x}
#' for `"total"`, `"mean"` (and `"prop"`, the mean of a 0-1 variable) and
#' `"ratio"`. Its variance is that of the total of its influence values
#' \eqn{u_i}, 0 outside the domain and, inside it,
#' \deqn{u_i = w_i y_i, \qquad u_i = \frac{w_i (y_i - \hat\mu)}{\sum_D
#'   w_i}, \qquad u_i = \frac{w_i (y_i - \hat R x_i)}{\sum_D w_i x_i}}{u =
#'   w y, u = w (y - mu) / sum_D w, u = w (y - R x) / sum_D w x}
#' for a total, a mean and a ratio. With \eqn{U_{hj}}{U_hj} the sum of the
#' \eqn{u_i} of first-stage unit \eqn{j} of stratum \eqn{h},
#' \eqn{\bar U_h}{Ubar_h} their mean over the \eqn{n_h} first-stage units
#' sampled in the stratum, and \eqn{f_h = n_h / N_h} (\eqn{N_h} from `fpc`; 0
#' without it, first-stage units drawn with replacement),
#' \deqn{\widehat{V}(\hat\theta) = \sum_h (1 - f_h) \frac{n_h}{n_h - 1}
#'   \sum_{j = 1}^{n_h} (U_{hj} - \bar U_h)^2.}{V = sum_h (1 - f_h) n_h /
#'   (n_h - 1) sum_j (U_hj - Ubar_h)^2.}
#' A stratum with one first-stage unit (\eqn{n_h = 1}) has no estimate of
#' its variance: `lonely = "fail"` (the default) refuses it;
#' `"certainty"` gives it none, the unit taken as sampled with certainty;
#' `"adjust"` gives it \eqn{(1 - f_h) (U_{h1} - \bar U)^2}{(1 - f_h) (U_h1
#' - Ubar)^2}, \eqn{\bar U}{Ubar} the mean of the totals of all the
#' first-stage units, which is conservative. These are the
#' `survey.lonely.psu` options `"fail"`, `"certainty"` and `"adjust"` of
#' the 'survey' package, whose results they reproduce; `"average"` is not
#' offered. The degrees of freedom stay first-stage units less strata.
#' They are the same for [rscchi()].
#' These are the estimators of the 'survey' package (Lumley 2004; Wolter
#' 2007, ch. 6) with its default treatment of domains: every first-stage
#' unit stays in the variance, so the domain's own size is random, as it
#' is. `"var"` is the population variance
#' \deqn{\hat\sigma^2 = \frac{\sum_D w_i z_i}{\sum_D w_i}, \qquad z_i =
#'   (y_i - \hat\mu)^2 \frac{k}{k - 1},}{sigma2 = sum_D w z / sum_D w, z =
#'   (y - mu)^2 k / (k - 1),}
#' with \eqn{k} the number of respondents in the domain, as
#' `survey::svyvar()` gives it; its influence values are those of a mean of
#' \eqn{z_i}. The interval is \eqn{\hat\theta \pm t_{1 - \alpha / 2, d}
#' \sqrt{\widehat V}}{theta +/- t(1 - alpha/2, d) sqrt(V)} with
#' \eqn{1 - \alpha}{1 - alpha} the `level` and \eqn{d} the design's degrees of
#' freedom, first-stage units less strata; `cv` is \eqn{100
#' \sqrt{\widehat V} / |\hat\theta|}{100 sqrt(V) / |theta|}. A comparison
#' of domain \eqn{g} with the reference \eqn{r} takes the influence values
#' \eqn{u_{gi} - u_{ri}}{u_gi - u_ri} for the variance of \eqn{\hat\theta_g -
#' \hat\theta_r}{theta_g - theta_r} (the two domains share first-stage
#' units, so the covariance counts), and `stat` is the difference over its
#' standard error, with a two-sided \eqn{p} from Student's \eqn{t} on
#' \eqn{d}. A first-stage unit label is read within its stratum.
#'
#' Without `w`, `strata` and `psu` the sample is simple random: the
#' variance of a mean is \eqn{s^2 / n} with \eqn{s^2} on \eqn{n - 1}
#' (Bessel's correction, for a sample from a large population); with `fpc`
#' the population size \eqn{N}, \eqn{(1 - n / N) s^2 / n} (a sample without
#' replacement from a finite population), 0 when \eqn{n = N} (a census
#' describes its population exactly).
#'
#' `des` describes the design: units, strata, first-stage units, the sum of
#' the weights (the estimated population), the degrees of freedom, and
#' Kish's (1965) effective sample size and design effect of the weights,
#' over all \eqn{n} respondents:
#' \deqn{n_{\mathrm{eff}} = \frac{(\sum_i w_i)^2}{\sum_i w_i^2}, \qquad
#'   \mathrm{deff}_w = \frac{n \sum_i w_i^2}{(\sum_i w_i)^2}.}{effn = (sum
#'   w)^2 / sum w^2, deffw = n sum w^2 / (sum w)^2.}
#' `deffw` is the loss from unequal weights alone; the full design effect
#' of an estimate also depends on the clustering and the variable.
#'
#' The estimates describe the population the design represents, not any
#' respondent. A large `cv` marks an unstable estimate; small domains and
#' few first-stage units (small \eqn{d}) widen the interval.
#'
#' Errors: `y` with fewer than two values or not finite; `stat = "prop"`
#' with `y` other than 0 and 1; `stat = "ratio"` without `den`, or `den`
#' with another `stat`; `w` not positive; a stratum with one first-stage
#' unit under `lonely = "fail"`; `fpc` not constant within a stratum, or
#' below the first-stage
#' units sampled in it; `den` summing to 0 in a domain; `"var"` in a domain
#' of one respondent; `level` outside 0 to 1.
#'
#' A `clpre` list from [clprep()] may be given as `y`: its elements fill
#' the arguments.
#'
#' @details
#' \strong{Notation.} Respondents \eqn{i}, strata \eqn{h}, first-stage
#' units \eqn{(h, j)}, weights \eqn{w_i}, domains \eqn{D}; the other
#' symbols as above.
#'
#' \strong{Algorithm.} Closed form: the estimate, the influence values,
#' their first-stage unit totals and the stratified variance in one pass
#' per domain; no iteration.
#'
#' \strong{Assumptions.} First-stage units sampled independently within
#' strata (with replacement, or without with `fpc`); the linearisation is
#' a first-order (large-sample) approximation, and the t reference with
#' first-stage units less strata degrees of freedom is a convention, poor
#' with few first-stage units.
#'
#' @param y The analysis variable: finite numbers, one per respondent (0 or
#'   1 for `"prop"`).
#' @param w `NULL` (the default: weight 1 each) or the sampling weights:
#'   positive numbers.
#' @param stat `"mean"`, `"total"`, `"prop"`, `"ratio"` or `"var"`
#'   (default `"mean"`).
#' @param lonely What a stratum with one first-stage unit does to the
#'   variance: `"fail"` (refused), `"certainty"` or `"adjust"`
#'   (default `"fail"`).
#' @inheritParams ppmlfe
#' @inheritParams svyglr
#' @inheritParams svyrep
#' @inheritParams svystd
#' @return An object of class `svymx`, a list: `est`, one row per domain
#'   (`dom`, `est`, `se`, `lo`, `hi`, `cv` the coefficient of variation in
#'   percent, `n` the respondents, `df`); `cmp`, each domain against the
#'   reference (`dom`, `diff`, `se`, `stat`, `p`; `NULL` without `by`);
#'   `des`, one row (`n`, `strata`, `psu`, `sumw`, `df`, `effn`,
#'   `deffw`); `stat`; and `level`.
#' @references
#'   Lumley, T. (2004). Analysis of complex survey samples. *Journal of
#'   Statistical Software*, 9(8), 1-19. \doi{10.18637/jss.v009.i08}
#'
#'   Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
#'   Springer. \doi{10.1007/978-0-387-35099-8}
#'
#'   Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#'   ISBN 978-0-471-48900-9.
#' @seealso [svypci()] for the interval of a proportion from a survey,
#'   [clprep()] to collect the design arguments once.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' d <- data.frame(region = rep(c("north", "south"), each = 60),
#'                 block = rep(1:12, each = 10),
#'                 victim = rbinom(120, 1, rep(c(0.2, 0.35), each = 60)),
#'                 w = runif(120, 50, 150))
#' svymx(d$victim, d$w, d$region, d$block, stat = "prop")
#' svymx(d$victim, d$w, d$region, d$block, stat = "prop", by = d$region)$cmp
#' @export
svymx <- function(y, w = NULL, strata = NULL, psu = NULL, fpc = NULL,
                  stat = "mean", den = NULL, by = NULL, ref = NULL,
                  level = 0.95, lonely = c("fail", "certainty", "adjust")) {
  if (inherits(y, "clpre")) {
    return(.prep(svymx, y, match.call(), parent.frame()))
  }
  lonely <- .ckmarg("lonely", "svymx")
  .Call(C_clab_r_svymx, y, w, strata, psu, fpc, stat, den, by, ref, level,
        lonely)
}

#' @export
print.svymx <- function(x, ...) {
  g <- x[["des"]]
  cat("svymx: ", x[["stat"]], ", ", g[["n"]], " respondents, ",
      g[["strata"]], " strata, ", g[["psu"]], " first-stage units\n",
      sep = "")
  print(x[["est"]], row.names = FALSE)
  if (!is.null(x[["cmp"]])) print(x[["cmp"]], row.names = FALSE)
  invisible(x)
}
