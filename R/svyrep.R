#' Survey estimates and variances from replicate weights
#'
#' Means, totals, proportions, ratios and quantiles from a survey whose
#' file carries replicate weights (bootstrap, mean bootstrap, balanced
#' repeated replication, Fay's method, jackknife) in place of strata and
#' first-stage units, by domain and with the differences and ratios
#' between domains; or from strata and first-stage units, by the
#' stratified jackknife. It does not make bootstrap or balanced
#' replicates, post-stratify, or test more than two domains at once.
#'
#' @section Setting and notation:
#' A sample \eqn{s} of \eqn{n} respondents \eqn{i} is drawn from a finite
#' population \eqn{U} by a design that the file describes only through
#' its weights. \eqn{y_i} (`y`) and \eqn{x_i} (`den`) are fixed values;
#' the sample is random. \eqn{w_i} (`w`) is the full-sample weight and
#' \eqn{w_i^{(r)}}{w_i(r)}, \eqn{r = 1, \dots, R}{r = 1, ..., R}, the
#' replicate weights (the columns of `rep`): whole weights, each made by
#' the agency by redoing the weighting on a resample of the first-stage
#' units. \eqn{D} is a domain (a level of `by`; the whole population
#' without it), \eqn{s_D = s \cap D}{s_D = s and D}. The estimands are
#' the population quantities
#' \deqn{T = \sum_{i \in U \cap D} y_i, \quad \mu = \frac{T}{N_D}, \quad
#'   R = \frac{\sum_{U \cap D} y_i}{\sum_{U \cap D} x_i},}{T = sum_(U and
#'   D) y, mu = T / N_D, R = sum_(U and D) y / sum_(U and D) x,}
#' \eqn{N_D} the size of the domain, and the quantile \eqn{Q_q}, the
#' smallest \eqn{t} with \eqn{F_D(t) \ge q}{F_D(t) >= q}, \eqn{F_D} the
#' distribution function of \eqn{y} in the domain; a proportion is the
#' mean of a variable of 0 and 1.
#'
#' @section Estimator:
#' With a weight vector \eqn{v} (the full-sample weights, or one
#' replicate),
#' \deqn{\hat T(v) = \sum_{i \in s_D} v_i y_i, \quad \hat\mu(v) =
#'   \frac{\sum_{s_D} v_i y_i}{\sum_{s_D} v_i}, \quad \hat R(v) =
#'   \frac{\sum_{s_D} v_i y_i}{\sum_{s_D} v_i x_i},}{T(v) = sum_(s_D) v y,
#'   mu(v) = sum_(s_D) v y / sum_(s_D) v, R(v) = sum_(s_D) v y / sum_(s_D)
#'   v x,}
#' and \eqn{\hat Q_q(v)}{Q_q(v)} is the smallest \eqn{y_i}, \eqn{i \in
#' s_D}{i in s_D} with \eqn{v_i > 0}, such that \eqn{\hat F(y_i; v) \ge
#' q}{F(y_i; v) >= q}, where
#' \deqn{\hat F(t; v) = \frac{\sum_{i \in s_D} v_i 1(y_i \le
#'   t)}{\sum_{i \in s_D} v_i}}{F(t; v) = sum_(s_D) v 1(y <= t) /
#'   sum_(s_D) v}
#' (the inverse of the weighted distribution function, without
#' interpolation; the comparison with \eqn{q} allows a relative
#' \eqn{10^{-12}}{1e-12} so that an exact tie does not turn on rounding).
#' The estimate is \eqn{\hat\theta = \hat\theta(w)}{theta = theta(w)} and
#' the replicate estimates are \eqn{\hat\theta_r = \hat\theta(w^{(r)})}{
#' theta_r = theta(w(r))}: the same statistic, its denominator included,
#' with each replicate. For a domain the rows outside it are left out in
#' every replicate, so its size varies over the replicates, as it should;
#' an adjustment for item non-response made within each replicate weight
#' is carried into the variance in the same way.
#'
#' Without `rep`, `strata` and `psu` (either, or both) give the
#' stratified delete-one jackknife: with \eqn{n_h} first-stage units in
#' stratum \eqn{h}, replicate \eqn{(h, j)} has the weights
#' \eqn{w_i^{(hj)} = 0}{w_i(hj) = 0} for \eqn{i} in unit \eqn{j} of
#' stratum \eqn{h}, \eqn{w_i^{(hj)} = w_i\, n_h / (n_h - 1)}{w_i(hj) =
#' w_i n_h / (n_h - 1)} for \eqn{i} in another unit of stratum \eqn{h},
#' and \eqn{w_i^{(hj)} = w_i}{w_i(hj) = w_i} otherwise, with the factor
#' \eqn{s_{(hj)} = (n_h - 1) / n_h}{s_(hj) = (n_h - 1) / n_h} (Wolter
#' 2007, ch. 4). A first-stage unit label is read within its stratum.
#'
#' @section Variance and intervals:
#' With \eqn{R} replicates,
#' \deqn{\widehat V(\hat\theta) = c \sum_{r = 1}^{R} s_r (\hat\theta_r -
#'   \bar\theta)^2,}{V = c sum_r s_r (theta_r - thetabar)^2,}
#' \eqn{\bar\theta = \hat\theta}{thetabar = theta} (`ctr = "est"`) or the
#' mean of the \eqn{\hat\theta_r}{theta_r} (`ctr = "mean"`), and by
#' `type`:
#' \tabular{lll}{
#'   `type` \tab \eqn{c} \tab \eqn{s_r} \cr
#'   `"boot"` \tab \eqn{C / R} \tab 1 \cr
#'   `"brr"` \tab \eqn{1 / R} \tab 1 \cr
#'   `"fay"` \tab \eqn{1 / (R (1 - k)^2)}{1 / (R (1 - k)^2)} \tab 1 \cr
#'   `"jk1"` \tab \eqn{(R - 1) / R} \tab 1 \cr
#'   `"jkn"` \tab 1 \tab `rscales` \cr
#'   `"other"` \tab `scale` \tab `rscales` (1 without)
#' }
#' \eqn{C} is `mean`, the number of bootstrap samples averaged into each
#' replicate weight: 1 for an ordinary bootstrap (Rao and Wu 1988; Rao,
#' Wu and Yue 1992) and the number the survey's guide gives for a mean
#' bootstrap (Yeo, Mantel and Liu 1999), whose replicates vary \eqn{C}
#' times less. \eqn{k} is `fay`, Fay's coefficient (Judkins 1990); a mean
#' bootstrap of \eqn{C} samples has the factor of Fay's method at
#' \eqn{k = 1 - 1 / \sqrt{C}}{k = 1 - 1 / sqrt(C)}. A mean bootstrap read
#' as an ordinary one (`mean` left at 1) gives a standard error too small
#' by \eqn{\sqrt{C}}{sqrt(C)}: `des` reports the factors used, and `note`
#' says so whenever `type = "boot"` ran with `mean = 1`. For the jackknife
#' built here from strata and units,
#' \deqn{\widehat V = \sum_h \frac{n_h - 1}{n_h} \sum_{j = 1}^{n_h}
#'   (\hat\theta_{(hj)} - \hat\theta)^2,}{V = sum_h (n_h - 1) / n_h sum_j
#'   (theta_(hj) - theta)^2,}
#' which for a total is the linearisation variance of [svymx()] exactly.
#'
#' A replicate in which a domain has no weight (or a ratio no denominator)
#' has no \eqn{\hat\theta_r}{theta_r}: it is left out of the sum, and
#' \eqn{R} in \eqn{c} is then the number \eqn{R'} of replicates used for
#' that domain (`nrep`).
#'
#' The interval is \eqn{\hat\theta \pm t_{1 - \alpha / 2, d}
#' \sqrt{\widehat V}}{theta +/- t(1 - alpha/2, d) sqrt(V)}, \eqn{1 -
#' \alpha}{1 - alpha} the `level` and \eqn{t_{p, d}}{t(p, d)} Student's
#' quantile on \eqn{d} = `df` degrees of freedom: by default \eqn{R' -
#' 1}, or first-stage units less strata for the jackknife built here. A
#' set of jackknife or balanced replicates carries fewer degrees of
#' freedom than \eqn{R - 1} when strata are collapsed into it: give `df`
#' from the survey's guide. For a proportion `ci = "logit"` gives
#' \deqn{\operatorname{expit}\!\Big(\operatorname{logit} \hat p \pm t_{1 -
#'   \alpha / 2, d} \frac{\sqrt{\widehat V}}{\hat p (1 - \hat
#'   p)}\Big),}{expit(logit(p) +/- t(1 - alpha/2, d) sqrt(V) / (p (1 -
#'   p))),}
#' the `"logit"` interval of [svypci()], which stays inside 0 to 1 (`NA`
#' at an estimate of 0 or 1 with a positive standard error). `cv` is
#' \eqn{100 \sqrt{\widehat V} / |\hat\theta|}{100 sqrt(V) / |theta|}
#' (`NA` at an estimate of 0).
#'
#' @section Comparisons of domains:
#' For a domain \eqn{g} and the reference \eqn{a}, \eqn{\hat\delta =
#' \hat\theta_g - \hat\theta_a}{delta = theta_g - theta_a} and
#' \eqn{\hat\rho = \hat\theta_g / \hat\theta_a}{rho = theta_g / theta_a}
#' have the variance above with \eqn{\hat\theta_{gr} -
#' \hat\theta_{ar}}{theta_gr - theta_ar} and \eqn{\hat\theta_{gr} /
#' \hat\theta_{ar}}{theta_gr / theta_ar} as their replicate values (over
#' the replicates in which both exist), so the covariance of the two
#' domains counts. `stat` is \eqn{\hat\delta / \mathrm{se}(\hat\delta)}{
#' delta / se(delta)} and `p` its two-sided probability under Student's
#' \eqn{t} on \eqn{d}, for the null hypothesis \eqn{\theta_g =
#' \theta_a}{theta_g = theta_a}: an approximation.
#' The interval of the ratio is made on the log scale,
#' \eqn{\exp(\log \hat\rho \pm t_{1 - \alpha / 2, d}\,
#' \mathrm{se}(\hat\rho) / \hat\rho)}{exp(log(rho) +/- t(1 - alpha/2, d)
#' se(rho) / rho)} (`NA` unless \eqn{\hat\rho > 0}{rho > 0}).
#'
#' @section Release grade:
#' `qual` is the grade of [svyqual()] at the thresholds `cvlo`, `cvhi`,
#' `nmin` and `dmin`, from `cv` and the unweighted counts `n` and `d`:
#' for a proportion the respondents with the characteristic and those in
#' the domain; for a ratio those with a numerator and with a denominator
#' other than 0; for a mean, a total or a quantile the respondents of the
#' domain (`d` is `NA` and `dmin` is not applied). `"unacceptable"`:
#' \eqn{n <} `nmin`, \eqn{d <} `dmin`, or `cv` above `cvhi`;
#' `"marginal"`: `cv` above `cvlo`; `"acceptable"` otherwise. Agencies'
#' release rules are set on these counts (a denominator under 30, say:
#' `dmin = 30`).
#'
#' @section Algorithm and memory:
#' Closed form. The replicate estimates of every domain come from two
#' matrix products of `rep` with the \eqn{n \times G}{n by G} matrices of
#' \eqn{y_i 1(i \in D_g)}{y_i 1(i in D_g)} and \eqn{x_i 1(i \in D_g)}{x_i
#' 1(i in D_g)} (\eqn{G} domains): \eqn{O(n R G)} operations, without a
#' copy of `rep` per domain or per replicate. `rep` is held once as a
#' matrix of doubles, 8 bytes per respondent and replicate (290 MB for
#' 36,180 respondents and 1,000 replicates); a data frame, or a table
#' matched by `id`, is copied into that matrix once. `"quantile"` sorts
#' each domain once per replicate, \eqn{O(R\, n \log n)}{O(R n log n)}.
#' The jackknife built here holds one column per first-stage unit.
#'
#' The replicate weights may sit in their own table: with `id`, the
#' identifier of each respondent, `rep` is a data frame holding a column
#' of identifiers (`key`; its first column by default) and is put in the
#' order of `id`; its other rows are not used.
#'
#' @section Assumptions:
#' The variance is that of the design only if `rep` was made for it and
#' `type`, `mean`, `fay` and the scales are those of the file's guide:
#' nothing in the data can check them. Replication variances are
#' consistent for smooth functions of totals (means, ratios). A quantile
#' is not smooth: the delete-one jackknife (`"jk1"`, `"jkn"`) is not
#' consistent for it; it is computed as asked, and should not be
#' relied on. The \eqn{t} interval treats \eqn{\hat\theta}{theta} as
#' normal and \eqn{d\, \widehat V / V}{d V-hat / V} as chi-square on
#' \eqn{d}, an approximation. The estimates describe the population the
#' weights represent, not any respondent.
#'
#' @section Edge cases:
#' Replicate weights may be negative (some bootstraps make them), except
#' with `"quantile"`; `w` need not be their mean; rows of weight 0 count
#' in `n` and `d` and change nothing else. Domains are sorted by their
#' labels as text, byte by byte; a factor is read by its labels. Missing
#' values: `w`, `rep`, `strata` and `psu` must be complete; with
#' `narm = TRUE` the rows with a missing `y`, `den` or `by` are dropped
#' (in every replicate, as a domain is) and counted in `nna`; otherwise
#' they are refused. Codes that stand for no answer (-8, 98, 99, say) are
#' numbers here: set them to `NA` first.
#'
#' Errors: `y` not numeric, or with no complete row; `w` not finite
#' numbers from 0, or of another length; `rep` not a numeric matrix or
#' data frame with one row per value and two columns at least, or with a
#' replicate that is 0 throughout; neither `rep` nor `strata` or `psu`; a
#' stratum with one first-stage unit; `stat = "prop"` with `y` other than
#' 0 and 1; `"ratio"` without `den`, or `den` with another `stat`;
#' `"jkn"` without `rscales`, `"other"` without `scale`, or either with
#' another `type`; `rscales` not one number from 0 per replicate; `mean`
#' below 1; `fay` outside 0 to 1; `q` outside 0 to 1; negative weights
#' with `"quantile"`; a domain with no weight; `ref` not a domain; `df`
#' below 1; `level` outside 0 to 1; `id` missing, repeated or without a
#' row in `rep`, identifiers of `rep` missing or repeated, `key` not a
#' column of `rep` or given without `id`; the thresholds as [svyqual()]
#' refuses them.
#'
#' @section Relation to other software:
#' The 'survey' package's `svrepdesign(repweights =, weights =,
#' combined.weights = TRUE)` gives the same standard errors with: `mse =
#' TRUE` for `ctr = "est"` and `mse = FALSE` for `ctr = "mean"`; `type =
#' "BRR"` for `"brr"`; `"Fay"` with `rho` = `fay`; `"JK1"` with `scale =
#' (R - 1) / R`; `"JKn"` with `scale = 1` and `rscales`; `type =
#' "bootstrap"` with `scale = C / R` for `"boot"` (its own default for a
#' bootstrap is the centred sum over \eqn{R - 1}: here `type = "other"`,
#' `scale = 1 / (R - 1)`, `ctr = "mean"`); its `as.svrepdesign(type =
#' "JKn")` is the jackknife built here. `"quantile"` is its
#' `svyquantile(interval.type = "quantile")` with the default `qrule`.
#'
#' @param y The analysis variable: numbers, one per respondent (0 or 1
#'   for `"prop"`).
#' @param w The sampling weights: finite numbers from 0.
#' @param rep `NULL` (the default: the jackknife built from `strata` and
#'   `psu`) or the replicate weights: a numeric matrix or data
#'   frame, one row per respondent and one column per replicate, holding
#'   whole weights (not factors of `w`).
#' @param stat `"mean"`, `"total"`, `"prop"`, `"ratio"` or `"quantile"`
#'   (default `"mean"`).
#' @param den For `"ratio"`, the denominator variable.
#' @param by `NULL` (the default: one domain, the whole sample) or the
#'   domain of each respondent: labels.
#' @param ref The reference domain of the comparisons: a label or a
#'   position; the first by default.
#' @param type How `rep` was made: `"boot"` (bootstrap or mean bootstrap),
#'   `"brr"`, `"fay"`, `"jk1"`, `"jkn"` or `"other"` (default `"boot"`).
#' @param mean For `"boot"`, the number of bootstrap samples averaged into
#'   each replicate weight: one number from 1 (default 1).
#' @param fay For `"fay"`, Fay's coefficient: one number from 0, below 1
#'   (default 0).
#' @param scale For `"other"`, the factor \eqn{c}: one positive number.
#' @param rscales For `"jkn"` and `"other"`, the factor \eqn{s_r} of each
#'   replicate: numbers from 0, one per column of `rep`.
#' @param strata,psu Without `rep`: the stratum and the first-stage unit
#'   of each respondent (labels; `NULL` for one stratum, or each
#'   respondent a unit), from which the stratified jackknife is built.
#' @param id `NULL` (the default: the rows of `rep` are in the order of
#'   `y`) or the identifier of each respondent (labels, none missing or
#'   repeated), by which the rows of the data frame `rep` are matched.
#' @param key With `id`: the name of the identifier column of `rep`; its
#'   first column by default.
#' @param ctr The centre of the squares: `"est"`, the estimate, or
#'   `"mean"`, the mean of the replicate estimates (default `"est"`).
#' @param q For `"quantile"`, the share: one number strictly between 0 and
#'   1 (default 0.5).
#' @param ci The interval: `"t"`, or `"logit"` (for `"prop"` only).
#'   Default `"t"`.
#' @param df `NULL` (the default: the degrees of freedom of the design,
#'   as stated above) or the degrees of freedom: one number from 1.
#' @param level The confidence level of the intervals: one number strictly
#'   between 0 and 1 (default 0.95).
#' @param narm `TRUE` to drop the rows with a missing `y`, `den` or `by`
#'   (default `FALSE`).
#' @param cvlo,cvhi,nmin,dmin The thresholds of `qual`, as in [svyqual()]:
#'   the coefficients of variation (percent) up to which an estimate is
#'   acceptable and marginal, and the fewest unweighted observations in
#'   `n` and in `d` (defaults 16.6, 33.3, 10 and 50).
#' @return An object of class `svyrep`, a list: `est`, one row per domain
#'   (`dom`, `est`, `se`, `lo`, `hi`, `cv` the coefficient of variation in
#'   percent, `n` and `d` the unweighted counts behind the numerator and
#'   the denominator, `df`, `nrep` the replicates used, `qual` the grade
#'   of [svyqual()]); `cmp`, each domain against the reference (`dom`,
#'   `diff`, `se`, `stat`, `p`, and `ratio`, `rlo`, `rhi`; `NULL` without
#'   `by`); `des`, one row (`type`, `nrep` the replicates given or built,
#'   `ctr`, `mean`, `fay`, `scale` the factor \eqn{c} at all replicates);
#'   `stat`; `level`; `nna`, the rows dropped as missing; and `note`, text
#'   on the factor used (empty unless `type = "boot"` with `mean = 1`).
#' @references
#'   Rao, J. N. K. and Wu, C. F. J. (1988). Resampling inference with
#'   complex survey data. *Journal of the American Statistical
#'   Association*, 83(401), 231-241. \doi{10.1080/01621459.1988.10478591}
#'
#'   Rao, J. N. K., Wu, C. F. J. and Yue, K. (1992). Some recent work on
#'   resampling methods for complex surveys. *Survey Methodology*, 18(2),
#'   209-217.
#'
#'   Yeo, D., Mantel, H. and Liu, T.-P. (1999). Bootstrap variance
#'   estimation for the National Population Health Survey. *Proceedings of
#'   the Survey Research Methods Section*, American Statistical
#'   Association.
#'
#'   Judkins, D. R. (1990). Fay's method for variance estimation. *Journal
#'   of Official Statistics*, 6(3), 223-239.
#'
#'   Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
#'   Springer. \doi{10.1007/978-0-387-35099-8}
#' @seealso [svymx()] for strata and first-stage units by linearisation,
#'   [svyglr()] and [svystd()], which take the same replicate weights,
#'   [svypci()] and [svyqual()].
#' @examples
#' set.seed(1)
#' n <- 200
#' d <- data.frame(id = 1:n, use = rbinom(n, 1, 0.3), w = runif(n, 50, 150),
#'                 sex = rep(c("f", "m"), n / 2))
#' # 40 bootstrap replicates: rescaled resampling of the respondents
#' bw <- sapply(1:40, function(r) {
#'   d$w * tabulate(sample(n, n - 1, TRUE), n) * n / (n - 1)
#' })
#' svyrep(d$use, d$w, bw, stat = "prop", ci = "logit")
#' # the rates of two domains, their difference and their ratio
#' svyrep(d$use, d$w, bw, stat = "prop", by = d$sex)$cmp
#' # mean bootstrap weights (each the mean of 12 samples) need mean = 12;
#' # here in a table of their own, matched by an identifier
#' mb <- data.frame(id = rev(d$id), (bw[n:1, ] - d$w[n:1]) / sqrt(12) +
#'                    d$w[n:1])
#' svyrep(d$use, d$w, mb, stat = "prop", mean = 12, id = d$id)$est
#' # an agency's release rule: at least 30 in the denominator
#' svyrep(d$use, d$w, bw, stat = "prop", by = d$sex, dmin = 30)$est
#' # no replicates: the jackknife from strata and first-stage units
#' st <- rep(1:4, each = 50)
#' ps <- rep(1:20, each = 10)
#' svyrep(d$use, d$w, strata = st, psu = ps)$est
#' try(svyrep(d$use, d$w))
#' @export
svyrep <- function(
  y,
  w,
  rep = NULL,
  stat = c("mean", "total", "prop", "ratio", "quantile"),
  den = NULL,
  by = NULL,
  ref = NULL,
  type = c("boot", "brr", "fay", "jk1", "jkn", "other"),
  mean = 1,
  fay = 0,
  scale = NULL,
  rscales = NULL,
  strata = NULL,
  psu = NULL,
  id = NULL,
  key = NULL,
  ctr = c("est", "mean"),
  q = 0.5,
  ci = c("t", "logit"),
  df = NULL,
  level = 0.95,
  narm = FALSE,
  cvlo = 16.6,
  cvhi = 33.3,
  nmin = 10,
  dmin = 50
) {
  fn <- "svyrep"
  stat <- .ckmarg("stat", fn)
  ci <- .ckmarg("ci", fn)
  if (ci == "logit" && stat != "prop") {
    .ckstop(fn, "`ci = \"logit\"` is the interval of `stat = \"prop\"`")
  }
  level <- .xpopen(level, "level", fn)
  q <- .xpopen(q, "q", fn)
  df <- .srdf(df, fn)
  thr <- list(cvlo = cvlo, cvhi = cvhi, nmin = nmin, dmin = dmin)
  .svythr(thr, fn)
  d <- .srdat(y, w, den, by, stat, narm, fn)
  o <- .srdes(rep, d[["w"]], strata, psu, fn, type, mean, fay, scale,
              rscales, ctr, id, key)
  if (stat == "quantile" && min(o[["W"]]) < 0) {
    .ckstop(fn, "`stat = \"quantile\"` needs replicate weights from 0")
  }
  r0 <- .srref(ref, d[["lev"]], fn)
  e <- .srest(d, o, stat, q, df, fn)
  nr <- ncol(o[["W"]])
  out <- list(
    est = .svrtab(e, d, stat, ci, level, thr),
    cmp = .srcmp(e, d, o, r0, df, level),
    des = data.frame(type = o[["type"]], nrep = nr, ctr = o[["ctr"]],
                     mean = o[["mean"]], fay = o[["fay"]],
                     scale = .srfac(o, nr), stringsAsFactors = FALSE),
    stat = stat,
    level = level,
    nna = d[["nna"]],
    note = .srnote(o)
  )
  class(out) <- "svyrep"
  out
}

#' @export
print.svyrep <- function(x, ...) {
  g <- x[["des"]]
  cat("svyrep: ", x[["stat"]], ", ", g[["nrep"]], " replicates (",
      g[["type"]], if (g[["type"]] == "boot") {
        paste0(", mean = ", format(g[["mean"]]))
      }, ")", if (x[["nna"]] > 0) {
        paste0(", ", x[["nna"]], " rows dropped as missing")
      }, "\n", sep = "")
  print(x[["est"]], row.names = FALSE)
  if (!is.null(x[["cmp"]])) print(x[["cmp"]], row.names = FALSE)
  if (length(x[["note"]])) cat("note: ", x[["note"]], "\n", sep = "")
  invisible(x)
}

#' The note of a bootstrap taken as an ordinary one.
#' @noRd
.srnote <- function(o) {
  if (o[["type"]] != "boot" || o[["mean"]] != 1) {
    return(character(0))
  }
  paste("`mean = 1`: the replicates were read as an ordinary bootstrap;",
        "mean bootstrap weights, each the mean of C samples, need",
        "`mean = C`, or the standard errors are too small by sqrt(C)")
}

#' `df` of the survey functions: NULL, or one number from 1.
#' @noRd
.srdf <- function(df, fn) {
  if (is.null(df)) {
    return(NULL)
  }
  .cknum(df, "df", fn, min = 1)
}

#' Labels, one per row and none missing (NULL passes): as text.
#' @noRd
.srlab <- function(v, n, what, fn, na = FALSE) {
  if (is.null(v)) {
    return(NULL)
  }
  if (is.factor(v)) v <- as.character(v)
  if (!is.atomic(v) || length(v) != n || (!na && anyNA(v))) {
    .ckstop(fn, "`%s` must be labels, one per value of `y`%s", what,
            if (na) "" else ", with no missing values")
  }
  as.character(v)
}

#' The data of svyrep(): y, the weights and the denominator of every row
#' (0 in the rows left out), keep, the complete rows, k, the domain of
#' each row among lev (sorted as the compiled code sorts them; NA in the
#' rows left out), and the rows dropped.
#' @noRd
.srdat <- function(y, w, den, by, stat, narm, fn) {
  narm <- .ckflag(narm, "narm", fn)
  if (!is.numeric(y) || !length(y) || !is.null(dim(y))) {
    .ckstop(fn, "`y` must be a numeric vector with one value at least")
  }
  n <- length(y)
  y <- as.numeric(y)
  w <- .cknum(w, "w", fn, scalar = FALSE, min = 0)
  if (length(w) != n) .ckstop(fn, "`w` must have one weight per value of `y`")
  if ((stat == "ratio") == is.null(den)) {
    .ckstop(fn, if (is.null(den)) {
      "`stat = \"ratio\"` needs `den`"
    } else {
      "`den` is the denominator of `stat = \"ratio\"`"
    })
  }
  if (!is.null(den) && (!is.numeric(den) || length(den) != n)) {
    .ckstop(fn, "`den` must be numeric, one value per value of `y`")
  }
  g <- .srlab(by, n, "by", fn, na = TRUE)
  keep <- .srkeep(list(y = y, den = den, by = g), n, narm, fn)
  if (stat == "prop" && !all(y[keep] %in% c(0, 1))) {
    .ckstop(fn, "`stat = \"prop\"` needs `y` of 0 and 1")
  }
  if (is.null(g)) g <- rep("all", n)
  lev <- sort(unique(g[keep]), method = "radix")
  k <- match(g, lev)
  k[!keep] <- NA
  x <- if (is.null(den)) rep(1, n) else as.numeric(den)
  y[!keep] <- 0
  x[!keep] <- 0
  list(y = y, w = as.vector(w), x = x, k = k, lev = lev, keep = keep,
       nna = n - sum(keep), by = !is.null(by))
}

#' The complete rows of the columns v (finite numbers, labels not
#' missing): all of them, or the refusal of fn without narm.
#' @noRd
.srkeep <- function(v, n, narm, fn) {
  keep <- rep(TRUE, n)
  for (k in names(v)) {
    a <- v[[k]]
    if (is.null(a)) next
    bad <- if (is.numeric(a)) !is.finite(a) else is.na(a)
    if (any(bad) && !narm) {
      .ckstop(fn, "`%s` has missing or infinite values: %s", k,
              "`narm = TRUE` drops their rows")
    }
    keep <- keep & !bad
  }
  if (!any(keep)) .ckstop(fn, "no complete row is left")
  keep
}

#' The replicate design: W, the replicate weights (given, or the
#' stratified jackknife of strata and psu), the type and its factors, rs
#' the factor of each replicate, and dfd, the design's degrees of freedom
#' when the replicates were built here.
#' @noRd
.srdes <- function(rep, w, strata, psu, fn, type = NULL, mean = 1, fay = 0,
                   scale = NULL, rscales = NULL, ctr = NULL, id = NULL,
                   key = NULL) {
  tp <- c("boot", "brr", "fay", "jk1", "jkn", "other")
  type <- .ckarg(type, tp, "type", fn)
  ctr <- .ckarg(ctr, c("est", "mean"), "ctr", fn)
  mean <- .cknum(mean, "mean", fn, min = 1)
  fay <- .cknum(fay, "fay", fn, min = 0)
  if (fay >= 1) .ckstop(fn, "`fay` must be below 1")
  n <- length(w)
  if (is.null(rep)) {
    if (is.null(strata) && is.null(psu)) {
      .ckstop(fn, "give `rep`, the replicate weights, or `strata` or %s",
              "`psu`, from which the jackknife is built")
    }
    j <- .srjkn(w, strata, psu, fn)
    return(list(W = j[["W"]], type = "jkn", mean = 1, fay = 0, scale = 1,
                rs = j[["rs"]], ctr = ctr, dfd = j[["df"]]))
  }
  W <- .srrep(.srkey(rep, id, key, n, fn), n, fn)
  rs <- .srrs(type, scale, rscales, ncol(W), fn)
  list(W = W, type = type, mean = mean, fay = fay,
       scale = if (type == "other") scale else 1, rs = rs, ctr = ctr,
       dfd = NULL)
}

#' The replicate weights in the order of the identifiers id: rep as it
#' is without id, or the rows of the data frame rep matched by its
#' column key (the first by default), that column left out.
#' @noRd
.srkey <- function(rep, id, key, n, fn) {
  if (is.null(id)) {
    if (!is.null(key)) .ckstop(fn, "`key` names a column matched by `id`")
    return(rep)
  }
  if (is.factor(id)) id <- as.character(id)
  if (!is.atomic(id) || length(id) != n || anyNA(id) || anyDuplicated(id)) {
    .ckstop(fn, "`id` must be one identifier per value of `y`, %s",
            "none missing or repeated")
  }
  if (!is.data.frame(rep) || ncol(rep) < 2L) {
    .ckstop(fn, "with `id`, `rep` must be a data frame with a column %s",
            "of identifiers")
  }
  if (is.null(key)) key <- names(rep)[[1L]]
  if (!is.character(key) || length(key) != 1L || !key %in% names(rep)) {
    .ckstop(fn, "`key` must name the identifier column of `rep`")
  }
  k <- as.character(rep[[key]])
  if (anyNA(k) || anyDuplicated(k)) {
    .ckstop(fn, "the identifiers of `rep` (column %s) must not be %s", key,
            "missing or repeated")
  }
  m <- match(as.character(id), k)
  if (anyNA(m)) {
    .ckstop(fn, "%d of the identifiers `id` have no row in `rep`: %s",
            sum(is.na(m)), toString(utils::head(id[is.na(m)], 5L)))
  }
  rep[m, names(rep) != key, drop = FALSE]
}

#' The replicate weights as a matrix of doubles, checked column by
#' column (no copy of a numeric matrix without names).
#' @noRd
.srrep <- function(rep, n, fn) {
  if (is.data.frame(rep)) {
    rep <- if (all(vapply(rep, is.numeric, NA))) as.matrix(rep) else NULL
  }
  if (!is.matrix(rep) || !is.numeric(rep)) {
    .ckstop(fn, "`rep` must be a numeric matrix or data frame of %s",
            "replicate weights, one column per replicate")
  }
  if (nrow(rep) != n) {
    .ckstop(fn, "`rep` has %d rows and `w` %d weights", nrow(rep), n)
  }
  if (ncol(rep) < 2L) .ckstop(fn, "`rep` must hold two replicates or more")
  for (j in seq_len(ncol(rep))) {
    v <- rep[, j]
    if (!all(is.finite(v))) {
      .ckstop(fn, "`rep` must be finite, with no missing values")
    }
    if (!any(v != 0)) {
      .ckstop(fn, "replicate %d of `rep` is 0 throughout", j)
    }
  }
  if (!is.null(dimnames(rep))) dimnames(rep) <- NULL
  if (!is.double(rep)) storage.mode(rep) <- "double"
  rep
}

#' The factor of each of the nr replicates: rscales for "jkn" and
#' "other", 1 otherwise; scale is checked for "other".
#' @noRd
.srrs <- function(type, scale, rscales, nr, fn) {
  own <- type %in% c("jkn", "other")
  if (!own && !(is.null(scale) && is.null(rscales))) {
    .ckstop(fn, "`scale` and `rscales` belong to `type = \"other\"` %s",
            "(`rscales` to \"jkn\" too)")
  }
  if (type == "other") .cknum(scale, "scale", fn, positive = TRUE)
  if (type == "jkn" && (is.null(rscales) || !is.null(scale))) {
    .ckstop(fn, "`type = \"jkn\"` needs `rscales`, and no `scale`")
  }
  if (is.null(rscales)) {
    return(rep(1, nr))
  }
  rs <- .cknum(rscales, "rscales", fn, scalar = FALSE, min = 0)
  if (length(rs) != nr) {
    .ckstop(fn, "`rscales` must have one factor per replicate, %d", nr)
  }
  as.vector(rs)
}

#' The first-stage units of a design: pi, the unit of each row (in order
#' of appearance), h the stratum of each unit, nh the units per stratum,
#' st the stratum of each row. A unit label is read within its stratum; a
#' stratum of one unit is refused in the words of svymx() unless lonely
#' says otherwise.
#' @noRd
.srpsu <- function(n, strata, psu, fn, lonely = "fail") {
  st <- .srlab(strata, n, "strata", fn)
  if (is.null(st)) st <- rep("1", n)
  ps <- .srlab(psu, n, "psu", fn)
  if (is.null(ps)) ps <- as.character(seq_len(n))
  pk <- .clkey(st, ps)
  up <- unique(pk)
  hs <- st[match(up, pk)]
  h <- match(hs, unique(hs))
  nh <- tabulate(h)
  if (any(nh < 2L) && lonely == "fail") {
    .ckstop(fn, "a stratum has one first-stage unit: %s",
            "its variance cannot be estimated")
  }
  list(pi = match(pk, up), h = h, nh = nh, st = match(st, unique(hs)))
}

#' The stratified delete-one jackknife of the weights w: W, one column
#' per first-stage unit; rs, (n_h - 1) / n_h; df, units less strata.
#' @noRd
.srjkn <- function(w, strata, psu, fn) {
  u <- .srpsu(length(w), strata, psu, fn)
  h <- u[["h"]]
  nh <- u[["nh"]]
  # note: an n by units matrix; replicate totals from unit totals
  # would need none, if a file ever outgrows memory here
  W <- vapply(seq_along(h), function(r) {
    f <- ifelse(u[["st"]] == h[[r]], nh[[h[[r]]]] / (nh[[h[[r]]]] - 1), 1)
    f[u[["pi"]] == r] <- 0
    w * f
  }, w)
  list(W = W, rs = (nh[h] - 1) / nh[h],
       df = as.numeric(length(h) - length(nh)))
}

#' The weighted quantile q of y: the smallest value whose share of the
#' weight reaches q (rows of no weight apart); NA without weight.
#' @noRd
.srq <- function(y, w, q) {
  k <- w > 0
  if (!any(k)) {
    return(NA_real_)
  }
  i <- order(y[k])
  cw <- cumsum(w[k][i])
  tot <- cw[[length(cw)]]
  # a relative margin: an exact tie must not turn on the last bit
  y[k][i][[which(cw >= q * tot - 1e-12 * tot)[[1L]]]]
}

#' The statistic in each domain (columns) for each column of the weights
#' W (rows): two matrix products with W, which is not copied; a quantile
#' replicate by replicate. NA where it is undefined.
#' @noRd
.srth <- function(stat, d, W, q) {
  ng <- length(d[["lev"]])
  i <- which(d[["keep"]])
  if (stat == "quantile") {
    th <- vapply(seq_len(ng), function(k) {
      j <- i[d[["k"]][i] == k]
      yj <- d[["y"]][j]
      vapply(seq_len(ncol(W)), function(r) .srq(yj, W[j, r], q), 0)
    }, numeric(ncol(W)))
    return(matrix(th, ncol(W), ng))
  }
  ind <- matrix(0, length(d[["keep"]]), ng)
  ind[cbind(i, d[["k"]][i])] <- 1
  th <- crossprod(W, ind * d[["y"]])
  if (stat != "total") th <- th / crossprod(W, ind * d[["x"]])
  th[!is.finite(th)] <- NA_real_
  th
}

#' The factor c of the replicate variance at r replicates.
#' @noRd
.srfac <- function(o, r) {
  switch(
    o[["type"]],
    boot = o[["mean"]] / r,
    brr = 1 / r,
    fay = 1 / (r * (1 - o[["fay"]])^2),
    jk1 = (r - 1) / r,
    jkn = 1,
    other = o[["scale"]]
  )
}

#' The replicate variance of the estimates th0 from th, their replicate
#' values (one row per replicate, NA where undefined: such rows are left
#' out): v, the matrix, and r, the replicates used.
#' @noRd
.srvar <- function(th, th0, o) {
  ok <- rowSums(is.na(th)) == 0
  r <- sum(ok)
  k <- length(th0)
  if (r < 2L) {
    return(list(v = matrix(NA_real_, k, k), r = r))
  }
  e <- th[ok, , drop = FALSE]
  ce <- if (o[["ctr"]] == "est") th0 else colMeans(e)
  e <- (e - rep(ce, each = r)) * sqrt(o[["rs"]][ok])
  list(v = .srfac(o, r) * crossprod(e), r = r)
}

#' The reference: the position of the label or position ref among lev.
#' @noRd
.srref <- function(ref, lev, fn, what = "domain") {
  if (is.null(ref)) {
    return(1L)
  }
  ok <- is.atomic(ref) && length(ref) == 1L && !is.na(ref)
  i <- if (ok) match(as.character(ref), lev) else NA
  if (is.na(i) && ok && is.numeric(ref) && ref == round(ref) &&
        ref >= 1 && ref <= length(lev)) {
    i <- as.integer(ref)
  }
  if (is.na(i)) {
    .ckstop(fn, "`ref` must be one %s, by its label or its position", what)
  }
  i
}

#' The estimates of svyrep() by domain: th0, TH (replicates by domains),
#' se, the replicates used, the degrees of freedom and the unweighted
#' counts n and d behind the numerator and the denominator.
#' @noRd
.srest <- function(d, o, stat, q, df, fn) {
  lev <- d[["lev"]]
  th0 <- as.vector(.srth(stat, d, matrix(d[["w"]]), q))
  if (anyNA(th0)) {
    .ckstop(fn, "%s has no %s: its estimate is undefined",
            if (d[["by"]]) {
              paste("domain", lev[[which(is.na(th0))[[1L]]]])
            } else {
              "the sample"
            },
            if (stat == "ratio") "denominator" else "weight")
  }
  TH <- .srth(stat, d, o[["W"]], q)
  v <- lapply(seq_along(lev), function(k) {
    .srvar(TH[, k, drop = FALSE], th0[[k]], o)
  })
  nr <- vapply(v, function(a) a[["r"]], 0)
  cnt <- function(u) tabulate(d[["k"]][d[["keep"]] & u], length(lev))
  all <- rep(TRUE, length(d[["keep"]]))
  frac <- stat %in% c("prop", "ratio")
  list(th0 = th0, TH = TH, se = vapply(v, function(a) sqrt(a[["v"]][[1L]]), 0),
       nr = nr, n = cnt(if (frac) d[["y"]] != 0 else all),
       d = if (frac) cnt(d[["x"]] != 0) else rep(NA_integer_, length(lev)),
       df = .srdfs(df, o, nr))
}

#' The degrees of freedom: those given, the design's (a jackknife built
#' here), or the replicates used less 1 (NA below 1).
#' @noRd
.srdfs <- function(df, o, nr) {
  if (!is.null(df)) {
    return(rep(df, length(nr)))
  }
  if (!is.null(o[["dfd"]])) {
    return(rep(o[["dfd"]], length(nr)))
  }
  ifelse(nr > 1, nr - 1, NA_real_)
}

#' The table est of svyrep().
#' @noRd
.svrtab <- function(e, d, stat, ci, level, thr) {
  a <- 1 - level
  th <- e[["th0"]]
  se <- e[["se"]]
  tq <- suppressWarnings(stats::qt(1 - a / 2, e[["df"]]))
  lim <- if (ci == "logit") {
    l <- .svyint("logit", th, se, NA, tq, a)
    pt <- !is.na(se) & se == 0
    l[[1L]][pt] <- th[pt]
    l[[2L]][pt] <- th[pt]
    l
  } else {
    list(th - tq * se, th + tq * se)
  }
  cv <- .ncvcv(th, se)
  data.frame(
    dom = d[["lev"]], est = th, se = se, lo = lim[[1L]], hi = lim[[2L]],
    cv = cv, n = e[["n"]], d = e[["d"]], df = e[["df"]], nrep = e[["nr"]],
    qual = svyqual(cv, e[["n"]], if (!anyNA(e[["d"]])) e[["d"]],
                   thr[["cvlo"]], thr[["cvhi"]], thr[["nmin"]],
                   thr[["dmin"]]),
    stringsAsFactors = FALSE
  )
}

#' The table cmp of svyrep(): each domain against the reference r0, by
#' difference and by ratio.
#' @noRd
.srcmp <- function(e, d, o, r0, df, level) {
  lev <- d[["lev"]]
  if (length(lev) < 2L) {
    return(NULL)
  }
  k <- setdiff(seq_along(lev), r0)
  th <- e[["th0"]]
  TH <- e[["TH"]]
  one <- function(tr, t0) {
    tr[!is.finite(tr)] <- NA_real_
    v <- .srvar(matrix(tr), t0, o)
    c(sqrt(v[["v"]][[1L]]), .srdfs(df, o, v[["r"]]))
  }
  df0 <- th[k] - th[[r0]]
  rt <- th[k] / th[[r0]]
  rt[!is.finite(rt)] <- NA_real_
  a <- vapply(seq_along(k), function(j) {
    c(one(TH[, k[[j]]] - TH[, r0], df0[[j]]),
      one(TH[, k[[j]]] / TH[, r0], rt[[j]]))
  }, numeric(4L))
  st <- df0 / a[1L, ]
  tq <- suppressWarnings(stats::qt(0.5 + level / 2, a[4L, ]))
  h <- ifelse(is.finite(rt) & rt > 0, tq * a[3L, ] / rt, NA_real_)
  data.frame(dom = lev[k], diff = df0, se = a[1L, ], stat = st,
             p = suppressWarnings(2 * stats::pt(-abs(st), a[2L, ])),
             ratio = rt, rlo = rt * exp(-h), rhi = rt * exp(h),
             stringsAsFactors = FALSE)
}
