# Sampling designs, a state-space smoother, splines and the disparity
# between decision-makers. The command line and the other languages
# compute the same in C++ (cli/jestb.inc).

#' Stratified random sample: allocation and draw
#'
#' Plans and draws a stratified random sample from a frame: the total
#' sample size `n` is shared out among the strata, then the units of each
#' stratum are drawn without replacement from a seed, so that the same
#' seed gives the same rows in R and on the command line. The result
#' carries the columns that [svymx()] takes for its `w`, `strata` and
#' `fpc` arguments.
#'
#' With \eqn{N_h} the units of stratum \eqn{h} in the frame, \eqn{S_h}
#' the standard deviation of the variable of interest within it (a guess,
#' from an earlier survey say) and \eqn{c_h} the cost of one interview
#' there, the share of stratum \eqn{h} is proportional to \eqn{a_h}:
#' `"prop"`, \eqn{a_h = N_h} (proportional allocation); `"neyman"`,
#' \eqn{a_h = N_h S_h}, the allocation of least variance of the
#' stratified mean for a fixed \eqn{n} (Neyman 1934); `"optimal"`,
#' \eqn{a_h = N_h S_h / \sqrt{c_h}}{a_h = N_h S_h / sqrt(c_h)}, least variance
#' for a fixed cost
#' (Cochran 1977, section 5.5); `"equal"`, \eqn{a_h = 1}. The real
#' allocation \eqn{x_h = n a_h / \sum_g a_g}{x_h = n a_h / sum_g a_g} is kept
#' between
#' \eqn{\min(n_{min}, N_h)}{min(n_min, N_h)} and \eqn{N_h}: a stratum that would
#' pass its
#' population is taken whole, one that would fall below the minimum gets
#' the minimum, and the rest is shared again among the others, until none
#' is out of bounds (Lohr 2021, section 3.4). Where every remaining
#' \eqn{a_h} is 0, the rest is shared in proportion to \eqn{N_h}. The
#' whole numbers \eqn{n_h} are the integer parts of \eqn{x_h}, the units
#' left over going to the largest fractional parts (the first stratum on
#' a tie), never past \eqn{N_h}.
#'
#' The draw gives every unit of the frame a uniform from the package's
#' generator ([cunif()], splitmix64, from `seed`) and takes in each
#' stratum the \eqn{n_h} units with the smallest: a simple random sample
#' without replacement within each stratum. The design weight of a drawn
#' unit is \eqn{N_h / n_h}, its chance of selection
#' \eqn{f_h = n_h / N_h}, and `fpc` is \eqn{N_h}, so that
#' `svymx(y, draw$w, draw$stratum, fpc = draw$fpc)` applies the finite
#' population correction \eqn{1 - f_h}.
#'
#' Errors: `strata` not labels or with a missing value; `n` not a whole
#' number from 1, above the units of the frame, or below the minimum of
#' every stratum; `nmin` not a whole number from 1; `alloc` not one of
#' the four; `sd` left out for `"neyman"` or `"optimal"`; `sd` or `cost`
#' not one number per stratum (or named by stratum), `sd` negative or
#' `cost` not above 0; `seed` not a whole number from 0 to 2147483647.
#'
#' @section Setting and notation:
#' A frame of \eqn{N = \sum_h N_h}{N = sum_h N_h} units in strata
#' \eqn{h = 1, \dots, H}{h = 1, ..., H} (the sorted labels of `strata`);
#' \eqn{n} the total sample size, \eqn{n_h} the units drawn in stratum
#' \eqn{h}, \eqn{x_h} its real allocation, \eqn{a_h} its share as above
#' and \eqn{n_{min}}{n_min} the argument `nmin`. The quantities are fixed:
#' the only random element is the draw, from `seed`.
#'
#' @section Algorithm:
#' (1) The shares \eqn{a_h}. (2) Repeat: share the units not yet fixed
#' among the strata not yet fixed in proportion to \eqn{a_h}; if any
#' stratum passes \eqn{N_h}, fix all such at \eqn{N_h}; else if any falls
#' below \eqn{\min(n_{min}, N_h)}{min(n_min, N_h)}, fix all such at that
#' bound; else stop. At most \eqn{H} passes. (3) Round as above. (4) Draw.
#'
#' @section Assumptions:
#' Neyman and optimal allocation give the least variance of the
#' stratified mean of one variable when the \eqn{S_h} (and \eqn{c_h}) are
#' the true ones; with guessed values the allocation is still valid (the
#' estimates stay unbiased under the design weights) but no longer
#' optimal. Nothing is assumed of the outcome: the inference is design-based.
#'
#' @param strata The stratum of each unit of the frame: labels, one per
#'   unit (a column of the frame).
#' @param n The total sample size: one whole number from 1.
#' @param alloc `"prop"` (the default), `"neyman"`, `"optimal"` or
#'   `"equal"`.
#' @param sd `NULL`, or the standard deviation in each stratum: numbers
#'   from 0, in the order of the sorted stratum labels or named by them.
#' @param cost `NULL` (equal costs), or the cost of a unit in each
#'   stratum for `"optimal"`: positive numbers, as `sd`.
#' @param nmin The fewest units drawn in a stratum (all of them when it
#'   has fewer): one whole number from 1; 2, the default, is the least
#'   that gives a stratum a variance.
#' @inheritParams rndalc
#' @return A list: `alloc`, a data frame with a row per stratum
#'   (`stratum`, `N`, `x` the real allocation, `n`, `f` the sampling
#'   fraction and `w` the design weight); `draw`, a data frame with a row
#'   per drawn unit in frame order (`row`, its row in the frame,
#'   `stratum`, `w` and `fpc`, the stratum's population); and `seed`, the
#'   seed used.
#' @references
#'   Neyman, J. (1934). On the two different aspects of the representative
#'   method: the method of stratified sampling and the method of
#'   purposive selection. *Journal of the Royal Statistical Society*,
#'   97(4), 558-625. \doi{10.2307/2342192}
#'
#'   Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley, New
#'   York. ISBN 978-0-471-16240-7.
#'
#'   Lohr, S. L. (2021). *Sampling: Design and Analysis*, 3rd ed. Chapman
#'   and Hall/CRC. \doi{10.1201/9780429298899}
#' @seealso [svymx()] for the estimates from the sample; [clssmp()] for a
#'   sample of clusters; [rndalc()] for the allocation of a trial.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # a frame of 900 addresses in three districts
#' set.seed(3)
#' fr <- data.frame(dist = rep(c("east", "north", "west"), c(500, 300, 100)),
#'                  victim = rbinom(900, 1, rep(c(0.1, 0.2, 0.4),
#'                                              c(500, 300, 100))))
#' s <- strsmp(fr$dist, 90, seed = 11)
#' s$alloc
#' # Neyman allocation, from guessed standard deviations
#' strsmp(fr$dist, 90, "neyman", sd = c(0.3, 0.4, 0.49), seed = 11)$alloc
#' # the drawn rows into svymx()
#' d <- s$draw
#' svymx(fr$victim[d$row], d$w, d$stratum, fpc = d$fpc, stat = "prop")
#' try(strsmp(fr$dist, 2000))
#' @export
strsmp <- function(
  strata,
  n,
  alloc = c("prop", "neyman", "optimal", "equal"),
  sd = NULL,
  cost = NULL,
  nmin = 2,
  seed = NULL
) {
  fn <- "strsmp"
  alloc <- .ckmarg("alloc", fn)
  s <- .eblab(strata, "strata", fn)
  n <- .cknum(n, "n", fn, min = 1, whole = TRUE)
  nmin <- .cknum(nmin, "nmin", fn, min = 1, whole = TRUE)
  big <- tabulate(s[["code"]], length(s[["lev"]]))
  tot <- length(s[["code"]])
  if (n > tot) {
    .ckstop(fn, "`n` must be at most %d, the units of the frame", tot)
  }
  lb <- pmin(nmin, big)
  if (n < sum(lb)) {
    .ckstop(fn, "`n` must be at least %d: `nmin` in every stratum", sum(lb))
  }
  a <- .ebaw(alloc, big, sd, cost, s[["lev"]], fn)
  seed <- .xpseed(seed, fn)
  x <- .ebalc(a, big, lb, n)
  k <- .ebrnd(x, big, n)
  row <- .ebdraw(s[["code"]], k, cunif(tot, seed))
  h <- s[["code"]][row]
  list(
    alloc = data.frame(
      stratum = s[["lev"]], N = big, x = x, n = k, f = k / big, w = big / k
    ),
    draw = data.frame(
      row = row, stratum = s[["lev"]][h], w = big[h] / k[h], fpc = big[h]
    ),
    seed = seed
  )
}

#' Cluster and two-stage sample, with its design effect
#'
#' Draws a sample of clusters (blocks, schools, police divisions) from a
#' frame of units, then units within each drawn cluster, from a seed, so
#' that the same seed gives the same rows in R and on the command line;
#' and gives the design effect of the clustering for an intracluster
#' correlation. The result carries the columns that [svymx()] takes for
#' its `w`, `psu` and `fpc` arguments.
#'
#' First stage, with \eqn{G} clusters in the frame of which \eqn{g} are
#' drawn and \eqn{M_i} the size of cluster \eqn{i} (its units in the
#' frame, or the measure `msize`): `"equal"`, a simple random sample of
#' clusters without replacement, \eqn{\pi_{1i} = g / G}{pi_1i = g / G}; `"pps"`,
#' systematic sampling with probability proportional to size: the
#' clusters in the order of their sorted labels, the cumulated sizes
#' \eqn{C_i} up to the total \eqn{M}, the interval \eqn{k = M / g}, a
#' start \eqn{r = u k} from one uniform \eqn{u}, and the cluster drawn at
#' each point \eqn{r + (j - 1) k}, \eqn{j = 1, \dots, g}{j = 1, ..., g}, the one
#' with
#' \eqn{C_{i-1} \le r + (j - 1) k < C_i}{C_(i-1) <= r + (j - 1) k < C_i};
#' \eqn{\pi_{1i} = g M_i / M}{pi_1i = g M_i / M}
#' (Hansen and Hurwitz 1943; Lohr 2021, section 6.2). Second stage, in
#' each drawn cluster: all its units (a one-stage cluster sample), `m` of
#' them (all when it has fewer) or a fraction `frac`, \eqn{m_i =
#' \lceil frac\, M_i \rceil}{m_i = ceiling(frac M_i)}, drawn without
#' replacement;
#' \eqn{\pi_{2i} = m_i / M_i}{pi_2i = m_i / M_i}. The weight of a unit is
#' \eqn{1 / (\pi_{1i} \pi_{2i})}{1 / (pi_1i pi_2i)}. The uniforms come from the
#' package's
#' generator ([cunif()], splitmix64, from `seed`): the first \eqn{G} for
#' the clusters (in label order), the next for the units (in frame order).
#'
#' For [svymx()], `psu` is the cluster and, for `"equal"`, `fpc` is
#' \eqn{G}, the finite population correction of the first stage; its
#' variance from the first stage alone is the usual approximation of a
#' two-stage design (Lohr 2021, section 6.3). For `"pps"` `fpc` is `NA`:
#' leave it out, and the clusters are treated as drawn with replacement
#' (Hansen and Hurwitz 1943), a slight overstatement of the variance.
#'
#' Given an intracluster correlation \eqn{\rho}{rho} (Killip, Mahfoud and
#' Pearce 2004 explain it and give typical values), the design effect of
#' clusters of mean take \eqn{\bar m}{mbar} is
#' \deqn{deff = 1 + (\bar m - 1) \rho}{deff = 1 + (mbar - 1) rho}
#' (Kish 1965, section 5.4), the factor by which clustering raises the
#' variance of a mean over a simple random sample of the same size, and
#' the effective sample size is \eqn{n / deff}. Kish's formula is for
#' clusters of equal take; with unequal takes it is an approximation. The
#' variance of a cluster sample has \eqn{g - 1} degrees of freedom (first
#' stage units less strata, one stratum here), whatever the number of
#' units: with few clusters, say fewer than 30, intervals need Student's
#' t on those degrees of freedom, as [svymx()] and [svypci()] use, and
#' the design is weak whatever its \eqn{n}.
#'
#' Errors: `cluster` not labels or with a missing value; `nclus` not a
#' whole number from 1 or above the clusters of the frame; `m` and `frac`
#' both given, `m` not a whole number from 1, `frac` not a number above 0
#' up to 1; `size` not one of the two; `msize` given for `"equal"`, or
#' not one positive number per cluster (or named by cluster); a cluster
#' too large for `"pps"` (its size times `nclus` above the total: it must
#' be taken with certainty, as a stratum of its own); `rho` not a number
#' from 0 to 1; `seed` not a whole number from 0 to 2147483647.
#'
#' @section Setting and notation:
#' A frame of units in \eqn{G} clusters \eqn{i = 1, \dots, G}{i = 1, ...,
#' G} (the sorted labels of `cluster`) of sizes \eqn{M_i}; \eqn{g} the
#' clusters drawn (`nclus`), \eqn{m_i} the units drawn in cluster \eqn{i},
#' \eqn{\pi_{1i}}{pi_1i} and \eqn{\pi_{2i}}{pi_2i} the chances of the two
#' stages, \eqn{\bar m = \sum_i m_i / g}{mbar = sum_i m_i / g} over the
#' drawn clusters and \eqn{\rho}{rho} the intracluster correlation given.
#'
#' @section Algorithm:
#' \eqn{G + N} uniforms from `seed`. First stage: `"equal"`, the \eqn{g}
#' clusters with the smallest of the first \eqn{G} uniforms; `"pps"`, the
#' systematic points from the first uniform alone (a point rounded up to
#' the total goes to the last cluster). Second stage: in each drawn
#' cluster the \eqn{m_i} units with the smallest of the remaining
#' uniforms. Under `"pps"` a cluster may be hit by two points only when
#' its size passes the interval, which is refused.
#'
#' @section Assumptions:
#' The design effect assumes clusters of equal take and a common
#' \eqn{\rho}{rho}; the systematic `"pps"` draw has no unbiased variance
#' estimator of its own, and the with-replacement approximation used by
#' [svymx()] assumes the order of the labels carries no periodicity.
#'
#' @param cluster The cluster of each unit of the frame: labels, one per unit.
#' @param nclus The number of clusters to draw: one whole number from 1.
#' @param m `NULL`, or the units to draw in each drawn cluster: one whole
#'   number from 1.
#' @param frac `NULL`, or the fraction of each drawn cluster to draw: one
#'   number above 0 up to 1. With neither `m` nor `frac`, every unit.
#' @param size `"equal"` (the default) or `"pps"`.
#' @param msize `NULL` (the units of each cluster), or for `"pps"` the
#'   measure of size of each cluster: positive numbers, in the order of
#'   the sorted cluster labels or named by them.
#' @param rho `NULL`, or the intracluster correlation for the design
#'   effect: one number from 0 to 1.
#' @inheritParams strsmp
#' @return A list: `clus`, a data frame with a row per drawn cluster
#'   (`psu`, `M` its size, `pi1`, `m` its units drawn, `pi2`); `draw`, a
#'   data frame with a row per drawn unit in frame order (`row`, `psu`,
#'   `pi1`, `pi2`, `w` and `fpc`); `des`, one row: `clusters`, `n` the
#'   units drawn, `mbar`, `rho`, `deff`, `neff` and `df` (`rho`, `deff`
#'   and `neff` `NA` without `rho`); and `seed`, the seed used.
#' @references
#'   Hansen, M. H. and Hurwitz, W. N. (1943). On the theory of sampling
#'   from finite populations. *The Annals of Mathematical Statistics*,
#'   14(4), 333-362. \doi{10.1214/aoms/1177731356}
#'
#'   Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#'   ISBN 978-0-471-48900-9.
#'
#'   Killip, S., Mahfoud, Z. and Pearce, K. (2004). What is an
#'   intracluster correlation coefficient? Crucial concepts for primary
#'   care researchers. *Annals of Family Medicine*, 2(3), 204-208.
#'   \doi{10.1370/afm.141}
#'
#'   Lohr, S. L. (2021). *Sampling: Design and Analysis*, 3rd ed. Chapman
#'   and Hall/CRC. \doi{10.1201/9780429298899}
#' @seealso [strsmp()] for a stratified sample; [svymx()] for the
#'   estimates; [svypci()] for the interval of a proportion with few
#'   degrees of freedom.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 40 blocks of 10 to 60 households
#' set.seed(5)
#' fr <- data.frame(block = rep(sprintf("b%02d", 1:40),
#'                              sample(10:60, 40, TRUE)))
#' fr$victim <- rbinom(nrow(fr), 1, 0.15)
#' s <- clssmp(fr$block, 8, m = 5, size = "pps", rho = 0.05, seed = 2)
#' s$clus
#' s$des
#' e <- clssmp(fr$block, 10, frac = 0.2, seed = 2)
#' d <- e$draw
#' svymx(fr$victim[d$row], d$w, psu = d$psu, fpc = d$fpc, stat = "prop")
#' try(clssmp(fr$block, 8, m = 5, frac = 0.5))
#' @export
clssmp <- function(
  cluster,
  nclus,
  m = NULL,
  frac = NULL,
  size = c("equal", "pps"),
  msize = NULL,
  rho = NULL,
  seed = NULL
) {
  fn <- "clssmp"
  s <- .eblab(cluster, "cluster", fn)
  big <- tabulate(s[["code"]], length(s[["lev"]]))
  ng <- length(big)
  nclus <- .cknum(nclus, "nclus", fn, min = 1, whole = TRUE)
  if (nclus > ng) {
    .ckstop(fn, "`nclus` must be at most %d, the clusters of the frame", ng)
  }
  st <- .ebst2(m, frac, fn)
  size <- .ckmarg("size", fn)
  ms <- .ebms(size, msize, big, nclus, s[["lev"]], fn)
  if (!is.null(rho)) {
    rho <- .cknum(rho, "rho", fn, min = 0, max = 1)
  }
  seed <- .xpseed(seed, fn)
  u <- cunif(ng + length(s[["code"]]), seed)
  p <- .eb1st(size, ms, nclus, u, ng)
  sel <- p[["sel"]]
  mi <- .ebmi(st, big[sel])
  k <- integer(ng)
  k[sel] <- mi
  row <- .ebdraw(s[["code"]], k, u[-seq_len(ng)])
  h <- s[["code"]][row]
  pi1 <- numeric(ng)
  pi1[sel] <- p[["pi1"]]
  pi2 <- k / big
  list(
    clus = data.frame(psu = s[["lev"]][sel], M = big[sel], pi1 = p[["pi1"]],
                      m = mi, pi2 = mi / big[sel]),
    draw = data.frame(row = row, psu = s[["lev"]][h], pi1 = pi1[h],
                      pi2 = pi2[h], w = 1 / (pi1[h] * pi2[h]),
                      fpc = if (size == "equal") ng else NA_real_),
    des = .ebdeff(nclus, sum(mi), rho),
    seed = seed
  )
}

#' Kalman filter and smoother of a local level or local linear trend
#'
#' Follows the underlying level of a noisy series (offences per month,
#' calls for service per week) with the local level model, or its level
#' and slope with the local linear trend model (Harvey 1990, section
#' 2.3; Durbin and Koopman 2012, sections 2.1 and 3.2):
#' \deqn{y_t = \mu_t + \varepsilon_t, \quad
#'   \mu_{t+1} = \mu_t + \nu_t + \eta_t, \quad
#'   \nu_{t+1} = \nu_t + \zeta_t,}{y_t = mu_t + epsilon_t, mu_(t+1) = mu_t +
#' nu_t + eta_t, nu_(t+1) = nu_t + zeta_t,}
#' with \eqn{\varepsilon_t}{epsilon_t}, \eqn{\eta_t}{eta_t},
#' \eqn{\zeta_t}{zeta_t} independent and
#' normal of variances \eqn{\sigma^2_\varepsilon}{s2_eps},
#' \eqn{\sigma^2_\eta}{sigma^2_eta}
#' and \eqn{\sigma^2_\zeta}{sigma^2_zeta}; the local level has no slope
#' (\eqn{\nu_t = 0}{nu_t = 0}).
#' A missing observation is allowed: the filter predicts through it.
#'
#' The Kalman (1960) filter gives, for each \eqn{t}, the one-step
#' forecast \eqn{a_t} of the state (level \eqn{a_{t,1}}, slope
#' \eqn{a_{t,2}}) from the observations before it and its variance
#' \eqn{P_t}, the innovation \eqn{v_t = y_t - a_{t,1}} with
#' variance \eqn{F_t = P_{t,11} + \sigma^2_\varepsilon}{F_t = P_(t,11) +
#' sigma^2_epsilon}, and the filtered
#' state (from the observations up to \eqn{t}). The smoothed state, from
#' the whole series, is that of the fixed-interval smoother of Rauch,
#' Tung and Striebel (1965), computed by the backward recursion of Durbin
#' and Koopman (2012, section 4.4), which needs no inverse of a state variance.
#'
#' The start, `init`. `"exact"`, the default, is the exact diffuse
#' initialisation (Durbin and Koopman 2012, chapter 5; Koopman 1997): the
#' first state has mean 0 and variance \eqn{\kappa I}{kappa I} with \eqn{\kappa
#' \to
#' \infty}{kappa -> Inf}, nothing known of the first level and slope. The
#' variances are
#' then \eqn{P_t = \kappa P_{\infty,t} + P_{*,t}}{P_t = kappa P_(Inf,t) +
#' P_(.,t)} and \eqn{F_t = \kappa
#' F_{\infty,t} + F_{*,t}}{F_t = kappa F_(Inf,t) + F_(.,t)}, \eqn{F_{\infty,t} =
#' P_{\infty,t,11}}{F_(Inf,t) = P_(Inf,t,11)}, and the
#' filter of section 5.2 follows both parts until \eqn{P_\infty}{P_(Inf)} of the
#' filtered state is 0: after the first value that is not missing for the
#' level, after the second for the trend (\eqn{d = 1} or 2 values), later
#' when the first values are missing. The diffuse times are those up to
#' that value: there \eqn{F_{\infty,t} > 0}{F_(Inf,t) > 0}. After them the
#' filter is the
#' usual one, and every filtered state is the exact mean and variance of
#' the state given the values up to \eqn{t} under a flat prior on the
#' first state (de Jong 1991; for the level, the generalised least squares
#' fit of the level at \eqn{t}): at the first value the filtered level is that
#' value, with variance \eqn{\sigma^2_\varepsilon}{s2_eps}. The smoother runs on
#' the same filter (section 5.3), so its last state is the last filtered one.
#'
#' Under `"exact"` some columns of `states` are `NA`, where the quantity
#' has no finite variance: `pred`, `predse` and `resid` at the diffuse
#' times (the variance of the prediction of \eqn{y_t} grows as
#' \eqn{\kappa F_{\infty,t}}{kappa F_(Inf,t)}); `filt` and `fse` at the times
#' before the
#' first value and, for the trend, at the missing times between the
#' first and the second value (the level there moves with the unknown
#' slope); `slope` and `slse` at every time before the second value.
#' With the first two values observed: `pred` is `NA` at \eqn{t = 1}
#' (level) or \eqn{t = 1, 2} (trend), and `slope` at \eqn{t = 1}.
#'
#' Its log-likelihood is the diffuse log-likelihood of Durbin and Koopman
#' (2012, section 7.2.2), over the \eqn{m} values that are not missing,
#' \deqn{\log L_d = -\frac{m}{2} \log 2\pi - \frac12 \sum_{t \in D}
#'   \log F_{\infty,t} - \frac12 \sum_{t \notin D} \left(\log F_t +
#'   \frac{v_t^2}{F_t}\right),}{log Ld = -m/2 log(2 pi) - 1/2 sum[t in D]
#'   log Finf[t] - 1/2 sum[t not in D] (log F[t] + v[t]^2 / F[t]),}
#' \eqn{D} the \eqn{d} values of the diffuse times (where
#' \eqn{F_{\infty,t} > 0}{F_(Inf,t) > 0}); the constant counts all \eqn{m}. It
#' is the
#' limit of \eqn{\log L_\kappa + \frac{d}{2} \log \kappa}{log L_kappa + (d / 2)
#' log kappa}, with
#' \eqn{L_\kappa}{L_kappa} the likelihood of the start of variance \eqn{\kappa
#' I}{kappa I},
#' and for the level it is the restricted likelihood of the \eqn{m - 1}
#' differences of successive values less \eqn{\frac12 \log 2\pi}{(1 / 2) log
#' 2pi}.
#'
#' `"approx"` starts the filter from the first value that is not missing,
#' with slope 0 and a variance of \eqn{10^6} times the variance of the
#' series (\eqn{10^6} when it is 0) on each state, with covariance 0: a
#' large finite start, of the kind [stats::StructTS()] uses (it starts
#' from the first value, or the mean when that is missing, and puts
#' \eqn{10^4} times the variance of the series in every element of the
#' first state's variance, the covariances included). No column is `NA`
#' but `resid` at missing times. Its
#' log-likelihood is \eqn{-\frac12 \sum_t (\log 2\pi + \log F_t + v_t^2 /
#' F_t)}{-(1 / 2) sum_t (log 2pi + log F_t + v_t^2 / F_t)} over the values after
#' the first \eqn{d}, the approximate diffuse
#' likelihood (Harvey 1990, section 3.4). Its filtered states differ from
#' the exact ones by about the variances over the start variance. The
#' smoother takes the exact diffuse start under both: from the large
#' finite variance the smoothed variances at the first times would be the
#' small difference of two large numbers, wrong in their leading digits.
#'
#' Without `var` the variances are estimated by maximising that
#' log-likelihood, with \eqn{\sigma^2_\varepsilon}{s2_eps} concentrated out: for
#' ratios \eqn{q_\eta = \sigma^2_\eta / \sigma^2_\varepsilon}{q_eta =
#' sigma^2_eta / sigma^2_epsilon} (and
#' \eqn{q_\zeta}{q_zeta}) the filter is run with \eqn{\sigma^2_\varepsilon =
#' 1}{sigma^2_epsilon = 1},
#' and \eqn{\hat\sigma^2_\varepsilon = \sum v_t^2 / F_t}{s2_eps = sum v_t^2 /
#' F_t} over the \eqn{m - d} values after the first \eqn{d}, divided by \eqn{m -
#' d} (Harvey 1990, section 3.4; \eqn{F_{\infty,t}}{F_(Inf,t)} does not depend
#' on the
#' variances). The search is over \eqn{\log_{10}}{log_10} of the ratios from
#' -6 to 3: a grid by 0.5, then a compass search from its best point
#' (each ratio moved up and down by a step, halved when no move helps,
#' from 0.25 down to \eqn{10^{-7}}), the same steps in R and on the
#' command line. A ratio at -6 is a level (or slope) that does not move;
#' at 3, one that follows the data. The AIC is \eqn{-2 \log L + 2k}{-2 log L +
#' 2k}, of
#' the log-likelihood of `init`, with \eqn{k} the variances (2 or 3) and,
#' under `"exact"`, the \eqn{d} diffuse elements of the start, which
#' Durbin and Koopman (2012, section 7.4) count with the parameters.
#'
#' The forecasts carry on the last predicted state \eqn{a_{n+1}},
#' \eqn{P_{n+1}} of the filter of `init` (under `"exact"` the exact mean
#' and variance of the state given the series): \eqn{h} steps ahead
#' the forecast is \eqn{a_{n+1,1} + (h - 1) a_{n+1,2}}, with variance
#' \eqn{P_{n+h,11} + \sigma^2_\varepsilon}{P_(n+h,11) + sigma^2_epsilon}, where
#' \deqn{P_{n+j+1} = T P_{n+j} T' + \mathrm{diag}(\sigma^2_\eta,
#'   \sigma^2_\zeta), \quad T = \begin{pmatrix} 1 & 1 \\ 0 & 1
#'   \end{pmatrix}}{P[n+j+1] = T P[n+j] T' + diag(s2_eta, s2_zeta),
#'   T = [1, 1; 0, 1]}
#' (the slope and \eqn{\sigma^2_\zeta}{sigma^2_zeta} 0 for the local level), and
#' the
#' interval is normal at `level`.
#'
#' When to use which: [arimfc()] fits an ARIMA(1,1,1) model and
#' forecasts, with no smoothed level and no gaps; [trndrr()] tests a
#' trend in counts and gives its rate ratio; this function gives the
#' level (and slope) at every time, smoothed with the whole series, with
#' gaps allowed. The model is for a series on a continuous scale: for
#' small counts take their square roots or logs first.
#'
#' Errors: `y` not numeric, with an infinite value, shorter than 3, or
#' with fewer than 3 (level) or 4 (trend) values that are not missing;
#' with its largest absolute value outside \eqn{[10^{-60}, 10^{60}]}{[1e-60,
#' 1e60]} (other than all 0), where the squares of the series and the
#' variances would under- or overflow: the model is equivariant in scale
#' (\eqn{c y} has variances \eqn{c^2 \sigma^2}{c^2 sigma^2} and states
#' \eqn{c a_t}{c a_t}), so rescale the series and scale the results back;
#' with all its values equal when `var` is estimated (the likelihood
#' then grows without bound as \eqn{\sigma^2_\varepsilon}{s2_eps} goes to 0),
#' or for the trend with its values on a straight line (each innovation
#' after the first two values is 0); `model` or `init` not one of the
#' two; `var` not 2 (level) or 3 (trend) numbers from 0 with the first
#' above 0; `h` not a whole number from 0 to 100000; `level` outside
#' (0, 1).
#'
#' @section Setting and notation:
#' Times \eqn{t = 1, \dots, n}{t = 1, ..., n}; \eqn{y_t} the series
#' (\eqn{m} of its values not missing); the state
#' \eqn{\alpha_t = (\mu_t, \nu_t)'}{alpha_t = (mu_t, nu_t)'} (level and
#' slope; the level alone for `"level"`); \eqn{a_t}, \eqn{P_t} its
#' one-step prediction and variance, \eqn{v_t}, \eqn{F_t} the innovation
#' and its variance, \eqn{d} the diffuse values and \eqn{h} the forecast
#' horizon. The disturbance variances are fixed parameters, given or
#' estimated; the states are random.
#'
#' @section Algorithm:
#' The filter, the smoother and the forecasts are exact recursions, one
#' pass each over the series (\eqn{O(n)}). Only the variances are found
#' by search: the grid and compass search above, a fixed number of
#' likelihood evaluations, with no convergence test beyond the last step
#' \eqn{10^{-7}} in \eqn{\log_{10}}{log_10} of the ratios.
#'
#' @section Assumptions:
#' Gaussian, mutually independent disturbances with constant variances
#' and a series missing at random. Without normality the filter is still
#' the best linear predictor and the likelihood a quasi-likelihood; the
#' intervals then hold only approximately. A ratio estimated at a bound of
#' the search (\eqn{10^{-6}}{1e-6} or \eqn{10^3}{1e3}) is a boundary
#' estimate.
#'
#' @param y The series, in time order: numbers, `NA` for a missing one.
#' @param model `"level"` (the default) or `"trend"`.
#' @param var `NULL` (estimated), or the variances: for `"level"`
#'   \eqn{\sigma^2_\varepsilon}{s2_eps} and \eqn{\sigma^2_\eta}{sigma^2_eta},
#' for `"trend"`
#'   also \eqn{\sigma^2_\zeta}{sigma^2_zeta}.
#' @param h The periods to forecast: one whole number from 0. Default `12`.
#' @param level The confidence level of the forecast intervals. Default `0.95`.
#' @param init The start of the filter: `"exact"` (the default), the
#'   exact diffuse start, or `"approx"`, a start variance of \eqn{10^6}
#'   times the variance of the series.
#' @return A list: `states`, a data frame with a row per time (`t`, `y`,
#'   `pred` the one-step forecast of `y` and `predse` its standard error,
#'   `resid` the standardised innovation \eqn{v_t / \sqrt{F_t}}{v_t / sqrt(F_t)}
#' (`NA`
#'   where `y` is missing; under `"exact"` these and the filtered
#'   columns are also `NA` where the start leaves them undefined, as
#'   above), `filt` and `fse` the filtered level and its
#'   standard error, `smo` and `sse` the smoothed level and its standard
#'   error, and for `"trend"` `slope`, `slse`, `sslope` and `ssse`, the
#'   filtered and smoothed slope); `fc`, a data frame of the forecasts
#'   (`h`, `fc`, `se`, `lo`, `hi`); `par`, the variances (`eps`, `eta`
#'   and for `"trend"` `zeta`); `loglik`; `aic`, \eqn{-2 \log L + 2k}{-2 log L +
#' 2k}
#'   with \eqn{k} the variances and under `"exact"` the \eqn{d} diffuse
#'   elements; `ml`, `TRUE` when they were estimated;
#'   and `model`.
#' @references
#'   Kalman, R. E. (1960). A new approach to linear filtering and
#'   prediction problems. *Journal of Basic Engineering*, 82(1), 35-45.
#'   \doi{10.1115/1.3662552}
#'
#'   Rauch, H. E., Tung, F. and Striebel, C. T. (1965). Maximum likelihood
#'   estimates of linear dynamic systems. *AIAA Journal*, 3(8),
#'   1445-1450. \doi{10.2514/3.3166}
#'
#'   Durbin, J. and Koopman, S. J. (2012). *Time Series Analysis by State
#'   Space Methods*, 2nd ed. Oxford University Press.
#'   \doi{10.1093/acprof:oso/9780199641178.001.0001}
#'
#'   Koopman, S. J. (1997). Exact initial Kalman filtering and smoothing
#'   for nonstationary time series models. *Journal of the American
#'   Statistical Association*, 92(440), 1630-1638.
#'   \doi{10.1080/01621459.1997.10473685}
#'
#'   Harvey, A. C. (1990). *Forecasting, Structural Time Series Models and
#'   the Kalman Filter*. Cambridge University Press.
#'   \doi{10.1017/CBO9781107049994}
#'
#'   de Jong, P. (1991). The diffuse Kalman filter. *The Annals of
#'   Statistics*, 19(2), 1073-1083. \doi{10.1214/aos/1176348139}
#' @seealso [arimfc()] for an ARIMA forecast; [trndrr()] for a test of
#'   trend; [stats::StructTS()] for the same models in base R.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # monthly burglaries, with two months missing
#' y <- c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80)
#' k <- kalfl(y, h = 3)
#' k$par
#' head(k$states)
#' k$fc
#' kalfl(y, "trend", var = c(9, 1, 0.1), h = 3)$fc
#' # a large finite start variance instead of the exact diffuse one
#' kalfl(y, h = 3, init = "approx")$par
#' try(kalfl(y, var = c(0, 1)))
#' @export
kalfl <- function(
  y,
  model = c("level", "trend"),
  var = NULL,
  h = 12,
  level = 0.95,
  init = c("exact", "approx")
) {
  fn <- "kalfl"
  model <- .ckmarg("model", fn)
  init <- .ckmarg("init", fn)
  tr <- model == "trend"
  y <- .eby(y, tr, fn)
  v <- .ebvar(var, tr, fn)
  h <- .cknum(h, "h", fn, min = 0, max = 1e5, whole = TRUE)
  .eblev(level, fn)
  ok <- y[!is.na(y)]
  s2 <- sum((ok - sum(ok) / length(ok))^2) / (length(ok) - 1)
  # NULL: the exact diffuse start
  p0 <- if (init == "approx") 1e6 * (if (s2 > 0) s2 else 1)
  ml <- is.null(v)
  # all innovations 0: the likelihood grows without bound as eps goes to 0
  if (ml && all(ok == ok[[1L]])) {
    .ckstop(fn, "`y` must not be constant when `var` is estimated")
  }
  if (ml && tr && .ebline(y)) {
    .ckstop(fn, paste("`y` must not lie on a straight line when `var` is",
                      "estimated for the trend model"))
  }
  if (ml) {
    v <- .ebml(y, tr, ok[[1L]], p0)
  }
  f <- .ebkf(y, v, ok[[1L]], p0, tr)
  sm <- .ebkfs(y, v, tr)
  z <- stats::qnorm(1 - (1 - level) / 2)
  nm <- if (tr) c("eps", "eta", "zeta") else c("eps", "eta")
  list(
    states = .ebout(y, f, sm, tr),
    fc = .ebfc(f, v, h, z),
    par = stats::setNames(v[seq_along(nm)], nm),
    loglik = f[["ll"]],
    aic = -2 * f[["ll"]] + 2 * (length(nm) + f[["w"]]),
    ml = ml,
    model = model
  )
}

#' Spline regression: natural cubic, penalised B- or smoothing spline
#'
#' Fits a smooth curve of `y` on one `x` (offences on age, say, or a
#' risk on a score) by least squares, with pointwise standard errors and
#' intervals, and predicts it at new values.
#'
#' `"ns"`: the natural (restricted) cubic spline with `k` knots
#' \eqn{t_1 < \dots < t_k}{t_1 < ... < t_k} at the quantiles of `x` that Harrell
#' (2015,
#' section 2.4.6, table 2.3) recommends, linear beyond the outer knots.
#' Its basis is \eqn{1}, \eqn{x} and, for \eqn{j = 1, \dots, k - 2}{j = 1, ...,
#' k - 2},
#' \deqn{\frac{(x - t_j)_+^3 - (x - t_{k-1})_+^3
#'   \frac{t_k - t_j}{t_k - t_{k-1}} + (x - t_k)_+^3
#'   \frac{t_{k-1} - t_j}{t_k - t_{k-1}}}{(t_k - t_1)^2},}{(((x - t_j)_(+)^3 -
#' (x - t_(k-1))_(+)^3 ((t_k - t_j) / (t_k - t_(k-1))) + (x - t_k)_(+)^3
#' ((t_(k-1) - t_j) / (t_k - t_(k-1)))) / ((t_k - t_1)^2)),}
#' the truncated-power form (the basis of [jntx()]); it spans the same
#' curves as `splines::ns()` with those knots, so the fitted values are
#' those of `lm(y ~ ns(x, knots = t[2:(k - 1)], Boundary.knots =
#' t[c(1, k)]))`. The effective degrees of freedom are \eqn{k}.
#'
#' `"ps"`: the P-spline of Eilers and Marx (1996): a cubic B-spline basis
#' \eqn{B} (de Boor 2001) on `nseg` equal segments of the range of `x`
#' (`nseg + 3` functions), with a penalty on the second differences of
#' adjacent coefficients, \eqn{\hat\beta = (B'B + \lambda D'D)^{-1} B'y}{beta =
#' (B'B + lambda D'D)^-1 B'y}. The effective degrees of freedom are the trace of
#' the hat matrix \eqn{H = B (B'B + \lambda D'D)^{-1} B'}{H = B (B'B + lambda
#' D'D)^(-1) B'}. Without `lambda` it
#' is chosen on the grid \eqn{\lambda = 10^{-4}, 10^{-3.75}, \dots,
#' 10^{8}}{lambda = 10^(-4), 10^(-3.75), ..., 10^8} by
#' generalised cross-validation, \eqn{GCV = n\,RSS / (n - tr H)^2}
#' (Craven and Wahba 1978), the first smallest on a tie. As
#' \eqn{\lambda}{lambda}
#' grows the fit goes to a straight line.
#'
#' With \eqn{\hat\sigma^2 = RSS / (n - tr H)}{sigma^2 = RSS / (n - tr H)}, the
#' standard error of the fit at \eqn{x} with basis row \eqn{b} is
#' \eqn{\hat\sigma \sqrt{b' (B'B + \lambda D'D)^{-1} b}}{sigma sqrt(b' (B'B +
#' lambda D'D)^-1 b)}: the usual one for `"ns"` (\eqn{\lambda = 0}{lambda = 0})
#' and the
#' Bayesian one of a penalised fit for `"ps"`, whose intervals hold their level
#' on average over `x` (Nychka 1988; Wood 2017, section 6.10). The intervals use
#' Student's t on \eqn{n - tr H} degrees of freedom. A P-spline is not defined
#' outside the range of `x`; a natural spline goes on as a straight line.
#'
#' `"ss"`: the exact cubic smoothing spline (Berk 2016, ch. 2; Reinsch
#' 1967; Green and Silverman 1994, chs. 2-3), the minimiser over all twice
#' differentiable \eqn{f} of
#' \deqn{\sum_i (y_i - f(x_i))^2 + \lambda \int f''(t)^2 \, dt,}{sum_i
#'   (y_i - f(x_i))^2 + lambda int f''(t)^2 dt,}
#' a natural cubic spline with a knot at each of the \eqn{m} distinct
#' values \eqn{u_1 < \dots < u_m}{u_1 < ... < u_m} of `x`. With
#' \eqn{W = \mathrm{diag}(n_j)}{W = diag(n_j)} (the rows at each knot),
#' \eqn{\bar y}{ybar} their means, \eqn{h_j = u_{j+1} - u_j} and the band
#' matrices \eqn{Q} (\eqn{m \times (m-2)}{m x (m-2)}) and \eqn{R} of
#' Green and Silverman (1994, sec. 2.1.2), the values \eqn{f = (f(u_j))}
#' and second derivatives \eqn{\gamma}{gamma} solve
#' \deqn{(R + \lambda Q' W^{-1} Q) \gamma = Q' \bar y, \quad f = \bar y -
#'   \lambda W^{-1} Q \gamma,}{(R + lambda Q' W^-1 Q) gamma = Q' ybar, f =
#'   ybar - lambda W^-1 Q gamma,}
#' that is \eqn{f = (W + \lambda K)^{-1} W \bar y}{f = (W + lambda K)^-1 W
#' ybar} with \eqn{K = Q R^{-1} Q'}{K = Q R^-1 Q'}. The pentadiagonal
#' system is solved by \eqn{LDL'} in \eqn{O(m)}; the degrees of freedom
#' \eqn{tr H = \sum_j [(W + \lambda K)^{-1}]_{jj} n_j}{tr H = sum_j [(W +
#' lambda K)^-1]_jj n_j} come from the band of the inverse by the
#' recursion of Hutchinson and de Hoog (1985), also \eqn{O(m)}. `lambda`
#' given: that \eqn{\lambda}{lambda}; `df` given: the \eqn{\lambda}{lambda}
#' with \eqn{tr H = df}{tr H = df} (bisection on \eqn{\log
#' \lambda}{log lambda}, \eqn{tr H} falls from \eqn{m} to 2); neither:
#' GCV, \eqn{n\,RSS/(n - tr H)^2}{n RSS / (n - tr H)^2}, on the grid
#' \eqn{\lambda = \lambda_0 10^{t}}{lambda = lambda0 10^t},
#' \eqn{t = -6, -5.75, \dots, 6}{t = -6, -5.75, ..., 6}, \eqn{\lambda_0 =
#' \bar n \bar h^3}{lambda0 = mean(n_j) mean(h)^3}, refined by
#' golden-section search on \eqn{t} between the neighbours of the grid
#' minimum (to \eqn{10^{-6}}). Standard errors at the data are the
#' Bayesian ones, \eqn{\hat\sigma \sqrt{[(W + \lambda K)^{-1}]_{jj}}}{sigma
#' sqrt([(W + lambda K)^-1]_jj)} (Wahba 1983; Nychka 1988), with
#' \eqn{\hat\sigma^2 = RSS/(n - tr H)}{sigma^2 = RSS/(n - tr H)}; at
#' `newx` the spline is evaluated (straight beyond the ends) without a
#' standard error (`se`, `lo`, `hi` are `NA`). `coef` holds \eqn{f} at
#' the knots. With `lambda = 0` the spline interpolates the means.
#' `smooth.spline(x, y, all.knots = TRUE, df = )` fits the same spline
#' (its \eqn{\lambda}{lambda} is on another scale).
#'
#' Errors: `y` or `x` not finite numbers of one length; too few points
#' for the basis (`n` must be above its functions, `k` or `nseg + 3`);
#' `x` with too few distinct values for its knots; `type` not one of the
#' two; `k` not a whole number from 3 to 7; `nseg` not a whole number
#' from 1 to 100; `lambda` not a number from 0; `newx` not finite
#' numbers, or outside the range of `x` for `"ps"`; `level` outside (0, 1).
#'
#' @section Setting and notation:
#' Points \eqn{i = 1, \dots, n}{i = 1, ..., n} with response \eqn{y_i}
#' and predictor \eqn{x_i}; \eqn{B} the \eqn{n} by \eqn{q} basis matrix
#' (\eqn{q = k} for `"ns"`, `nseg + 3` for `"ps"`), \eqn{D} the second
#' difference matrix (\eqn{q - 2} by \eqn{q}), \eqn{\lambda}{lambda} the
#' penalty, \eqn{H} the hat matrix, \eqn{RSS = \lVert y - H y \rVert^2}{RSS
#' = |y - H y|^2} and \eqn{\hat\sigma}{sigma} the residual scale.
#'
#' @section Algorithm:
#' A closed form: the normal equations solved by a Cholesky factor of
#' \eqn{B'B + \lambda D'D}{B'B + lambda D'D}, once for `"ns"` or a given
#' \eqn{\lambda}{lambda}, once per point of the 49-point grid for GCV.
#' The B-spline knots are \eqn{x_{min} + j\,\Delta}{x_min + j dx},
#' \eqn{j = -3, \dots, nseg + 3}{j = -3, ..., nseg + 3}, with
#' \eqn{\Delta = (x_{max} - x_{min}) / nseg}{dx = (x_max - x_min) / nseg}.
#'
#' @section Assumptions:
#' Independent errors of constant variance about a smooth mean; the
#' intervals assume normal errors. The `"ps"` intervals are Bayesian
#' (they include the smoothing bias on average), not exact frequentist
#' pointwise intervals; \eqn{\lambda}{lambda} chosen by GCV is treated as
#' known.
#'
#' @param y The response: finite numbers.
#' @param x The predictor: finite numbers, one per value of `y`.
#' @param type `"ns"` (the default), `"ps"` or `"ss"` (the exact
#'   smoothing spline).
#' @param k The knots of `"ns"`: 3 to 7, 5 by default.
#' @param nseg The segments of the B-spline basis of `"ps"`. Default `20`.
#' @param lambda `NULL` (chosen by GCV), or the smoothing parameter of
#'   `"ps"` or `"ss"`: one number from 0.
#' @param newx `NULL`, or values of `x` at which to predict.
#' @param df `NULL`, or for `"ss"` the degrees of freedom to fit, above 2
#'   and at most the distinct values of `x` (instead of `lambda`).
#' @inheritParams ppmlfe
#' @return A list: `fit`, a data frame with a row per point (`x`, `y`,
#'   `fit`, `se`, `lo`, `hi`); `pred`, the same for `newx` without `y`
#'   (`NULL` without `newx`); `coef`, the coefficients of the basis;
#'   `edf`; `sigma`, \eqn{\hat\sigma}{sigma}; `lambda` (`NA` for `"ns"`); `gcv`,
#'   for `"ps"` without `lambda` a data frame of the grid (`lambda`,
#'   `edf`, `gcv`), else `NULL`; `knots`, the knots of `"ns"` or the
#'   segment ends of `"ps"`; and `type`.
#' @references
#'   de Boor, C. (2001). *A Practical Guide to Splines*, revised ed.
#'   Springer, New York. ISBN 978-0-387-95366-3.
#'
#'   Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
#'   B-splines and penalties. *Statistical Science*, 11(2), 89-121.
#'   \doi{10.1214/ss/1038425655}
#'
#'   Harrell, F. E. (2015). *Regression Modeling Strategies*, 2nd ed.
#'   Springer. \doi{10.1007/978-3-319-19425-7}
#'
#'   Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
#'   functions. *Numerische Mathematik*, 31(4), 377-403.
#'   \doi{10.1007/BF01404567}
#'
#'   Nychka, D. (1988). Bayesian confidence intervals for smoothing
#'   splines. *Journal of the American Statistical Association*, 83(404),
#'   1134-1143. \doi{10.1080/01621459.1988.10478711}
#'
#'   Wood, S. N. (2017). *Generalized Additive Models: An Introduction
#'   with R*, 2nd ed. Chapman and Hall/CRC. \doi{10.1201/9781315370279}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Reinsch, C. H. (1967). Smoothing by spline functions. *Numerische
#'   Mathematik*, 10(3), 177-183. \doi{10.1007/BF02162161}
#'
#'   Green, P. J. and Silverman, B. W. (1994). *Nonparametric Regression
#'   and Generalized Linear Models*. Chapman and Hall, London.
#'   \doi{10.1007/978-1-4899-4473-3}
#'
#'   Hutchinson, M. F. and de Hoog, F. R. (1985). Smoothing noisy data with
#'   spline functions. *Numerische Mathematik*, 47(1), 99-106.
#'   \doi{10.1007/BF01389878}
#'
#'   Wahba, G. (1983). Bayesian "confidence intervals" for the
#'   cross-validated smoothing spline. *Journal of the Royal Statistical
#'   Society, Series B*, 45(1), 133-150.
#'   \doi{10.1111/j.2517-6161.1983.tb01239.x}
#' @seealso [jntx()] for the tensor product of two restricted cubic
#'   splines in a count model.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # arrests by age: the age-crime curve
#' set.seed(4)
#' age <- runif(300, 12, 60)
#' y <- 40 * dgamma(age - 10, 3, 0.3) + rnorm(300, 0, 0.3)
#' s <- splfit(y, age, newx = c(15, 20, 30, 50))
#' s$pred
#' p <- splfit(y, age, "ps")
#' c(edf = p$edf, lambda = p$lambda)
#' try(splfit(y, age, "ps", newx = 70))
#' q <- splfit(y, age, "ss", newx = c(15, 70))
#' c(edf = q$edf, lambda = q$lambda)
#' @export
splfit <- function(
  y,
  x,
  type = c("ns", "ps", "ss"),
  k = 5,
  nseg = 20,
  lambda = NULL,
  newx = NULL,
  level = 0.95,
  df = NULL
) {
  fn <- "splfit"
  y <- .cknum(y, "y", fn, scalar = FALSE)
  x <- .cknum(x, "x", fn, scalar = FALSE)
  if (length(x) != length(y)) {
    .ckstop(fn, "`y` and `x` must have one length")
  }
  type <- .ckmarg("type", fn)
  if (type == "ss") {
    if (!is.null(lambda)) lambda <- .cknum(lambda, "lambda", fn, min = 0)
    if (!is.null(newx)) newx <- .cknum(newx, "newx", fn, scalar = FALSE)
    .eblev(level, fn)
    return(.splss(y, x, lambda, df, newx, level, fn))
  }
  .splpn(y, x, type, k, nseg, lambda, newx, level, fn)
}

#' Disparity between decision-makers assigned cases as if at random
#'
#' How much judges (or officers, adjudicators) differ in the rate of a
#' yes-or-no decision (detention, a custodial sentence, a search) when
#' the cases reach them as if at random within cells of court and period:
#' each one's rate with an interval, the test that all decide alike, the
#' spread of their effects net of the noise of their caseloads,
#' shrunken rates, and, by a group of defendants, whether the gap between
#' groups differs from one judge to the next.
#'
#' With \eqn{n_{js}} the cases of judge \eqn{j} in stratum \eqn{s} (the
#' cell within which assignment is random; one stratum without
#' `strata`), \eqn{p_s} the decision rate of the stratum and \eqn{O_j}
#' the judge's decisions, the expected decisions under equal treatment
#' are \eqn{E_j = \sum_s n_{js} p_s}{E_j = sum_s n_js p_s}. The judge's rate
#' \eqn{O_j / n_j}
#' has a Wilson interval; its effect is \eqn{a_j = (O_j - E_j) / n_j},
#' the rate less the rate expected from the judge's mix of strata, with
#' sampling variance \eqn{v_j = \sum_s n_{js} p_s (1 - p_s) / n_j^2}{v_j = sum_s
#' n_js p_s (1 - p_s) / n_j^2}
#' under equal treatment.
#'
#' The test of equal treatment within strata is the generalised
#' Cochran-Mantel-Haenszel statistic (Landis, Heyman and Koch 1978)
#' \eqn{Q = u' V^{-} u} with
#' \eqn{u = O - E} and \eqn{V = \sum_s \frac{D_s (n_s - D_s)}{n_s^2 (n_s
#' - 1)} (n_s\, \mathrm{diag}(n_{\cdot s}) - n_{\cdot s} n_{\cdot s}')}{V =
#' sum_s ((D_s (n_s - D_s)) / (n_s^2 (n_s - 1))) (n_s diag(n_(.s)) - n_(.s)
#' n_(.s)')},
#' the hypergeometric variance of the judges' decisions given the margins
#' of each stratum (\eqn{D_s} its decisions), on as many degrees of
#' freedom as the rank of \eqn{V} (the judges less one when the strata
#' link them all). It is what [stats::mantelhaen.test()] gives for the
#' table of judge by decision by stratum, and with one stratum it is
#' \eqn{(n - 1) / n} times Pearson's chi-square of [jmono()]'s `homog`.
#' The rank and a generalised inverse come from a Cholesky factorisation
#' that passes over a pivot below \eqn{10^{-10}} times the largest
#' diagonal element. With `nperm`, the decisions are also permuted within
#' strata `nperm` times, each from a seed of its own drawn from `seed`
#' by [cunif()] (as [drftcal()] draws them), and the permutation p-value
#' is \eqn{(1 + \#\{Q^* \ge Q\}) / (1 + nperm)}{(1 + #{Q^(*) >= Q}) / (1 +
#' nperm)}, values within
#' \eqn{10^{-9} (1 + Q)} of \eqn{Q} counting as ties: exact in small
#' strata, where the chi-square law is poor.
#'
#' The spread of the judges' true effects, net of the noise, is
#' estimated by the method of moments,
#' \eqn{\hat\tau^2 = \max(0, \frac1J \sum_j a_j^2 - \frac1J \sum_j v_j)}{tau^2 =
#' max(0, sum_j a_j^2 / J - sum_j v_j / J)}, whose root is the standard
#' deviation of judge effects in the sense of Anderson, Kling and Stith (1999)
#' and Fischman (2014): the noise of small caseloads is not counted as
#' disparity. The empirical-Bayes rate shrinks each effect toward 0 by \eqn{B_j
#' = v_j / (v_j + \hat\tau^2)}{B_j = v_j / (v_j + tau^2)} (1 when both are 0):
#' \eqn{E_j / n_j + (1 - B_j) a_j}, the shrinkage of [ebshr()] with a noise
#' variance for each judge. The range and standard deviation are given raw and
#' net; the raw range overstates the disparity, the more so the smaller the
#' caseloads.
#'
#' With `grp` (two groups of defendants, the first in sorted order the
#' reference), each judge's gap is \eqn{g_j = r_{2j} - r_{1j}}, with
#' \eqn{r_{gj}} the share of the \eqn{n_{gj}} cases of group \eqn{g}
#' before judge \eqn{j} that got the decision, and its standard error is
#' \deqn{s_j = \sqrt{r_{1j} (1 - r_{1j}) / n_{1j} +
#'   r_{2j} (1 - r_{2j}) / n_{2j}};}{s_j = sqrt(r_1j (1 - r_1j) / n_1j + r_2j (1
#' - r_2j) / n_2j);}
#' the judges with both groups and \eqn{s_j > 0} give the weighted mean
#' gap \eqn{\bar g = \sum w_j g_j / \sum w_j}{gbar = sum w_j g_j / sum w_j}
#' (`pooled`),
#' \eqn{w_j = 1 / s_j^2}, Cochran's heterogeneity statistic
#' \eqn{Q_g = \sum w_j (g_j - \bar g)^2}{Q_g = sum w_j (g_j - gbar)^2} on their
#' number less one
#' degrees of freedom, and the between-judge variance of the gap
#' \eqn{\max(0, (Q_g - df) / (\sum w - \sum w^2 / \sum w))}{max(0, (Q_g - df) /
#' (sum w - sum w^2 / sum w))}.
#' Gaps that differ across judges, all of whom see the same mix of cases,
#' are the evidence of differential treatment that Abrams, Bertrand and
#' Mullainathan (2012) look for; the gaps are within judges, not adjusted
#' for strata.
#'
#' How the pieces relate: [jmono()] checks the monotonicity a
#' judge-leniency design rests on; [jdgiv()] uses the leniency as an
#' instrument for the effect of the decision on an outcome, as Kling
#' (2006) does for the length of incarceration; [outtst()] is the outcome
#' test of a group's threshold; and Arnold, Dobbie and Yang (2018) combine
#' leniency with outcomes to measure bias in bail. This function measures
#' the disparity itself. A difference between judges is a screen, not a
#' finding that any judge decided wrongly: assignment may be less random
#' than it looks, and the cases a judge hears may differ in what the
#' data do not show.
#'
#' Errors: `judge`, `strata` or `grp` not labels, with a missing value
#' or of another length; `d` not 0 or 1 (or `TRUE` or `FALSE`), one per
#' case; `grp` without exactly two groups; `nperm` not a whole number
#' from 0 to 1000000; `seed` not a whole number from 0 to 2147483647;
#' `level` outside (0, 1). A warning, and `NA` for `q`, `df` and `p`, when
#' the test has 0 degrees of freedom: no stratum holds two decision makers
#' who made both decisions (decision makers nested in strata, or a decision
#' constant within each stratum).
#'
#' Leniency groups (`q`; Kleinberg et al. 2018, section IV.B): in each
#' stratum the judges are ordered by their rate of `d = 1`, largest first
#' (equal rates by the judge's label in byte order), and the judge in
#' position \eqn{p} of \eqn{J} gets group \eqn{\lceil q p / J \rceil}{
#' ceiling(q p / J)}: quantiles of judges, not of cases. A stratum with
#' fewer than `q` judges gets no groups (`NA`). This is the rule
#' [cntrct()], [rernkr()], [jdgbal()] and [jdgdm()] apply when they are
#' not given `len`, with one weight per case, so `len` here can be passed
#' to them. `loo` is the leave-one-out leniency of each case, the rate of
#' its judge in its stratum over the judge's other cases there,
#' \eqn{(D_{jc} - d_i) / (n_{jc} - 1)}{(D_jc - d_i) / (n_jc - 1)} (`NA` for
#' a judge with one case in the stratum), the instrument of the
#' judge-leniency designs (see [jdgiv()]).
#'
#' Kleinberg et al. (2018, sec. IV.B) form such leniency quintiles of judges
#' within cells of borough, court house, year, month and day of week, after a
#' permutation test of balance, and use the stricter groups as benchmarks for a
#' risk tool's release rule.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with decision
#' \eqn{d_i \in \{0, 1\}}{d_i in {0, 1}}; judges \eqn{j = 1, \dots,
#' J}{j = 1, ..., J} (sorted labels); strata \eqn{s} (cells, written
#' \eqn{c} in `loo`); \eqn{n_{js}}, \eqn{n_s}, \eqn{D_s}, \eqn{p_s = D_s /
#' n_s}{p_s = D_s / n_s}, \eqn{O_j}, \eqn{E_j} as above; groups
#' \eqn{g = 1, 2} of defendants for the gap. The estimand of the spread is
#' \eqn{\tau^2}{tau^2}, the variance across judges of the true effects.
#'
#' @section Algorithm:
#' Counts in one pass; \eqn{V} by strata; a Cholesky factorisation of
#' \eqn{V} with pivots below \eqn{10^{-10}}{1e-10} times the largest
#' diagonal passed over (their rows dropped), which gives the rank and
#' \eqn{u'V^-u}{u' V^- u}; permutations reuse that factor. No iteration.
#'
#' @section Assumptions:
#' Cases assigned to judges at random within strata (the identifying
#' assumption: then \eqn{E_j} is the expected count under equal treatment
#' and the test is exact by permutation); independent cases. The method
#' of moments \eqn{\hat\tau^2}{tau^2} and the shrinkage treat \eqn{v_j}
#' as known. The gap test treats the judges' gaps as independent normal
#' estimates (a large-sample approximation, poor when a judge has few
#' cases of a group).
#'
#' @param strata `NULL`, or the cell of each case within which cases are
#'   assigned at random (court by month, say): labels.
#' @param grp `NULL`, or the group of each defendant: labels, two groups.
#' @param nperm The permutations of the test: one whole number from 0 (no
#'   permutation test). Default `0`.
#' @param q `NULL`, or the number of leniency groups of judges within each
#'   stratum: one whole number from 2 (5 for quintiles).
#' @inheritParams rndalc
#' @inheritParams ppmlfe
#' @inheritParams jmono
#' @return A list: `judges`, a data frame with a row per judge in sorted
#'   order (`judge`, `n`, `d` its decisions, `rate`, `lo`, `hi`, `exp`
#'   the expected rate, `eff`, `se` the root of \eqn{v_j}, `b` the
#'   shrinkage and `shr` the shrunken rate); `test`, one row (`q`, `df`,
#'   `p`, `pperm` and `nperm`; `pperm` `NA` without permutations);
#'   `spread`, one row (`tau2`, `sdnet`, `sdraw`, `range` and `rangeshr`,
#'   that of the shrunken effects); with `grp`, `gap`, a data frame with
#'   a row per judge (`judge`, `n1`, `n2`, `r1`, `r2`, `gap`, `se`) and
#'   `gaptest`, one row (`q`, `df`, `p`, `tau2`, `pooled` the weighted
#'   mean gap), else `NULL` for both; and `seed` (`NULL` without
#'   permutations). With `q`, also `lgrp`, a data frame with a row per
#'   stratum and judge (`strata`, `judge`, `n`, `rate`, `len` the group),
#'   `len`, the group of each case, and `loo`, its leave-one-out leniency.
#' @references
#'   Anderson, J. M., Kling, J. R. and Stith, K. (1999). Measuring
#'   interjudge sentencing disparity: before and after the federal
#'   sentencing guidelines. *The Journal of Law and Economics*, 42(S1),
#'   271-308. \doi{10.1086/467426}
#'
#'   Abrams, D. S., Bertrand, M. and Mullainathan, S. (2012). Do judges
#'   vary in their treatment of race? *The Journal of Legal Studies*,
#'   41(2), 347-383. \doi{10.1086/666006}
#'
#'   Arnold, D., Dobbie, W. and Yang, C. S. (2018). Racial bias in bail
#'   decisions. *The Quarterly Journal of Economics*, 133(4), 1885-1932.
#'   \doi{10.1093/qje/qjy012}
#'
#'   Kling, J. R. (2006). Incarceration length, employment, and earnings.
#'   *American Economic Review*, 96(3), 863-876. \doi{10.1257/aer.96.3.863}
#'
#'   Fischman, J. B. (2014). Measuring inconsistency, indeterminacy, and
#'   error in adjudication. *American Law and Economics Review*, 16(1),
#'   40-85. \doi{10.1093/aler/aht011}
#'
#'   Landis, J. R., Heyman, E. R. and Koch, G. G. (1978). Average partial
#'   association in three-way contingency tables: a review and discussion
#'   of alternative tests. *International Statistical Review*, 46(3),
#'   237-254. \doi{10.2307/1402373}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S.
#'   (2018). Human decisions and machine predictions. *The Quarterly Journal of
#'   Economics*, 133(1), 237-293. \doi{10.1093/qje/qjx032}
#' @seealso [jmono()], [jdgiv()], [outtst()], [ebshr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(8)
#' n <- 1500
#' cell <- sample(sprintf("court%d-q%d", rep(1:3, 4), rep(1:4, each = 3)),
#'                n, TRUE)
#' judge <- paste0(substr(cell, 1, 6), "-j", sample(1:3, n, TRUE))
#' race <- sample(c("black", "white"), n, TRUE)
#' len <- 0.3 + 0.05 * (substr(judge, 9, 9) == "1")
#' d <- rbinom(n, 1, len + 0.04 * (race == "black"))
#' r <- jdgdsp(judge, d, strata = cell, grp = race, nperm = 199, seed = 1)
#' r$test
#' r$spread
#' head(r$judges)
#' r$gaptest
#' try(jdgdsp(judge, d, grp = rep("a", n)))
#' @export
jdgdsp <- function(
  judge,
  d,
  strata = NULL,
  grp = NULL,
  nperm = 0,
  seed = NULL,
  level = 0.95,
  q = NULL
) {
  fn <- "jdgdsp"
  if (!is.null(q)) {
    q <- .cknum(q, "q", fn, min = 2, max = 1e6, whole = TRUE)
  }
  j <- .eblab(judge, "judge", fn)
  n <- length(j[["code"]])
  d <- .ebbin(d, n, fn)
  s <- if (is.null(strata)) list(code = rep(1L, n), lev = "all") else
    .eblab(strata, "strata", fn, n)
  g <- if (!is.null(grp)) .eblab(grp, "grp", fn, n)
  if (!is.null(g) && length(g[["lev"]]) != 2L) {
    .ckstop(fn, "`grp` must hold exactly two groups")
  }
  nperm <- .cknum(nperm, "nperm", fn, min = 0, max = 1e6, whole = TRUE)
  if (nperm > 0) {
    seed <- .xpseed(seed, fn)
  }
  .eblev(level, fn)
  m <- .ebjm(j, s, d)
  st <- .ebcmh(m)
  if (st[["df"]] == 0) {
    warning(
      "jdgdsp: the test has 0 degrees of freedom: no stratum holds two ",
      "decision makers who made both decisions (decision makers nested in ",
      "strata, or a decision constant within each stratum), so q, df and p ",
      "are not computed.", call. = FALSE
    )
  }
  pp <- if (nperm > 0) .ebperm(j, s, d, m, st, nperm, seed) else NA_real_
  jt <- .ebjtab(j[["lev"]], m, level)
  gp <- if (!is.null(g)) .ebgap(j, g, d)
  out <- list(
    judges = jt[["tab"]],
    test = data.frame(q = st[["q"]], df = st[["df"]], p = st[["p"]],
                      pperm = pp, nperm = nperm),
    spread = jt[["spread"]],
    gap = gp[["tab"]],
    gaptest = gp[["test"]],
    seed = if (nperm > 0) seed
  )
  if (!is.null(q)) {
    out <- c(out, .ebleni(j, s, d, q))
  }
  out
}

#' splfit() of type "ns" or "ps": the basis, the penalty chosen by GCV
#' ("ps" without lambda), the fit and the intervals.
#' @noRd
.splpn <- function(y, x, type, k, nseg, lambda, newx, level, fn) {
  b <- .ebbas(x, type, k, nseg, fn)
  if (!is.null(lambda)) {
    lambda <- .cknum(lambda, "lambda", fn, min = 0)
  }
  if (!is.null(newx)) {
    newx <- .cknum(newx, "newx", fn, scalar = FALSE)
    if (type == "ps" && any(newx < b[["lo"]] | newx > b[["hi"]])) {
      .ckstop(fn, "`newx` must lie within the range of `x` for type \"ps\"")
    }
  }
  .eblev(level, fn)
  g <- NULL
  if (type == "ns") {
    lambda <- 0
  } else if (is.null(lambda)) {
    g <- .ebgcv(b, y)
    lambda <- g[["lambda"]][[which.min(g[["gcv"]])]]
  }
  f <- .ebls(b[["x"]], y, b[["pen"]], lambda)
  tq <- stats::qt(1 - (1 - level) / 2, length(y) - f[["edf"]])
  nb <- if (!is.null(newx)) .ebbx(newx, b)
  list(
    fit = data.frame(x = x, y = y, .ebci(b[["x"]], f, tq)),
    pred = if (!is.null(newx)) data.frame(x = newx, .ebci(nb, f, tq)),
    coef = f[["beta"]],
    edf = f[["edf"]],
    sigma = sqrt(f[["s2"]]),
    lambda = if (type == "ns") NA_real_ else lambda,
    gcv = g,
    knots = b[["knots"]],
    type = type
  )
}

#' The leniency groups of jdgdsp(q = ): .j2len() (the rule of cntrct(),
#' rernkr(), jdgbal() and jdgdm()) with one weight per case and cells of
#' q decision makers at least; the table by stratum and judge, the group
#' of each case and its judge's release rate in its stratum without it.
#' @noRd
.ebleni <- function(j, s, d, q) {
  n <- length(d)
  l <- .j2len(j[["code"]], d, s[["code"]], rep(1, n), q, q)
  k <- (s[["code"]] - 1L) * length(j[["lev"]]) + j[["code"]]
  u <- sort(unique(k))
  m <- match(k, u)
  nn <- tabulate(m, length(u))
  rr <- rowsum(as.double(d), m, reorder = TRUE)[, 1L]
  f <- match(seq_along(u), m)
  list(
    lgrp = data.frame(strata = s[["lev"]][s[["code"]][f]],
                      judge = j[["lev"]][j[["code"]][f]], n = nn,
                      rate = rr / nn, len = l[["g"]][f]),
    len = l[["g"]],
    loo = ifelse(nn[m] > 1, (rr[m] - d) / (nn[m] - 1), NA_real_)
  )
}

# Helpers of the sampling designs.

#' Labels as codes from 1 by their sorted distinct values (byte order),
#' none missing; n: the length they must have.
#' @noRd
.eblab <- function(x, what, fn, n = NULL) {
  ok <- (is.character(x) || is.numeric(x) || is.factor(x) ||
           is.logical(x)) && is.null(dim(x))
  if (!is.null(n) && length(x) != n) {
    .ckstop(fn, "`%s` must have one label per value, %d", what, n)
  }
  if (!ok || !length(x) || anyNA(x)) {
    .ckstop(fn, paste("`%s` must be labels (numbers, text or a factor)",
                      "with no missing values"), what)
  }
  s <- as.character(x)
  lev <- sort(unique(s), method = "radix")
  list(code = match(s, lev), lev = lev)
}

#' Numbers given per label of lev: unnamed in the order of lev, or named
#' by label (other names passed over); from 0, or above 0 with pos.
#' @noRd
.ebper <- function(v, what, lev, fn, pos = FALSE) {
  if (!is.numeric(v) || !length(v) || !all(is.finite(v))) {
    .ckstop(fn, "`%s` must be finite numbers with no missing values", what)
  }
  if (any(v < 0)) {
    .ckstop(fn, "`%s` must be at least 0", what)
  }
  nm <- names(v)
  if (is.null(nm)) {
    if (length(v) != length(lev)) {
      .ckstop(fn, "`%s` must have one value per label, %d, or be named by %s",
              what, length(lev), "label")
    }
    out <- as.numeric(v)
  } else {
    out <- .ebbynm(v, nm, what, lev, fn)
  }
  if (pos && any(out <= 0)) {
    .ckstop(fn, "`%s` must be positive", what)
  }
  out
}

#' The values named by the labels of lev, each once.
#' @noRd
.ebbynm <- function(v, nm, what, lev, fn) {
  out <- numeric(length(lev))
  seen <- integer(length(lev))
  for (i in seq_along(v)) {
    k <- match(nm[[i]], lev)
    if (is.na(k)) next
    if (seen[[k]] > 0L) {
      .ckstop(fn, "`%s` names %s twice", what, nm[[i]])
    }
    seen[[k]] <- 1L
    out[[k]] <- v[[i]]
  }
  if (any(seen == 0L)) {
    .ckstop(fn, "`%s` has no value for %s", what, lev[seen == 0L][[1L]])
  }
  out
}

#' The weights a_h of an allocation.
#' @noRd
.ebaw <- function(alloc, big, sd, cost, lev, fn) {
  if (alloc == "prop") {
    return(as.numeric(big))
  }
  if (alloc == "equal") {
    return(rep(1, length(big)))
  }
  if (is.null(sd)) {
    .ckstop(fn, "`sd` is needed for alloc \"%s\"", alloc)
  }
  sd <- .ebper(sd, "sd", lev, fn)
  if (alloc == "neyman" || is.null(cost)) {
    return(big * sd)
  }
  big * sd / sqrt(.ebper(cost, "cost", lev, fn, pos = TRUE))
}

#' The real allocation of n in proportion to a, between lb and big.
#' @noRd
.ebalc <- function(a, big, lb, n) {
  x <- numeric(length(a))
  fix <- logical(length(a))
  repeat {
    fr <- !fix
    w <- a
    if (sum(w[fr]) <= 0) {
      w <- as.numeric(big)
    }
    x[fr] <- (n - sum(x[fix])) * w[fr] / sum(w[fr])
    hi <- fr & x > big
    lo <- fr & x < lb
    if (any(hi)) {
      x[hi] <- big[hi]
      fix <- fix | hi
    } else if (any(lo)) {
      x[lo] <- lb[lo]
      fix <- fix | lo
    } else {
      return(x)
    }
  }
}

#' Whole numbers from the real allocation x: the integer parts, the rest
#' to the largest fractional parts (the first on a tie), never past big.
#' @noRd
.ebrnd <- function(x, big, n) {
  k <- floor(x)
  r <- n - sum(k)
  if (r > 0) {
    fr <- x - k
    fr[k >= big] <- -1
    o <- order(-fr)[seq_len(r)]
    k[o] <- k[o] + 1
  }
  k
}

#' The rows drawn: in each group h (codes), the `k[h]` with the smallest
#' uniform u, in frame order.
#' @noRd
.ebdraw <- function(code, k, u) {
  o <- order(code, u)
  start <- cumsum(c(0L, tabulate(code, length(k))))
  pos <- seq_along(o) - start[code[o]]
  sort(o[pos <= k[code[o]]])
}

#' The second stage: list(m) or list(frac) or list() for all units.
#' @noRd
.ebst2 <- function(m, frac, fn) {
  if (!is.null(m) && !is.null(frac)) {
    .ckstop(fn, "give `m` or `frac`, not both")
  }
  if (!is.null(m)) {
    return(list(m = .cknum(m, "m", fn, min = 1, whole = TRUE)))
  }
  if (!is.null(frac)) {
    return(list(frac = .cknum(frac, "frac", fn, min = 0, max = 1,
                              positive = TRUE)))
  }
  list()
}

#' The units drawn in clusters of sizes big.
#' @noRd
.ebmi <- function(st, big) {
  if (!is.null(st[["m"]])) {
    return(pmin(st[["m"]], big))
  }
  if (!is.null(st[["frac"]])) {
    return(ceiling(st[["frac"]] * big))
  }
  big
}

#' The measures of size of the clusters (pps), checked.
#' @noRd
.ebms <- function(size, msize, big, nclus, lev, fn) {
  if (size == "equal") {
    if (!is.null(msize)) {
      .ckstop(fn, "`msize` is only for size \"pps\"")
    }
    return(NULL)
  }
  ms <- if (is.null(msize)) as.numeric(big) else
    .ebper(msize, "msize", lev, fn, pos = TRUE)
  if (any(nclus * ms > sum(ms))) {
    .ckstop(fn, paste("a cluster is larger than the sampling interval: take",
                      "it with certainty, as a stratum of its own"))
  }
  ms
}

#' The first stage: the clusters drawn (sorted) and their chances; u
#' holds the uniforms of the ng clusters first.
#' @noRd
.eb1st <- function(size, ms, nclus, u, ng) {
  if (size == "equal") {
    sel <- sort(order(u[seq_len(ng)])[seq_len(nclus)])
    return(list(sel = sel, pi1 = rep(nclus / ng, nclus)))
  }
  tot <- sum(ms)
  k <- tot / nclus
  r <- u[[1L]] * k
  pts <- r + (seq_len(nclus) - 1) * k
  # a point rounded up to the total would fall past the last cluster
  sel <- pmin(findInterval(pts, cumsum(ms)) + 1L, length(ms))
  list(sel = sel, pi1 = nclus * ms[sel] / tot)
}

#' The design effect of the clustering.
#' @noRd
.ebdeff <- function(nclus, n, rho) {
  mbar <- n / nclus
  deff <- if (is.null(rho)) NA_real_ else 1 + (mbar - 1) * rho
  data.frame(clusters = nclus, n = n, mbar = mbar,
             rho = if (is.null(rho)) NA_real_ else rho, deff = deff,
             neff = n / deff, df = nclus - 1)
}

# Helpers of the state-space smoother.

#' The series: numbers or NA, none infinite, at least 3, with enough
#' values that are not missing for the model (tr: the trend).
#' @noRd
.eby <- function(y, tr, fn) {
  if (!(is.numeric(y) || (is.logical(y) && all(is.na(y)))) || !length(y)) {
    .ckstop(fn, "`y` must be numeric")
  }
  y <- as.double(y)
  if (any(is.infinite(y))) {
    .ckstop(fn, "`y` must have no infinite value")
  }
  if (length(y) < 3L) {
    .ckstop(fn, "`y` must have at least 3 values")
  }
  need <- if (tr) 4L else 3L
  if (sum(!is.na(y)) < need) {
    .ckstop(fn, "`y` must have at least %d values that are not missing", need)
  }
  y[is.nan(y)] <- NA_real_
  # squares of the series and its variances under- or overflow beyond this
  m <- max(abs(y), na.rm = TRUE)
  if (m > 0 && (m < 1e-60 || m > 1e60)) {
    .ckstop(fn, paste("`y` must have its largest absolute value between",
                      "1e-60 and 1e60: rescale it"))
  }
  y
}

#' The variances given, as c(eps, eta, zeta) (zeta 0 for the level).
#' @noRd
.ebvar <- function(var, tr, fn) {
  if (is.null(var)) {
    return(NULL)
  }
  k <- if (tr) 3L else 2L
  if (!is.numeric(var) || length(var) != k || !all(is.finite(var)) ||
        any(var < 0) || var[[1L]] <= 0) {
    .ckstop(fn, "`var` must be %d numbers from 0, the first above 0", k)
  }
  c(as.double(var), if (!tr) 0)
}

#' A confidence level in (0, 1).
#' @noRd
.eblev <- function(level, fn) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1) {
    .ckstop(fn, "`level` must be one number in (0, 1)")
  }
  invisible(level)
}

#' The same check under the name of the callers of R/esta.R's family.
#' @noRd
.eslev <- .eblev

#' One step of the filter from the predicted state s (a1, a2, p11, p12,
#' p22): the innovation v, its variance f, the filtered state (f1, f2,
#' q11, q12, q22) and the next predicted state.
#' @noRd
.ebkf1 <- function(s, yt, v) {
  a1 <- s[[1L]]
  a2 <- s[[2L]]
  p11 <- s[[3L]]
  p12 <- s[[4L]]
  p22 <- s[[5L]]
  f <- p11 + v[[1L]]
  if (is.na(yt)) {
    e <- NA_real_
    q <- c(a1, a2, p11, p12, p22)
  } else {
    e <- yt - a1
    k1 <- p11 / f
    k2 <- p12 / f
    g <- v[[1L]] / f
    q <- c(a1 + k1 * e, a2 + k2 * e, p11 * g, p12 * g, p22 - k2 * p12)
  }
  c(e, f, q, q[[1L]] + q[[2L]], q[[2L]],
    q[[3L]] + q[[4L]] + q[[4L]] + q[[5L]] + v[[2L]], q[[4L]] + q[[5L]],
    q[[5L]] + v[[3L]])
}

#' The filter over y with variances v = c(eps, eta, zeta), from the first
#' value y1 and prior variance p0: the predicted states a (n + 1 rows),
#' the filter rows fl (v, f, f1, f2, q11, q12, q22), the log-likelihood
#' ll and, for the concentrated likelihood, s2 and llc; w, the diffuse
#' elements counted in the AIC. p0 NULL: the exact diffuse filter.
#' @noRd
.ebkf <- function(y, v, y1, p0, tr) {
  if (is.null(p0)) {
    return(.ebxf(y, v, tr))
  }
  n <- length(y)
  a <- matrix(0, n + 1L, 5L)
  fl <- matrix(0, n, 7L)
  a[1L, ] <- c(y1, 0, p0, 0, if (tr) p0 else 0)
  d <- if (tr) 2L else 1L
  seen <- 0L
  m <- 0L
  ll <- 0
  sv <- 0
  sf <- 0
  for (t in seq_len(n)) {
    r <- .ebkf1(a[t, ], y[[t]], v)
    fl[t, ] <- r[1:7]
    a[t + 1L, ] <- r[8:12]
    if (is.na(y[[t]])) next
    seen <- seen + 1L
    if (seen <= d) next
    m <- m + 1L
    ll <- ll + (log(2 * pi) + log(r[[2L]]) + r[[1L]] * r[[1L]] / r[[2L]])
    sv <- sv + r[[1L]] * r[[1L]] / r[[2L]]
    sf <- sf + log(r[[2L]])
  }
  s2 <- sv / m
  list(a = a, fl = fl, ll = -0.5 * ll, s2 = s2,
       llc = -0.5 * (m * (log(2 * pi) + 1 + log(s2)) + sf), w = 0L)
}

#' One time of the exact diffuse filter from the time s of .ebdf(): the
#' row (v, F, filtered level and slope, q11, q12, q22) of .ebkf(), with NA
#' where it is not defined. dif: a diffuse time (F_inf > 0); done: the
#' diffuse period over after this time (P_inf of the filtered state 0).
#' @noRd
.ebxf1 <- function(s, yt, v, dif, done) {
  a <- s[["a"]]
  ps <- s[["ps"]]
  q <- c(a, ps[[1L]], ps[[2L]], ps[[4L]])
  if (!is.na(yt)) {
    # P_* + c2 M M' - g M_*' - M_* g', with the gain g = M / F_inf, M =
    # P_inf Z' and c2 = F_* / F_inf^2 at a diffuse time; g = M / F, M =
    # P_* Z' and c2 = 1 / F after (P_* - M M' / F)
    ms <- ps[1:2]
    if (dif) {
      mi <- s[["pd"]][1:2]
      g <- mi * s[["f1"]]
      c2 <- -s[["f2"]]
    } else {
      mi <- ms
      g <- ms * s[["w"]]
      c2 <- s[["w"]]
    }
    q <- c(a + g * s[["e"]],
           ps[[1L]] + c2 * mi[[1L]] * mi[[1L]] - 2 * g[[1L]] * ms[[1L]],
           ps[[2L]] + c2 * mi[[1L]] * mi[[2L]] - g[[1L]] * ms[[2L]] -
             g[[2L]] * ms[[1L]],
           ps[[4L]] + c2 * mi[[2L]] * mi[[2L]] - 2 * g[[2L]] * ms[[2L]])
  }
  f <- if (dif) NA_real_ else ps[[1L]] + v[[1L]]
  e <- if (dif || is.na(yt)) NA_real_ else s[["e"]]
  # the level is fixed at an observed time; the slope only after d
  if (!done && is.na(yt)) q[c(1L, 3L)] <- NA_real_
  if (!done) q[c(2L, 5L)] <- NA_real_
  c(e, f, q)
}

#' The filter of .ebkf() from the exact diffuse start (Durbin and Koopman
#' 2012, sections 5.2 and 7.2.2): the diffuse log-likelihood, its
#' diffuse times taking -log(F_inf) / 2, and the concentrated one, with
#' eps out of the m terms after them.
#' @noRd
.ebxf <- function(y, v, tr) {
  st <- .ebdf(y, v, tr)
  n <- length(y)
  a <- matrix(NA_real_, n + 1L, 5L)
  fl <- matrix(NA_real_, n, 7L)
  d <- if (tr) 2L else 1L
  seen <- 0L
  m <- 0L
  ld <- 0
  ll <- 0
  sv <- 0
  sf <- 0
  for (t in seq_len(n)) {
    s <- st[[t]]
    dif <- seen < d
    ob <- !is.na(y[[t]])
    seen <- seen + ob
    fl[t, ] <- .ebxf1(s, y[[t]], v, dif, seen >= d)
    if (!dif) a[t, ] <- c(s[["a"]], s[["ps"]][c(1L, 2L, 4L)])
    if (!ob) next
    if (dif) {
      ld <- ld + (log(2 * pi) + log(s[["pd"]][[1L]]))
      next
    }
    m <- m + 1L
    e2 <- fl[t, 1L] * fl[t, 1L] / fl[t, 2L]
    ll <- ll + (log(2 * pi) + log(fl[t, 2L]) + e2)
    sv <- sv + e2
    sf <- sf + log(fl[t, 2L])
  }
  q <- fl[n, 3:7]
  a[n + 1L, ] <- c(q[[1L]] + q[[2L]], q[[2L]],
                   q[[3L]] + q[[4L]] + q[[4L]] + q[[5L]] + v[[2L]],
                   q[[4L]] + q[[5L]], q[[5L]] + v[[3L]])
  s2 <- sv / m
  list(a = a, fl = fl, ll = -0.5 * (ld + ll), s2 = s2,
       llc = -0.5 * (ld + m * (log(2 * pi) + 1 + log(s2)) + sf), w = d)
}

#' TRUE when the values of y that are not missing lie exactly on a line.
#' @noRd
.ebline <- function(y) {
  i <- which(!is.na(y))
  u <- y[i]
  all((u - u[[1L]]) * (i[[2L]] - i[[1L]]) ==
        (u[[2L]] - u[[1L]]) * (i - i[[1L]]))
}

#' The concentrated log-likelihood at log10 ratios x.
#' @noRd
.ebllc <- function(x, y, tr, y1, p0) {
  q <- 10^x
  f <- .ebkf(y, c(1, q[[1L]], if (tr) q[[2L]] else 0), y1, p0, tr)
  c(f[["llc"]], f[["s2"]])
}

#' Maximum likelihood variances: the best point of the grid of log10
#' ratios -6, -5.5, ..., 3, then a compass search from it.
#' @noRd
.ebml <- function(y, tr, y1, p0) {
  gr <- -6 + (0:18) * 0.5
  pts <- if (tr) cbind(rep(gr, each = 19L), rep(gr, 19L)) else cbind(gr)
  x <- pts[1L, ]
  fb <- -Inf
  for (i in seq_len(nrow(pts))) {
    fc <- .ebllc(pts[i, ], y, tr, y1, p0)[[1L]]
    if (isTRUE(fc > fb)) {
      x <- pts[i, ]
      fb <- fc
    }
  }
  step <- 0.25
  while (step >= 1e-7) {
    r <- .ebcmp(x, fb, step, y, tr, y1, p0)
    if (!r[["moved"]]) step <- step / 2
    x <- r[["x"]]
    fb <- r[["f"]]
  }
  q <- 10^x
  s2 <- .ebllc(x, y, tr, y1, p0)[[2L]]
  c(s2, s2 * q[[1L]], if (tr) s2 * q[[2L]] else 0)
}

#' One sweep of the compass search: each ratio up, then down, by step,
#' kept within -6 to 3; a move is kept when it raises the likelihood.
#' @noRd
.ebcmp <- function(x, fb, step, y, tr, y1, p0) {
  moved <- FALSE
  for (j in seq_along(x)) {
    for (sg in c(1, -1)) {
      c1 <- x
      c1[[j]] <- min(3, max(-6, x[[j]] + sg * step))
      if (c1[[j]] == x[[j]]) next
      fc <- .ebllc(c1, y, tr, y1, p0)[[1L]]
      if (isTRUE(fc > fb)) {
        x <- c1
        fb <- fc
        moved <- TRUE
      }
    }
  }
  list(x = x, f = fb, moved = moved)
}

#' The product of 2 x 2 matrices a b, each c(m11, m21, m12, m22).
#' @noRd
.ebmm <- function(a, b) {
  c(a[[1L]] * b[[1L]] + a[[3L]] * b[[2L]],
    a[[2L]] * b[[1L]] + a[[4L]] * b[[2L]],
    a[[1L]] * b[[3L]] + a[[3L]] * b[[4L]],
    a[[2L]] * b[[3L]] + a[[4L]] * b[[4L]])
}

#' The transpose of a 2 x 2 matrix.
#' @noRd
.ebtt <- function(a) a[c(1L, 3L, 2L, 4L)]

#' The product of a 2 x 2 matrix and a vector.
#' @noRd
.ebmv <- function(a, x) {
  c(a[[1L]] * x[[1L]] + a[[3L]] * x[[2L]],
    a[[2L]] * x[[1L]] + a[[4L]] * x[[2L]])
}

#' a' b c for 2 x 2 matrices.
#' @noRd
.ebq3 <- function(a, b, c) .ebmm(.ebtt(a), .ebmm(b, c))

#' The exact diffuse filter for the smoother (Durbin and Koopman 2012,
#' section 5.2): the variance of the initial state is kappa Pi, kappa to
#' infinity, until the first value (level) or two (trend) fix the state.
#' Per time: the predicted state a, the parts ps and pd (Pi) of its
#' variance, the innovation e (0 where y is missing), L0 and L1, w (1 / F
#' after the diffuse times) and f1, f2 (at an observed diffuse time).
#' @noRd
.ebdf <- function(y, v, tr) {
  tm <- c(1, 0, 1, 1)
  q <- c(v[[2L]], 0, 0, v[[3L]])
  a <- c(0, 0)
  pd <- c(1, 0, 0, if (tr) 1 else 0)
  ps <- c(0, 0, 0, 0)
  d <- if (tr) 2L else 1L
  seen <- 0L
  out <- vector("list", length(y))
  for (t in seq_along(y)) {
    s <- list(a = a, ps = ps, pd = pd, e = 0, w = 0, f1 = 0, f2 = 0,
              l0 = tm, l1 = c(0, 0, 0, 0))
    k0 <- c(0, 0)
    if (!is.na(y[[t]])) {
      s[["e"]] <- y[[t]] - a[[1L]]
      if (seen < d) {
        s[["f1"]] <- 1 / pd[[1L]]
        s[["f2"]] <- -(ps[[1L]] + v[[1L]]) * s[["f1"]] * s[["f1"]]
        k0 <- c(pd[[1L]] + pd[[2L]], pd[[2L]]) * s[["f1"]]
        u <- ps[1:2] * s[["f1"]] + pd[1:2] * s[["f2"]]
        s[["l1"]] <- c(-(u[[1L]] + u[[2L]]), -u[[2L]], 0, 0)
        seen <- seen + 1L
      } else {
        s[["w"]] <- 1 / (ps[[1L]] + v[[1L]])
        k0 <- c(ps[[1L]] + ps[[2L]], ps[[2L]]) * s[["w"]]
      }
      s[["l0"]] <- c(1 - k0[[1L]], -k0[[2L]], 1, 1)
    }
    a <- c(a[[1L]] + a[[2L]], a[[2L]]) + k0 * s[["e"]]
    tp <- .ebmm(tm, pd)
    ps <- .ebmm(tp, .ebtt(s[["l1"]])) +
      .ebmm(.ebmm(tm, ps), .ebtt(s[["l0"]])) + q
    pd <- if (seen >= d) c(0, 0, 0, 0) else .ebmm(tp, .ebtt(s[["l0"]]))
    out[[t]] <- s
  }
  out
}

#' The smoothed states and variances, rows (level, its variance, slope,
#' its variance): the backward recursions of Durbin and Koopman (2012,
#' sections 4.4 and 5.3) on the exact diffuse filter, which subtract no
#' two numbers of the size of a large start variance.
#' @noRd
.ebkfs <- function(y, v, tr) {
  st <- .ebdf(y, v, tr)
  r0 <- c(0, 0)
  r1 <- c(0, 0)
  n0 <- c(0, 0, 0, 0)
  n1 <- n0
  n2 <- n0
  out <- matrix(0, length(y), 4L)
  for (t in rev(seq_along(y))) {
    s <- st[[t]]
    l0 <- s[["l0"]]
    l1 <- s[["l1"]]
    e <- s[["e"]]
    r1 <- c(e * s[["f1"]], 0) + .ebmv(.ebtt(l0), r1) + .ebmv(.ebtt(l1), r0)
    r0 <- c(e * s[["w"]], 0) + .ebmv(.ebtt(l0), r0)
    n2 <- c(s[["f2"]], 0, 0, 0) + .ebq3(l0, n2, l0) + .ebq3(l0, n1, l1) +
      .ebq3(l1, .ebtt(n1), l0) + .ebq3(l1, n0, l1)
    n1 <- c(s[["f1"]], 0, 0, 0) + .ebq3(l0, n1, l0) + .ebq3(l1, n0, l0)
    n0 <- c(s[["w"]], 0, 0, 0) + .ebq3(l0, n0, l0)
    ps <- s[["ps"]]
    pd <- s[["pd"]]
    m <- s[["a"]] + .ebmv(ps, r0) + .ebmv(pd, r1)
    c1 <- .ebmm(pd, .ebmm(n1, ps))
    vv <- ps - .ebmm(ps, .ebmm(n0, ps)) - .ebtt(c1) - c1 -
      .ebmm(pd, .ebmm(n2, pd))
    out[t, ] <- c(m[[1L]], vv[[1L]], m[[2L]], vv[[4L]])
  }
  out
}

#' The rows of the states table.
#' @noRd
.ebout <- function(y, f, sm, tr) {
  n <- length(y)
  fl <- f[["fl"]]
  rt <- function(v) sqrt(pmax(v, 0))
  o <- data.frame(t = seq_len(n), y = y, pred = f[["a"]][seq_len(n), 1L],
                  predse = sqrt(fl[, 2L]), resid = fl[, 1L] / sqrt(fl[, 2L]),
                  filt = fl[, 3L], fse = rt(fl[, 5L]), smo = sm[, 1L],
                  sse = rt(sm[, 2L]))
  if (tr) {
    o[["slope"]] <- fl[, 4L]
    o[["slse"]] <- rt(fl[, 7L])
    o[["sslope"]] <- sm[, 3L]
    o[["ssse"]] <- rt(sm[, 4L])
  }
  o
}

#' The forecasts h steps ahead from the last predicted state.
#' @noRd
.ebfc <- function(f, v, h, z) {
  s <- f[["a"]][nrow(f[["a"]]), ]
  fc <- numeric(h)
  vr <- numeric(h)
  for (j in seq_len(h)) {
    fc[[j]] <- s[[1L]]
    vr[[j]] <- s[[3L]] + v[[1L]]
    s <- c(s[[1L]] + s[[2L]], s[[2L]],
           s[[3L]] + s[[4L]] + s[[4L]] + s[[5L]] + v[[2L]], s[[4L]] + s[[5L]],
           s[[5L]] + v[[3L]])
  }
  se <- sqrt(vr)
  data.frame(h = seq_len(h), fc = fc, se = se, lo = fc - z * se,
             hi = fc + z * se)
}

# Helpers of the splines. Sums are by sum() (and the same accumulation on
# the command line), not by the BLAS, so that both give the same digits.

#' The basis of the fit: x, the design matrix; pen, the penalty (NULL for
#' "ns"); knots; and for "ps" lo, hi and nseg.
#' @noRd
.ebbas <- function(x, type, k, nseg, fn) {
  n <- length(x)
  if (type == "ns") {
    k <- .cknum(k, "k", fn, min = 3, max = 7, whole = TRUE)
    if (n <= k) {
      .ckstop(fn, "there must be more than %d points for this basis", k)
    }
    t <- .axknots(x, k)
    if (anyDuplicated(t)) {
      .ckstop(fn, "`x` has too few distinct values for %d knots", k)
    }
    return(list(x = cbind(1, .axrcs(x, t)), pen = NULL, knots = t))
  }
  nseg <- .cknum(nseg, "nseg", fn, min = 1, max = 100, whole = TRUE)
  if (n <= nseg + 3) {
    .ckstop(fn, "there must be more than %d points for this basis",
            nseg + 3)
  }
  lo <- min(x)
  hi <- max(x)
  if (lo == hi) {
    .ckstop(fn, "`x` must not be constant")
  }
  list(x = .ebbsp(x, lo, hi, nseg), pen = .ebpen(nseg + 3L),
       knots = lo + (0:nseg) * ((hi - lo) / nseg), lo = lo, hi = hi,
       nseg = nseg)
}

#' The basis at new values of x.
#' @noRd
.ebbx <- function(x, b) {
  if (is.null(b[["pen"]])) {
    return(cbind(1, .axrcs(x, b[["knots"]])))
  }
  .ebbsp(x, b[["lo"]], b[["hi"]], b[["nseg"]])
}

#' The cubic B-splines on nseg equal segments of \[lo, hi\] at x (nseg + 3
#' columns), by the recursion of Cox and de Boor (de Boor 2001, ch. 9).
#' @noRd
.ebbsp <- function(x, lo, hi, nseg) {
  dx <- (hi - lo) / nseg
  tk <- lo + (seq_len(nseg + 7L) - 4L) * dx
  nb <- nseg + 6L
  b <- matrix(0, length(x), nb)
  iv <- findInterval(x, tk)
  ok <- iv >= 1L & iv <= nb
  b[cbind(which(ok), iv[ok])] <- 1
  for (d in seq_len(3L)) {
    for (j in seq_len(nb - d)) {
      b[, j] <- (x - tk[[j]]) / (tk[[j + d]] - tk[[j]]) * b[, j] +
        (tk[[j + d + 1L]] - x) / (tk[[j + d + 1L]] - tk[[j + 1L]]) *
          b[, j + 1L]
    }
  }
  b[, seq_len(nseg + 3L), drop = FALSE]
}

#' The second-difference penalty D'D of p coefficients.
#' @noRd
.ebpen <- function(p) {
  dd <- diff(diag(p), differences = 2L)
  crossprod(dd)
}

#' X'X by sum() of the products of columns.
#' @noRd
.ebcp <- function(x) {
  p <- ncol(x)
  m <- matrix(0, p, p)
  for (j in seq_len(p)) {
    for (k in seq_len(j)) {
      m[j, k] <- sum(x[, j] * x[, k])
      m[k, j] <- m[j, k]
    }
  }
  m
}

#' The Cholesky factor L (lower) of a, passing over a pivot at or below
#' tol times the largest diagonal element (its column left 0): L and
#' keep, the columns used.
#' @noRd
.ebchol <- function(a, tol = 0) {
  p <- ncol(a)
  l <- matrix(0, p, p)
  keep <- logical(p)
  top <- max(diag(a))
  for (j in seq_len(p)) {
    k <- seq_len(j - 1L)
    s <- a[j, j] - sum(l[j, k] * l[j, k])
    if (is.na(s) || s <= tol * top) next
    keep[[j]] <- TRUE
    l[j, j] <- sqrt(s)
    for (i in seq_len(p - j) + j) {
      l[i, j] <- (a[i, j] - sum(l[i, k] * l[j, k])) / l[j, j]
    }
  }
  list(l = l, keep = keep)
}

#' z with L z = b, rows not kept 0.
#' @noRd
.ebfwd <- function(ch, b) {
  l <- ch[["l"]]
  z <- numeric(length(b))
  for (i in which(ch[["keep"]])) {
    k <- seq_len(i - 1L)
    z[[i]] <- (b[[i]] - sum(l[i, k] * z[k])) / l[i, i]
  }
  z
}

#' The inverse of L L' (L of full rank).
#' @noRd
.ebinv <- function(l) {
  p <- ncol(l)
  out <- matrix(0, p, p)
  ch <- list(l = l, keep = rep(TRUE, p))
  for (c in seq_len(p)) {
    z <- .ebfwd(ch, as.numeric(seq_len(p) == c))
    w <- numeric(p)
    for (i in rev(seq_len(p))) {
      k <- seq_len(p - i) + i
      w[[i]] <- (z[[i]] - sum(l[k, i] * w[k])) / l[i, i]
    }
    out[, c] <- w
  }
  out
}

#' x %*% b by columns.
#' @noRd
.ebxb <- function(x, b) {
  out <- numeric(nrow(x))
  for (j in seq_len(ncol(x))) {
    out <- out + x[, j] * b[[j]]
  }
  out
}

#' The penalised least-squares fit at lambda.
#' @noRd
.ebls <- function(x, y, pen, lambda) {
  xtx <- .ebcp(x)
  a <- if (is.null(pen)) xtx else xtx + lambda * pen
  ch <- .ebchol(a)
  if (!all(ch[["keep"]])) {
    .ckstop("splfit", paste("the basis is singular at these `x`: use fewer",
                            "knots or segments, or a `lambda` above 0"))
  }
  ai <- .ebinv(ch[["l"]])
  xty <- vapply(seq_len(ncol(x)), function(j) sum(x[, j] * y), 0)
  beta <- .ebxb(ai, xty)
  fit <- .ebxb(x, beta)
  rss <- sum((y - fit) * (y - fit))
  edf <- sum(ai * xtx)
  list(beta = beta, ai = ai, edf = edf, rss = rss,
       s2 = rss / (length(y) - edf))
}

#' The GCV grid of the P-spline.
#' @noRd
.ebgcv <- function(b, y) {
  lam <- 10^(-4 + (0:48) * 0.25)
  n <- length(y)
  e <- numeric(49L)
  g <- numeric(49L)
  for (i in seq_along(lam)) {
    f <- .ebls(b[["x"]], y, b[["pen"]], lam[[i]])
    e[[i]] <- f[["edf"]]
    g[[i]] <- n * f[["rss"]] / ((n - f[["edf"]]) * (n - f[["edf"]]))
  }
  data.frame(lambda = lam, edf = e, gcv = g)
}

#' The fit, its standard error and interval at the basis rows x.
#' @noRd
.ebci <- function(x, f, tq) {
  fit <- .ebxb(x, f[["beta"]])
  xa <- matrix(0, nrow(x), ncol(x))
  for (c in seq_len(ncol(x))) {
    xa[, c] <- .ebxb(x, f[["ai"]][, c])
  }
  h <- numeric(nrow(x))
  for (c in seq_len(ncol(x))) {
    h <- h + xa[, c] * x[, c]
  }
  se <- sqrt(f[["s2"]] * pmax(h, 0))
  data.frame(fit = fit, se = se, lo = fit - tq * se, hi = fit + tq * se)
}

# Helpers of the disparity between judges.

#' 0 or 1 (or TRUE or FALSE), n of them, none missing.
#' @noRd
.ebbin <- function(d, n, fn) {
  ok <- (is.numeric(d) || is.logical(d)) && length(d) == n && !anyNA(d) &&
    all(d == 0 | d == 1)
  if (!ok) {
    .ckstop(fn, "`d` must be 0 or 1 (or TRUE or FALSE), one per case")
  }
  as.integer(d)
}

#' The counts of the judges by stratum: cases nn and decisions dd (J x S),
#' the observed O and expected E decisions and the noise sums vs.
#' @noRd
.ebjm <- function(j, s, d) {
  nj <- length(j[["lev"]])
  ns <- length(s[["lev"]])
  ix <- j[["code"]] + (s[["code"]] - 1L) * nj
  nn <- matrix(tabulate(ix, nj * ns), nj, ns)
  dd <- matrix(tabulate(ix[d == 1L], nj * ns), nj, ns)
  tn <- colSums(nn)
  td <- colSums(dd)
  ps <- td / tn
  e <- vapply(seq_len(nj), function(i) sum(nn[i, ] * ps), 0)
  vs <- vapply(seq_len(nj), function(i) sum(nn[i, ] * ps * (1 - ps)), 0)
  list(nn = nn, tn = tn, td = td, n = rowSums(nn), o = rowSums(dd), e = e,
       vs = vs)
}

#' The generalised Cochran-Mantel-Haenszel statistic of the judges'
#' decisions within strata, its rank and the factor of V.
#' @noRd
.ebcmh <- function(m) {
  nj <- nrow(m[["nn"]])
  v <- matrix(0, nj, nj)
  tn <- m[["tn"]]
  td <- m[["td"]]
  for (s in seq_along(tn)) {
    if (tn[[s]] < 2 || td[[s]] == 0 || td[[s]] == tn[[s]]) next
    cs <- td[[s]] * (tn[[s]] - td[[s]]) / (tn[[s]] * tn[[s]] * (tn[[s]] - 1))
    x <- m[["nn"]][, s]
    v <- v + cs * (tn[[s]] * diag(x, nj) - outer(x, x))
  }
  ch <- .ebchol(v, 1e-10)
  df <- sum(ch[["keep"]])
  q <- if (df > 0) .ebqf(m[["o"]] - m[["e"]], ch) else NA_real_
  df <- if (df > 0) df else 0
  p <- if (df > 0) stats::pchisq(q, df, lower.tail = FALSE) else NA_real_
  list(q = q, df = df, p = p, ch = ch)
}

#' u' V^- u from the factor of V.
#' @noRd
.ebqf <- function(u, ch) {
  z <- .ebfwd(ch, u)
  sum(z * z)
}

#' The permutation p-value of the statistic, the decisions permuted
#' within strata, each permutation from a seed of its own.
#' @noRd
.ebperm <- function(j, s, d, m, st, nperm, seed) {
  if (st[["df"]] == 0) {
    return(NA_real_)
  }
  each <- floor(cunif(nperm, seed) * 2^52)
  o0 <- order(s[["code"]])
  nj <- length(j[["lev"]])
  hit <- 0
  for (i in seq_len(nperm)) {
    o <- order(s[["code"]], cunif(length(d), each[[i]]))
    dp <- d
    dp[o] <- d[o0]
    q <- .ebqf(tabulate(j[["code"]][dp == 1L], nj) - m[["e"]], st[["ch"]])
    if (q >= st[["q"]] - 1e-9 * (1 + st[["q"]])) hit <- hit + 1
  }
  (1 + hit) / (1 + nperm)
}

#' The table of the judges and the spread of their effects.
#' @noRd
.ebjtab <- function(lev, m, level) {
  n <- m[["n"]]
  r <- m[["o"]] / n
  z <- stats::qnorm(1 - (1 - level) / 2)
  mid <- r + z * z / (2 * n)
  half <- z * sqrt(r * (1 - r) / n + z * z / (4 * n * n))
  eff <- (m[["o"]] - m[["e"]]) / n
  v <- m[["vs"]] / (n * n)
  nj <- length(n)
  tau2 <- max(0, sum(eff * eff) / nj - sum(v) / nj)
  b <- rep(1, nj)
  pos <- v + tau2 > 0
  b[pos] <- v[pos] / (v[pos] + tau2)
  sh <- (1 - b) * eff
  list(
    tab = data.frame(judge = lev, n = n, d = m[["o"]], rate = r,
                     lo = (mid - half) / (1 + z * z / n),
                     hi = (mid + half) / (1 + z * z / n), exp = m[["e"]] / n,
                     eff = eff, se = sqrt(v), b = b,
                     shr = m[["e"]] / n + sh),
    spread = data.frame(tau2 = tau2, sdnet = sqrt(tau2),
                        sdraw = sqrt(sum(eff * eff) / nj),
                        range = max(eff) - min(eff),
                        rangeshr = max(sh) - min(sh))
  )
}

#' The gap between the two groups within each judge, and the test that it
#' is the same for all.
#' @noRd
.ebgap <- function(j, g, d) {
  nj <- length(j[["lev"]])
  c1 <- j[["code"]][g[["code"]] == 1L]
  c2 <- j[["code"]][g[["code"]] == 2L]
  n1 <- tabulate(c1, nj)
  n2 <- tabulate(c2, nj)
  r1 <- tabulate(c1[d[g[["code"]] == 1L] == 1L], nj) / n1
  r2 <- tabulate(c2[d[g[["code"]] == 2L] == 1L], nj) / n2
  r1[n1 == 0L] <- NA_real_
  r2[n2 == 0L] <- NA_real_
  vv <- r1 * (1 - r1) / n1 + r2 * (1 - r2) / n2
  gap <- r2 - r1
  ok <- !is.na(vv) & vv > 0
  list(tab = data.frame(judge = j[["lev"]], n1 = n1, n2 = n2, r1 = r1,
                        r2 = r2, gap = gap, se = sqrt(vv)),
       test = .ebhet(gap[ok], vv[ok]))
}

#' Cochran's heterogeneity statistic of estimates g of variances vv, the
#' between variance and the weighted mean.
#' @noRd
.ebhet <- function(g, vv) {
  k <- length(g)
  if (k < 1L) {
    return(data.frame(q = NA_real_, df = 0, p = NA_real_, tau2 = NA_real_,
                      pooled = NA_real_))
  }
  w <- 1 / vv
  sw <- sum(w)
  gb <- sum(w * g) / sw
  q <- sum(w * (g - gb) * (g - gb))
  df <- k - 1
  ok <- df > 0
  data.frame(q = if (ok) q else NA_real_, df = df,
             p = if (ok) stats::pchisq(q, df, lower.tail = FALSE) else
               NA_real_,
             tau2 = if (ok) max(0, (q - df) / (sw - sum(w * w) / sw)) else
               NA_real_,
             pooled = gb)
}
