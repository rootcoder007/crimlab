#' Concentration of crime across places, people or units
#'
#' How unequally a total is spread across units: the Gini coefficient and
#' the Lorenz curve, the share held by the top units, and what chance alone
#' would show. A few places holding most of the incidents, or a few people
#' most of the placements, is the law of crime concentration (Weisburd
#' 2015); with sparse counts much of the Gini comes from the units with no
#' events at all, and a Poisson process at the same mean already leaves
#' many units at zero (Bernasco and Steenbeek 2017).
#'
#' The Gini coefficient here is the population form
#' \deqn{G = 1 - \sum_i p_i (L_{i-1} + L_i)}{G = 1 - sum_i p_i (L_(i-1) +
#'   L_i)}
#' over the units in ascending order (\eqn{p_i} a unit's share of the
#' units, \eqn{L_i} the cumulative share of the total, \eqn{L_0 = 0}),
#' which for unit weights is \eqn{G = 2 \sum_i i\, x_{(i)} / (n T) - (n +
#' 1) / n}{G = 2 sum_i i x_(i) / (n T) - (n + 1) / n}, \eqn{x_{(i)}}{x_(i)}
#' the sorted counts and \eqn{T} their total. It splits exactly as
#' \eqn{G = z + (1 - z) G_+}{G = z + (1 - z) G+} (`zero` and `gpos`), the
#' share of units at zero plus the rest times the Gini of the units with
#' events; `gnull` is the same split at the share of
#' zeros a Poisson process at the observed mean leaves, `exp(-mean)`. The
#' variance over the mean (`disp`) is 1 for Poisson counts, and its excess
#' estimates the variance of the places' underlying rates (`ivar`). The
#' Gini of counts is at most `sqrt(vpop / 2) / mean` (`cvb`), so for
#' Poisson counts chance alone can produce a Gini up to `1 / sqrt(2 mean)`
#' (`nullb`); the simulated null gives its distribution. See
#' `proof("cconc")`.
#'
#' A high Gini says the events sit in few units; with few events per unit
#' it can come from chance alone, so read it beside `gnull` and the
#' simulated null before calling places "hot".
#'
#' Given the place of each event in order (`x` as labels), the counts are
#' per place, and `grow` follows the number of distinct places as events
#' accumulate against preferential allocation, where an event goes to a
#' new place with chance `M / (M + i)` (the Chinese restaurant process):
#' `mhat` is the `M` that matches the final count, `expd` the expected
#' curve, `lo` and `hi` its bounds, and `slope` the log-log slope over the
#' second half.
#'
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n} with counts \eqn{x_i}{x_i}
#' and multiplicities \eqn{w_i}{w_i} (1 without `w`), \eqn{W = \sum_i
#' w_i}{W = sum_i w_i} units in all, \eqn{T = \sum_i w_i x_i}{T = sum_i w_i
#' x_i}, mean \eqn{\bar x = T / W}{xbar = T / W}, variance \eqn{v =
#' \sum_i w_i (x_i - \bar x)^2 / (W - 1)}{v = sum_i w_i (x_i - xbar)^2 /
#' (W - 1)} (`var`), \eqn{v_p}{v_p} the same over \eqn{W}{W} (`vpop`),
#' `disp` \eqn{= v / \bar x}{= v / xbar}, `ivar` \eqn{= \max(v - \bar x,
#' 0)}{= max(v - xbar, 0)}, \eqn{z}{z} the share of units at 0. For
#' events in order, \eqn{K_m}{K_m} the distinct places among the first
#' \eqn{m}{m} events and \eqn{n}{n} the events.
#'
#' @section Algorithm:
#' The units are sorted by count (stable); the Gini by the Lorenz sum
#' above, the Lorenz curve one point per unit; the top share of fraction
#' \eqn{f}{f} is that of the largest \eqn{\lceil f W \rceil}{ceiling(f
#' W)} units, a unit of multiplicity \eqn{w}{w} counting as \eqn{w}{w}
#' units (the last one in part). The null: `nsim` vectors of
#' \eqn{W}{W} Poisson counts at \eqn{\bar x}{xbar} (inversion below a mean
#' of 10, Hormann's transformed rejection from 10) from the package's
#' generator at `seed`, and their Gini coefficients; `p` is \eqn{(1 + G) /
#' (1 + \mathrm{nsim})}{(1 + G) / (1 + nsim)}. Growth: \eqn{\hat M}{M_hat}
#' solves \eqn{\sum_{j=0}^{n-1} M / (M + j) = K_n}{sum_(j=0..n-1) M / (M +
#' j) = K_n} by bisection on the log scale (to a relative width of
#' \eqn{10^{-15}}{1e-15}; 0 when \eqn{K_n = 1}{K_n = 1}, infinite when
#' every event is at a new place); `expd` \eqn{= \sum_{j < m} \hat M /
#' (\hat M + j)}{= sum_(j < m) M / (M + j)} and the bounds \eqn{\hat M
#' \log(1 + m / \hat M)}{M log(1 + m / M)} and \eqn{1 + \hat M \log(1 +
#' (m - 1) / \hat M)}{1 + M log(1 + (m - 1) / M)} are those of the sum by
#' integrals (not a probability band); `slope` is the least-squares slope
#' of \eqn{\log K_m}{log K_m} on \eqn{\log m}{log m} over \eqn{m \ge n /
#' 2}{m >= n / 2}. Scaling: least squares of \eqn{\log x}{log x} on
#' \eqn{\log pop}{log pop} over the units with events, `se` the usual
#' standard error of the slope.
#'
#' @section Assumptions:
#' The Gini describes the counts, not the rates behind them: for that the
#' Poisson null (independent units with one common rate) is the reference,
#' and `ivar` assumes the counts are Poisson given the rates. The growth
#' model takes the events as exchangeable in time; the scaling fit
#' ignores the units with no events.
#'
#' @param x The count of each unit (numbers from 0 with a positive total),
#'   or the place of each event in the order they happened (labels: text or
#'   a factor).
#' @param w `NULL` (each count once), or a multiplicity for each count
#'   (positive numbers): a banded table of people by number of placements
#'   gives each band's count once with its number of people. Counts only.
#' @param by `NULL` (no groups), or a group for each unit (each event, for
#'   places): labels. The Gini is also given within each group.
#' @param fracs The top shares to report: shares from 0 to 1 of the units.
#'   Default `c(0.01, 0.05, 0.1, 0.25, 0.5)`.
#' @param pop `NULL` (no scaling fit), or the population of each unit
#'   (positive numbers; counts only): the urban-scaling exponent of the
#'   counts on the population is fitted, `log x = log pref + beta log pop`,
#'   over the units with events.
#' @param nsim The number of Poisson samples at the observed mean for the
#'   null distribution of the Gini (0 for none): a whole number, at most
#'   67108864 (2^26). It needs a whole number of units. Default `2000`.
#' @inheritParams agemix
#' @return An object of class `cconc`, a list: `stat`, a named vector
#'   (`units`, `total`, `mean`, `var`, `disp`, `ivar`, `isd`, `zero`,
#'   `znull`, `zgap`, `gini`, `gpos`, `gnull`, `vpop`, `cvb`, `nullb`);
#'   `top` (`frac`, `units`, `share`); `lorenz` (`pop`, `share`, from the
#'   origin); `null`, `NULL` or a named vector (`nsim`, `mean`, `q95`, `p`
#'   the share of simulated Gini coefficients at least the observed one
#'   with the observed counted in, and `excess` the observed minus the
#'   simulated mean); `by`, `NULL` or a data frame (`group`, `units`,
#'   `total`, `gini`, `NA` for a group without events); `scale`, `NULL` or a
#'   named vector (`beta`, `pref`, `se`, `r2`, `used`, the first four `NA`
#'   with fewer than three units with events); `grow`, `NULL` or a list
#'   (`mhat`, `slope`, `curve` with `i`, `dist`, `expd`, `lo`, `hi`); and
#'   `places`, the labels of the places (`NULL` for counts).
#' @references
#'   Weisburd, D. (2015). The law of crime concentration and the
#'   criminology of place. *Criminology*, 53(2), 133-157.
#'   \doi{10.1111/1745-9125.12070}
#'
#'   Bernasco, W. and Steenbeek, W. (2017). More places than crimes:
#'   implications for evaluating the law of crime concentration at place.
#'   *Journal of Quantitative Criminology*, 33(3), 451-467.
#'   \doi{10.1007/s10940-016-9324-7}
#'
#'   Bettencourt, L. M. A., Lobo, J., Helbing, D., Kuhnert, C. and West,
#'   G. B. (2007). Growth, innovation, scaling, and the pace of life in
#'   cities. *Proceedings of the National Academy of Sciences*, 104(17),
#'   7301-7306. \doi{10.1073/pnas.0610172104}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' n <- rnbinom(200, mu = 2, size = 0.4)
#' r <- cconc(n, nsim = 200, seed = 1)
#' r$stat[c("gini", "zero", "gpos", "gnull")]
#' r$top
#' # people by number of placements, from a banded table
#' cconc(c(1, 2, 4, 8), w = c(500, 120, 40, 9), nsim = 0)$stat["gini"]
#' # the place of each incident, in order
#' cconc(sample(letters[1:8], 60, TRUE, prob = 8:1), nsim = 0)$grow$mhat
#' @export
cconc <- function(
  x,
  w = NULL,
  by = NULL,
  fracs = c(0.01, 0.05, 0.1, 0.25, 0.5),
  pop = NULL,
  nsim = 2000,
  seed = NULL
) {
  r <- .Call(C_clab_r_cconc, x, w, by, fracs, pop, nsim, seed)
  structure(r, class = "cconc")
}

#' Tail index of a heavy-tailed count
#'
#' The exponent `alpha` of a power-law tail, \eqn{P(X = k)} proportional
#' to \eqn{k^{-\alpha}}{k^-alpha} above a threshold `xmin`, as when a few
#' people account for most repeat placements or most steps of an
#' offender's path are short and a few very long (Clauset, Shalizi and
#' Newman 2009). For counts the
#' maximum likelihood estimate of the discrete law is the default, its
#' normalising constant the Hurwitz zeta function
#' \eqn{\zeta(\alpha, x_{min})}{zeta(alpha, xmin)}; `approx = TRUE` gives
#' the closed form with \eqn{x_{min} - 1/2}{xmin - 1/2}, and `discrete =
#' FALSE` the continuous Hill estimator for measurements such as
#' distances. `ks` is the Kolmogorov-Smirnov distance between the tail and
#' the fitted law: an exponent is only as good as that fit. The values at
#' or below 0 are left out.
#'
#' With \eqn{x_1, \dots, x_n}{x_1, ..., x_n} the values at or above
#' \eqn{x_{min}}{xmin}: for counts \eqn{\hat\alpha}{alpha} maximises
#' \deqn{\ell(\alpha) = -n \log \zeta(\alpha, x_{min}) - \alpha \sum_i
#'   \log x_i}{l(alpha) = -n log zeta(alpha, xmin) - alpha sum log x}
#' on \eqn{[1.0001, 25]}, \eqn{\zeta(\alpha, x_{min}) = \sum_{k \ge 0} (k
#' + x_{min})^{-\alpha}}{zeta(alpha, xmin) = sum_k (k + xmin)^-alpha},
#' with standard error \eqn{1 / \sqrt{-\ell''(\hat\alpha)}}{1 /
#' sqrt(-l''(alpha))}, the second derivative taken by a central
#' difference of step \eqn{10^{-4}}{1e-4}. `approx = TRUE` gives
#' \eqn{\hat\alpha = 1 + n / \sum_i \log(x_i / (x_{min} - 1/2))}{alpha = 1
#' + n / sum log(x / (xmin - 1/2))} and `discrete = FALSE`
#' \eqn{\hat\alpha = 1 + n / \sum_i \log(x_i / x_{min})}{alpha = 1 + n /
#' sum log(x / xmin)} (Hill 1975), each with standard error
#' \eqn{(\hat\alpha - 1) / \sqrt n}{(alpha - 1) / sqrt(n)}. `ks` is
#' \eqn{\max_x |S(x) - P(x)|}{max |S(x) - P(x)|} over the tail values,
#' \eqn{S} the empirical and \eqn{P} the fitted distribution function of
#' the tail (Clauset, Shalizi and Newman 2009, section 3). With
#' `approx = TRUE` the count \eqn{k} carries the mass of the continuous law
#' on \eqn{[k - 1/2, k + 1/2]}{[k - 1/2, k + 1/2]}, so
#' \eqn{P(u) = 1 - ((u + 1/2) / (x_{min} - 1/2))^{1 - \hat\alpha}}{P(u) =
#' 1 - ((u + 1/2) / (xmin - 1/2))^(1 - alpha)} (Clauset, Shalizi and Newman
#' 2009, appendix B).
#'
#' @section Setting and notation:
#' The symbols above; \eqn{n}{n} the tail size (`ntl`), \eqn{\alpha}{alpha}
#' the exponent, \eqn{P(u)}{P(u)} the fitted distribution function of the
#' tail: \eqn{1 - \zeta(\alpha, u + 1) / \zeta(\alpha, x_{min})}{1 -
#' zeta(alpha, u + 1) / zeta(alpha, xmin)} for the discrete law, \eqn{1 -
#' (u / x_0)^{1 - \alpha}}{1 - (u / x0)^(1 - alpha)} for the closed forms,
#' \eqn{x_0 = x_{min} - 1/2}{x0 = xmin - 1/2} (`approx`) or \eqn{x_{min}}{xmin}
#' (`discrete = FALSE`).
#'
#' @section Algorithm:
#' Discrete: golden-section search of the negative log-likelihood on
#' \eqn{[1.0001, 25]}{[1.0001, 25]} until the bracket is below
#' \eqn{10^{-11}(1 + \alpha)}{1e-11 (1 + alpha)}; the Hurwitz zeta by
#' direct terms up to \eqn{q + N \ge \max(20, 2s)}{q + N >= max(20, 2 s)}
#' and the Euler-Maclaurin tail with ten Bernoulli terms; an estimate
#' within \eqn{10^{-3}}{1e-3} of either end is not `reliable`. The KS
#' distance is taken at each distinct tail value (for the continuous law
#' also just below it). Closed forms otherwise.
#'
#' @section Assumptions:
#' The tail above \eqn{x_{min}}{xmin} follows the power law and the values
#' are independent; the standard errors are asymptotic and understate the
#' uncertainty for small tails. `xmin` is taken as given (the default is a
#' rule of thumb, not the KS-minimising choice of Clauset et al.), and no
#' goodness-of-fit p-value is computed: `ks` alone does not test the law.
#'
#' @param x The values: numbers from 0.
#' @param xmin `NULL` (the 50th largest value, or the smallest when there
#'   are fewer than 50) or the threshold: one positive number.
#' @param discrete `TRUE` for counts, `FALSE` for measurements. Default `TRUE`.
#' @param approx `TRUE` for the closed form for counts instead of the
#'   maximum likelihood estimate. Default `FALSE`.
#' @param mintl The fewest tail values to fit to: a whole number (at least
#'   2 are always needed). Default `3`.
#' @return An object of class `hilltl`, a list: `alpha` and its standard
#'   error `se` (the observed information for the discrete estimate,
#'   `(alpha - 1) / sqrt(n)` otherwise; both `NA` when no fit is made),
#'   `xmin`, `ntl` (the tail size), `ks`, `reliable` (`TRUE` with 50 or more
#'   tail values and an estimate inside the search interval `[1.0001, 25]`)
#'   and `method`.
#' @references
#'   Clauset, A., Shalizi, C. R. and Newman, M. E. J. (2009). Power-law
#'   distributions in empirical data. *SIAM Review*, 51(4), 661-703.
#'   \doi{10.1137/070710111}
#'
#'   Hill, B. M. (1975). A simple general approach to inference about the
#'   tail of a distribution. *The Annals of Statistics*, 3(5), 1163-1174.
#'   \doi{10.1214/aos/1176343247}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' k <- floor(runif(400)^(-1 / 1.5))
#' hilltl(k, xmin = 1)
#' @export
hilltl <- function(x, xmin = NULL, discrete = TRUE, approx = FALSE, mintl = 3) {
  r <- .Call(C_clab_r_hilltl, x, xmin, discrete, approx, mintl)
  structure(r, class = "hilltl")
}

#' @export
print.cconc <- function(x, ...) {
  s <- x[["stat"]]
  cat(
    "cconc: ",
    format(s[["units"]]),
    " units, total ",
    format(s[["total"]]),
    "\n",
    sprintf(
      "Gini %.4f (zero share %.4f, Gini of the rest %.4f; Poisson null %.4f)\n",
      s[["gini"]],
      s[["zero"]],
      s[["gpos"]],
      s[["gnull"]]
    ),
    sep = ""
  )
  if (!is.null(x[["null"]])) {
    cat(sprintf(
      "simulated null: mean %.4f, 95%% point %.4f, p = %.4g\n",
      x[["null"]][["mean"]],
      x[["null"]][["q95"]],
      x[["null"]][["p"]]
    ))
  }
  print(x[["top"]], row.names = FALSE)
  invisible(x)
}

#' @export
print.hilltl <- function(x, ...) {
  cat(
    "hilltl: ",
    x[["method"]],
    "\n",
    sprintf(
      "alpha %.4g (se %.3g), xmin %s, %d tail values, KS %.3g%s\n",
      x[["alpha"]],
      x[["se"]],
      format(x[["xmin"]]),
      x[["ntl"]],
      x[["ks"]],
      if (x[["reliable"]]) "" else "; not reliable"
    ),
    sep = ""
  )
  invisible(x)
}
