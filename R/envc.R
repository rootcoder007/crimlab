#' LMDI decomposition of a count over the factors of a Kaya identity
#'
#' How much of a change in recorded environmental offences (pollution
#' cases, waste violations) between two years, or of a region's gap to a
#' reference region, is owed to each factor of an identity that multiplies
#' out to the count: the additive log-mean Divisia index (LMDI)
#' decomposition, temporal and spatial, as Duan et al. (2026, eqs 1-5,
#' pp. 8-9) apply it to crimes of polluting the environment in 30 Chinese
#' provinces, 2016-2023.
#'
#' The identity is built as a chain from the quantities `q_1, ..., q_m`
#' (the columns of `q`, in order): `y = (y / q_1) (q_1 / q_2)`
#' `... (q_{m-1} / q_m) q_m`, `m + 1` factors that multiply to `y` whatever the
#' quantities. Duan et al.'s eq 1 is the chain of population `P`, area
#' `S`, emissions `W`, GDP, population again and the unemployed `UN`:
#' `CPEs = CPER x PD x EIPA^-1 x` `PEI x EDL x UR^-1 x UN`, the case rate
#' per head, population density, area per unit of emission, emission per
#' unit of GDP, GDP per head, people per unemployed person and the
#' unemployed (see the example). The factor values themselves, the rates
#' of the identity, are returned in `fac`. In symbols,
#' \deqn{y = \prod_{j=1}^{m+1} f_j, \qquad f_1 = \frac{y}{q_1}, \ f_j =
#'   \frac{q_{j-1}}{q_j} \ (1 < j \le m), \ f_{m+1} = q_m.}{y = f_1 ...
#'   f_(m+1), f_1 = y / q_1, f_j = q_(j-1) / q_j, f_(m+1) = q_m.}
#'
#' With `type = "time"` the change of each unit between consecutive
#' periods \eqn{O} and \eqn{T} of `at` is (eqs 2-3)
#' \deqn{y_T - y_O = \sum_{j} L(y_T, y_O) \ln\frac{f_{jT}}{f_{jO}}, \qquad
#'   L(a, b) = \frac{a - b}{\ln a - \ln b}, \ L(a, a) = a,}{y_T - y_O =
#'   sum_j L(y_T, y_O) ln(f_jT / f_jO), L(a, b) = (a - b) / (ln a - ln b),
#'   L(a, a) = a,}
#' the \eqn{j}-th term being factor \eqn{j}'s contribution and
#' \eqn{L} the logarithmic mean (Ang 2005); a unit missing either period
#' is left out. A positive contribution says the change in that factor
#' pushed the count up; the identity is arithmetic, so a contribution is
#' an accounting share, not a causal effect of the factor. With `type =
#' "space"` each unit of
#' each period in `at` is set against a reference region of the same
#' period (eqs 4-5), the same sum with \eqn{y_T} and \eqn{f_{jT}}{f_jT} those
#' of the unit and \eqn{y_O} and \eqn{f_{jO}}{f_jO} those of the reference: with
#' `ref = "mean"`, the region whose count and
#' quantities are the means over the units present, so its count is the
#' average count Duan et al. benchmark against; with `ref = "gmean"`, the
#' geometric means. Duan et al. do not say how the reference region's
#' factors were formed; the arithmetic means of the quantities are this
#' function's reading of "the national average", and `"gmean"` the
#' alternative. The decomposition has no residual: the contributions add
#' up to `dy`.
#'
#' A zero count or quantity has no logarithm. With `zero = 0` (Duan et
#' al.'s "Null: no numerical value", figs 5-6) the rows it touches get
#' `NA` contributions; with `zero` positive, zeros are replaced by it
#' first. The contributions then depend on `zero`, and only slowly fade as
#' it shrinks (as one over its logarithm), so a replaced zero should be
#' reported as such.
#'
#' @section Environmental crime: The family treats offences against the
#'   environment as the outcome: where, when and why pollution offences,
#'   illegal waste disposal and trafficking, and safety crimes in
#'   extractive industries are recorded, and how enforcement behaves. Its
#'   tools are [lmdix()] (decomposition over a Kaya identity, Duan et al.
#'   2026), [fepnl()] (two-way fixed effects with an interaction and the
#'   checks Duan et al. report) and [pcdtst()] (cross-sectional dependence
#'   of a panel, Andreatta et al. 2023), [gmmpnl()] (difference and system
#'   GMM for dynamic panels, as Andreatta et al. fit them), [wsctst()]
#'   (Wooldridge's test of serial correlation) and [ccepnl()] (common
#'   correlated effects), with the package's spatial tests
#'   ([gmoran()], [gearc()], [lmorn()]) for the spatial checks Andreatta et
#'   al. run. Recorded counts are counts of detected, prosecuted or judged
#'   cases: Duan et al. count first-instance judgments, Andreatta et al.
#'   the violations verified by law enforcement and gathered by an NGO, and
#'   both say the counts carry enforcement as well as offending (Andreatta
#'   et al. write the observed rate as the true rate plus a measurement
#'   error that can move with enforcement, p. 1372). Safety crimes are
#'   "violations of law by employers that either do, or have the potential
#'   to, cause sudden death or injury as a result of work-related
#'   activities" (Tombs and Whyte, quoted by Pitoulis 2014, p. 2); they are
#'   mostly regulatory offences enforced by inspectorates rather than
#'   police, mostly end in guilty pleas and fines (p. 47), and the injuries
#'   behind them are under-reported (p. 3, note 1), so recorded counts
#'   understate them. None of the three sources specifies a model of
#'   recorded against true offences, and the family has none.
#' @section Setting and notation:
#' Units \eqn{i}{i}, periods \eqn{t}{t}, count \eqn{y_{it}}{y_it},
#' quantities \eqn{q_{1}, \dots, q_m}{q_1, ..., q_m} (the columns of `q`),
#' factors \eqn{f_j}{f_j} of the chain above; \eqn{O}{O} and \eqn{T}{T} the
#' two periods (or the reference and the unit); \eqn{L}{L} the
#' logarithmic mean.
#'
#' @section Algorithm:
#' The factors per row, then for each comparison the contributions
#' \eqn{L(y_T, y_O) \ln(f_{jT} / f_{jO})}{L(y_T, y_O) ln(f_jT / f_jO)}, zeros
#' handled by `zero`; the sum checked to equal \eqn{y_T - y_O}{y_T - y_O}.
#' Closed forms.
#'
#' @section Assumptions:
#' None statistical: an exact accounting identity. The split depends on
#' the order and choice of the quantities in the chain; another chain
#' gives other contributions for the same change.
#'
#' @param y The count of each row (a unit in a period): numbers from 0.
#' @param q The quantities of the chain, in order: a numeric matrix or
#'   data frame with one row per row of `y` and one column per quantity,
#'   numbers from 0; the column names name the factors.
#' @inheritParams didfe
#' @param time The period of each row: numbers; each unit at most once
#'   per period.
#' @param type `"time"` (change between periods) or `"space"` (gap to the
#'   reference region of each period). Default `"time"`.
#' @param at `NULL` or the periods to use, increasing: for `"time"`, the
#'   end points of consecutive intervals (default the first and last
#'   period; Duan et al. used 2016, 2018, 2020 and 2023); for `"space"`,
#'   the periods to decompose (default all).
#' @param ref `"mean"` or `"gmean"`: the reference region of `"space"`.
#'   Default `"mean"`.
#' @param zero `0` (rows with a zero get `NA`) or a positive number put in
#'   place of the zeros. Default `0`.
#' @param fnm `NULL` or the names of the `ncol(q) + 1` factors. `NULL`,
#'   the default, names them from the columns of `q`: `y/q1`, `q1/q2`,
#'   ..., `qm`.
#' @return An object of class `lmdix`, a list: `dec`, one row per unit and
#'   interval (`unit`, `from`, `to`, `y0`, `y1`, `dy`) or per unit and
#'   period (`unit`, `time`, `ref` the reference count, `y`, `dy`),
#'   followed by one column of contributions per factor; `fac`, the count
#'   and the factor values of every row (`unit`, `time`, `y`, one column
#'   per factor); `ref`, for `"space"`, the reference region's count and
#'   factors by period, else `NULL`; `factors`, the factor names; `type`;
#'   and `refkind` (`ref`: `"mean"` or `"gmean"`).
#' @references
#'   Duan, H., Nie, C., He, B., Chen, X., Duan, Z., Chen, S., Song, J. and
#'   Gao, Z. (2026). A multi-method framework for decoding the
#'   spatiotemporal patterns and driving factors of environmental
#'   pollution crimes in China. *Humanities and Social Sciences
#'   Communications*. \doi{10.1057/s41599-026-08766-9}
#'
#'   Ang, B. W. (2005). The LMDI approach to decomposition analysis: a
#'   practical guide. *Energy Policy*, 33(7), 867-871.
#'   \doi{10.1016/j.enpol.2003.10.010}
#'
#'   Andreatta, D., Favarin, S., Lisciandra, M. and Millemaci, E. (2023).
#'   Digging into waste: an analysis of waste crime in the Italian
#'   provinces. *Regional Studies*, 57(7), 1367-1379.
#'   \doi{10.1080/00343404.2022.2135697}
#'
#'   Pitoulis, T. T. (2014). *Bloody Oil: A Critical Discourse Analysis of
#'   Safety Crimes in the Alberta Oil and Gas Industry*. MA thesis in
#'   criminology, University of Ottawa.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # six provinces over four years: cases, population (millions), area
#' # (1000 km2), emissions (1000 t), GDP (billions) and the unemployed
#' # (millions), simulated
#' set.seed(1)
#' d <- expand.grid(year = c(2016, 2018, 2020, 2023), prov = LETTERS[1:6])
#' i <- match(d$prov, LETTERS)
#' d$P <- 10 * i * (1 + 0.01 * (d$year - 2016))
#' d$S <- 50 + 20 * i
#' d$W <- 30 * i * (1 - 0.03 * (d$year - 2016))
#' d$GDP <- 40 * i * (1 + 0.05 * (d$year - 2016))
#' d$UN <- 0.3 * i * (1 + 0.02 * (d$year - 2016))
#' d$cases <- rpois(24, 2 * i + 8 * (d$year == 2018))
#' q <- d[c("P", "S", "W", "GDP", "P", "UN")]
#' f <- c("CPER", "PD", "EIPA^-1", "PEI", "EDL", "UR^-1", "UN")
#' r <- lmdix(d$cases, q, d$prov, d$year, at = c(2016, 2018, 2020, 2023),
#'            fnm = f)
#' r
#' # the gap of each province to the average province, by year
#' lmdix(d$cases, q, d$prov, d$year, type = "space", fnm = f)$dec
#' @export
lmdix <- function(y, q, unit, time, type = "time", at = NULL, ref = "mean",
                  zero = 0, fnm = NULL) {
  if (is.data.frame(q)) q <- as.matrix(q)
  .Call(C_clab_r_lmdix, y, q, unit, time, type, at, ref, zero, fnm)
}

#' @export
print.lmdix <- function(x, ...) {
  d <- x[["dec"]]
  f <- x[["factors"]]
  cat("lmdix: ", x[["type"]], " decomposition, ", nrow(d), " rows, ",
      length(f), " factors\n", sep = "")
  tot <- colSums(d[c("dy", f)], na.rm = TRUE)
  cat("contributions summed over the rows decomposed:\n")
  print(tot)
  invisible(x)
}

#' @rdname lmdix
#' @param x An `lmdix` result.
#' @param ... Passed to the base-graphics call.
#' @inheritParams plotlrnz
#' @param units `NULL` (every unit) or the units whose rows are summed.
#' @details The plot draws the contribution of each factor summed over the
#'   rows (of `units`), as horizontal bars, and returns those sums.
#' @export
plot.lmdix <- function(x, ..., main = NULL, col = NULL, pal = NULL,
                       units = NULL) {
  .pck(x, "lmdix", c("dec", "factors"))
  d <- x$dec
  if (!is.null(units)) d <- d[d$unit %in% units, , drop = FALSE]
  v <- colSums(d[x$factors], na.rm = TRUE)
  .pbars(unname(v), names(v), .pmain(main, "LMDI contributions"),
         "Contribution to the change in the count", col, pal, ref = 0, ...)
}

#' Two-way fixed effects with an interaction, for counts of offences
#'
#' The regression Duan et al. (2026, eqs 6-8, pp. 9-11) use to check the
#' drivers of recorded pollution crimes: the count on continuous drivers
#' and the product of two of them, with unit and period fixed effects,
#' errors clustered by unit, standardised coefficients, variance inflation
#' factors, the simple slopes of one driver at values of the other (p.
#' 23), and the Jarque-Bera test of the residuals (p. 25).
#'
#' The model is
#' \deqn{y_{it} = \sum_j b_j x_{itj} + a_i + m_t + e_{it}}{y_it = sum_j b_j
#'   x_itj + a_i + m_t + e_it}
#' (\eqn{a_i} the unit and \eqn{m_t} the period effects), fitted by least
#' squares after the within transformation (the kernel of [didfe()], so an
#' unbalanced panel is fine); with `int = c("a", "b")` the column `a:b`,
#' the product of `a` and `b`, is added to `x`. The variance is CR1 by
#' `clus` (`G / (G - 1) (n - 1) / (n - K)` times the sandwich, as in
#' [didfe()]); `ssc = "none"` drops the factor. Duan et al. fitted the
#' model with the 'linearmodels' PanelOLS estimator clustered by province
#' and do not state its small-sample factor. Tests and intervals use
#' Student's t on `G - 1` degrees of freedom.
#'
#' `beta` is the standardised coefficient `b SD_x / SD_y` of Duan et al.'s
#' step 4 (p. 11), with the standard deviations of the columns as given
#' (the interaction column for its term). `vif` is the variance
#' inflation factor `1 / (1 - R2_j)` of each column of `x` (with the
#' interaction) regressed on a constant and the others over the rows used;
#' Duan et al. drop drivers with a VIF above 10 before the fit (p. 10) and
#' do not say whether their VIFs were pooled, as here, or within. The
#' simple slope of `int[1]` at a value `m` of `int[2]` is `b_a + b_ab m`
#' with variance `V_aa + m^2 V_ab,ab + 2 m V_a,ab`; by default at the mean
#' and the mean plus and minus one standard deviation of `int[2]`, Duan et
#' al.'s points. `r2` is `1 - RSS / TSS` of the full model (unit and period
#' effects counted as fitted), `r2w` the within R-squared. The Jarque-Bera
#' statistic is `n / 6 (S^2 + (K - 3)^2 / 4)` of the residuals, with
#' moments divided by `n`, on two degrees of freedom (Jarque and Bera
#' 1980). In symbols, with \eqn{m} the value of `int[2]` and \eqn{V} the
#' coefficients' variance,
#' \deqn{\beta_j = b_j \frac{s_{x_j}}{s_y}, \quad VIF_j = \frac{1}{1 -
#'   R_j^2}, \quad \mbox{slope}(m) = b_a + b_{ab} m, \quad se^2 = V_{aa} +
#'   m^2 V_{ab,ab} + 2 m V_{a,ab},}{beta_j = b_j s_xj / s_y, VIF_j = 1 / (1
#'   - R2_j), slope(m) = b_a + b_ab m, se^2 = V_aa + m^2 V_ab,ab + 2 m
#'   V_a,ab,}
#' \deqn{JB = \frac{n}{6}\Big(S^2 + \frac{(K - 3)^2}{4}\Big), \qquad S =
#'   \frac{m_3}{m_2^{3/2}}, \ K = \frac{m_4}{m_2^2},}{JB = n / 6 (S^2 + (K
#'   - 3)^2 / 4), S = m3 / m2^(3/2), K = m4 / m2^2,}
#' \eqn{m_r} the \eqn{r}-th central moment of the residuals (divisor
#' \eqn{n}); `p` is \eqn{\exp(-JB/2)}{exp(-JB / 2)}, the chi-squared tail
#' on 2 degrees of freedom. A simple slope says how much the count moves
#' per unit of `int[1]` where `int[2]` is \eqn{m}; with a linear model of
#' a count, fitted values can fall below 0.
#'
#' Duan et al.'s model is linear in a count. For a Poisson or negative
#' binomial model with the same effects see [didfe()] (binary treatment)
#' and [cntreg()]; Andreatta et al. (2023) fit a dynamic panel of the
#' logged rate by system GMM, as [gmmpnl()] does. Melhim (2026) fits the
#' annual crime rate of ten US states (2000-2022) on PM2.5, poverty and
#' unemployment by pooled least squares and then with state and year fixed
#' effects and errors clustered by state, the model here without `int`;
#' the estimate changes from insignificant to positive once the state
#' effects enter.
#'
#' @inheritParams lmdix
#' @inheritParams ppmlfe
#' @section Setting and notation:
#' Units \eqn{i}{i}, periods \eqn{t}{t}, regressors \eqn{x_{itj}}{x_itj}
#' (with the product of `int`), clusters \eqn{g = 1, \dots, G}{g = 1, ...,
#' G}, \eqn{n}{n} rows, \eqn{K}{K} as in [didfe()]; \eqn{R^2_j}{R2_j} of
#' column \eqn{j}{j} on the others (with a constant).
#'
#' @section Algorithm:
#' The within fit and CR1 of [didfe()], then the standardised
#' coefficients, the variance inflation factors by least squares of each
#' column on the others, the simple slopes and their variances, and the
#' Jarque-Bera statistic of the residuals,
#' \eqn{JB = n (S^2 / 6 + (K_u - 3)^2 / 24)}{JB = n (S^2 / 6 + (Ku - 3)^2 /
#' 24)} with the moment skewness and kurtosis, against \eqn{\chi^2_2}{chi2_2}.
#'
#' @section Assumptions:
#' Strict exogeneity of the regressors given the effects, a linear
#' model with common slopes, independent clusters (many of them). The
#' standardised coefficients and VIFs describe the sample.
#'
#' @param y The outcome of each row: finite numbers.
#' @param x The drivers: a numeric matrix or data frame, one row per row
#'   of `y` (or one vector); column names name the terms. For `plot()`, a
#'   `fepnl` result.
#' @param int `NULL` or the names of two columns of `x` whose product is
#'   added: the slopes are those of the first at values of the second.
#' @param clus `NULL` (cluster by unit) or the cluster of each row
#'   (labels).
#' @param at `NULL` or the values of `int[2]` for the simple slopes.
#' @param ssc `"cr1"` or `"none"`: the small-sample factor of the
#'   variance. Default `"cr1"`.
#' @return An object of class `fepnl`, a list: `coef`, one row per term
#'   (`term`, `est`, `se`, `lo`, `hi`, `t`, `p`, `beta`, `vif`); `slopes`
#'   (`at`, `slope`, `se`, `lo`, `hi`, `t`, `p`), `NULL` without `int`;
#'   `fit`, one row: `n`, `units`, `periods`, `ncl` (`G`), `k` (`K`), `r2`,
#'   `r2w`, `rss`; `jb`, a named vector `skew`, `kurt`, `jb`, `p`; `vcov`;
#'   `resid`, the residuals in the order of the rows; `ssc`; and `level`.
#' @references
#'   Duan, H., Nie, C., He, B., Chen, X., Duan, Z., Chen, S., Song, J. and
#'   Gao, Z. (2026). A multi-method framework for decoding the
#'   spatiotemporal patterns and driving factors of environmental
#'   pollution crimes in China. *Humanities and Social Sciences
#'   Communications*. \doi{10.1057/s41599-026-08766-9}
#'
#'   Andreatta, D., Favarin, S., Lisciandra, M. and Millemaci, E. (2023).
#'   Digging into waste: an analysis of waste crime in the Italian
#'   provinces. *Regional Studies*, 57(7), 1367-1379.
#'   \doi{10.1080/00343404.2022.2135697}
#'
#'   Melhim, S. (2026). From air quality to public safety: rethinking crime
#'   dynamics and social costs of pollution in the United States. *Journal
#'   of Environmental Health*, 89(3), 18-25. \doi{10.70387/001c.171786}
#'
#'   Jarque, C. M. and Bera, A. K. (1980). Efficient tests for normality,
#'   homoscedasticity and serial independence of regression residuals.
#'   *Economics Letters*, 6(3), 255-259.
#'   \doi{10.1016/0165-1765(80)90024-5}
#' @seealso [didfe()], [cntreg()], [pcdtst()], [gmmpnl()], [olsdx()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 30 provinces over 8 years: cases on the case rate, the unemployment
#' # rate and their product, simulated
#' set.seed(2)
#' d <- expand.grid(year = 2016:2023, prov = paste0("p", 1:30))
#' d$cper <- runif(240, 0.005, 0.04)
#' d$ur <- runif(240, 0.01, 0.03)
#' d$eipa <- rnorm(240, 5)
#' d$cases <- 50 + 9000 * d$cper + 1500 * d$ur - 4e5 * d$cper * d$ur +
#'   rnorm(240, sd = 5)
#' r <- fepnl(d$cases, d[c("cper", "eipa", "ur")], d$prov, d$year,
#'            int = c("cper", "ur"))
#' r
#' r$slopes
#' @export
fepnl <- function(y, x, unit, time, int = NULL, clus = NULL, at = NULL,
                  ssc = "cr1", level = 0.95) {
  if (is.data.frame(x)) x <- as.matrix(x)
  .Call(C_clab_r_fepnl, y, x, unit, time, int, clus, at, ssc, level)
}

#' @export
print.fepnl <- function(x, ...) {
  f <- x[["fit"]]
  cat("fepnl: ", f[["n"]], " rows, ", f[["units"]], " units, ",
      f[["periods"]], " periods, ", f[["ncl"]], " clusters, R2 ",
      format(f[["r2"]], digits = 4), ", within R2 ",
      format(f[["r2w"]], digits = 4), "\n", sep = "")
  print(x[["coef"]], row.names = FALSE)
  if (!is.null(x[["slopes"]])) {
    cat("simple slopes:\n")
    print(x[["slopes"]], row.names = FALSE)
  }
  j <- x[["jb"]]
  cat("Jarque-Bera of the residuals ", format(j[["jb"]], digits = 4),
      ", p ", format(j[["p"]], digits = 4), "\n", sep = "")
  invisible(x)
}

#' @rdname fepnl
#' @inheritParams plotlrnz
#' @details The plot draws the coefficients with their intervals and, with
#'   an interaction, the simple slopes at each value of the moderator; it
#'   returns what it drew.
#' @export
plot.fepnl <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "fepnl", "coef")
  op <- .ppanels(if (is.null(x$slopes)) 1L else 2L)
  on.exit(graphics::par(op), add = TRUE)
  r <- x$coef
  out <- list(coef = .pdots(r$term, r$est, r$lo, r$hi,
                            .pmain(main, "Two-way fixed-effects estimates"),
                            "Coefficient", col, pal, ref = 0, ...))
  s <- x$slopes
  if (!is.null(s)) {
    out$slopes <- .pdots(paste("at", format(s$at, digits = 3)), s$slope,
                         s$lo, s$hi, "Simple slopes", "Slope", col, pal,
                         ref = 0, ...)
  }
  invisible(out)
}

#' Pesaran's CD test of cross-sectional dependence in a panel
#'
#' Whether the residuals (or any variable) of a unit-by-period panel move
#' together across units, the test Andreatta et al. (2023, p. 1376) run on
#' the residuals of their waste-crime models before deciding a spatial
#' model is not needed. For each pair of units the correlation `rho_ab` of
#' their values over the `T_ab` periods they share, about the means over
#' those periods;
#' \deqn{CD = \frac{1}{\sqrt{m}} \sum_{a < b} \sqrt{T_{ab}} \,
#'   \hat\rho_{ab}}{CD = sum_(a < b) sqrt(T_ab) rho_ab / sqrt(m)}
#' over the \eqn{m} pairs, which for a balanced panel of \eqn{N} units
#' and \eqn{T} periods is \eqn{\sqrt{2T / (N (N - 1))} \sum
#' \hat\rho_{ab}}{sqrt(2 T / (N (N - 1))) sum rho_ab}, standard normal
#' under no dependence (Pesaran 2021). A large \eqn{|CD|}{|CD|} says the units
#' move together (a common shock, a spatial spill-over); positive and
#' negative correlations can cancel in \eqn{CD}, which `absrho` shows. Pairs
#' that share fewer than two periods, or along which a
#' unit does not vary, are left out. This is the statistic of
#' `plm::pcdtest(test = "cd")`. For dependence between neighbours rather
#' than across all pairs, use [gmoran()] on each period's residuals, as
#' Andreatta et al. also do.
#'
#' @section Setting and notation:
#' Units \eqn{a, b}{a, b}, \eqn{T_{ab}}{T_ab} the periods both have,
#' \eqn{\hat\rho_{ab}}{rho_ab} the correlation over them (about the means
#' over those periods), \eqn{m}{m} the pairs used; \eqn{H_0}{H0}: no
#' cross-sectional dependence.
#'
#' @section Algorithm:
#' All pairs: the shared periods, the correlation, the sum above;
#' \eqn{p = 2 \Phi(-|CD|)}{p = 2 Phi(-|CD|)} and `absrho` the mean of
#' \eqn{|\hat\rho_{ab}|}{|rho_ab|}. \eqn{O(N^2 T)}{O(N^2 T)}.
#'
#' @section Assumptions:
#' The normal reference is asymptotic in \eqn{N}{N} and \eqn{T}{T} and
#' assumes the values have mean zero within units (residuals of a model
#' with unit effects); it has low power against dependence whose
#' correlations average to zero.
#'
#' @param x The values of each row: finite numbers (residuals of a panel
#'   model, typically).
#' @inheritParams lmdix
#' @return A named numeric vector: `cd`, `p` (two-sided normal), `rho` and
#'   `absrho` (the mean correlation and the mean absolute correlation of
#'   the pairs), `pairs` (`m`), `units` and `periods`.
#' @references
#'   Andreatta, D., Favarin, S., Lisciandra, M. and Millemaci, E. (2023).
#'   Digging into waste: an analysis of waste crime in the Italian
#'   provinces. *Regional Studies*, 57(7), 1367-1379.
#'   \doi{10.1080/00343404.2022.2135697}
#'
#'   Pesaran, M. H. (2021). General diagnostic tests for cross-sectional
#'   dependence in panels. *Empirical Economics*, 60(1), 13-50.
#'   \doi{10.1007/s00181-020-01875-7}
#' @seealso [fepnl()], [gmoran()], [gmmpnl()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' d <- expand.grid(year = 2009:2017, prov = paste0("p", 1:20))
#' common <- rnorm(9)
#' d$e <- rnorm(180) + 0.8 * common[d$year - 2008]
#' pcdtst(d$e, d$prov, d$year)
#' # the residuals of a two-way fit
#' d$x <- rnorm(180)
#' d$y <- d$x + d$e
#' pcdtst(fepnl(d$y, d$x, d$prov, d$year)$resid, d$prov, d$year)
#' @export
pcdtst <- function(x, unit, time) {
  .Call(C_clab_r_pcdtst, x, unit, time)
}

#' Least squares with regression diagnostics and predictions
#'
#' The multiple regression that Algahtany, Kumar and Barclay (2022) fit to
#' monthly counts of each kind of offence in two regions, with the mean
#' temperature, the mean relative humidity and the days of haze in the
#' month as predictors, together with the checks they report before
#' reading it: standardised coefficients, the tolerance and variance
#' inflation of each predictor and the correlations among them, the
#' Durbin-Watson statistic of the residuals, each row's leverage,
#' studentised residuals and Cook's distance, and the expected count, with
#' its standard error and interval, for a month of given weather.
#'
#' The fit is ordinary least squares of `y` on a constant (with `int`) and
#' the columns of `x`; tests and intervals use Student's t on `n - k`
#' degrees of freedom, `k` the coefficients. `beta` is `b sd(x) / sd(y)`;
#' `vif` is `1 / (1 - R2_j)`, `R2_j` that of column `j` regressed on a
#' constant and the other columns, and `tol` its inverse. `dw` is the sum
#' of the squared differences of successive residuals over their sum of
#' squares, taken in the order of the rows: give the months in time order.
#' In `cases`, `zres` is the residual over `s`, `sres` the internally and
#' `tres` the externally studentised residual, `hat` the leverage `h` and
#' `cook` Cook's distance `sres^2 h / (k (1 - h))`: the values of
#' [stats::rstandard()], [stats::rstudent()], [stats::hatvalues()] and
#' [stats::cooks.distance()]. Without the constant, `r2` and `f` are about
#' 0, as [stats::summary.lm()] has them. In symbols, with \eqn{e_i} the
#' residuals, \eqn{s^2 = \sum e_i^2 / (n - k)}{s^2 = sum e_i^2 / (n - k)},
#' \eqn{h_i} the leverage
#' and \eqn{X} the design,
#' \deqn{dw = \frac{\sum_{i=2}^{n} (e_i - e_{i-1})^2}{\sum_{i=1}^{n} e_i^2},
#'   \qquad r_i = \frac{e_i}{s \sqrt{1 - h_i}}, \qquad D_i = \frac{r_i^2
#'   h_i}{k (1 - h_i)},}{dw = sum_(i>1) (e_i - e_(i-1))^2 / sum e_i^2, r_i =
#'   e_i / (s sqrt(1 - h_i)), D_i = r_i^2 h_i / (k (1 - h_i)),}
#' \eqn{r_i} the `sres` (Durbin and Watson 1950; Cook 1977). A `dw` near
#' 2 says no first-order serial correlation; well below 2, positive
#' correlation, which makes the standard errors too small.
#'
#' At each point of `at` (a row of predictor values), `fit` is the fitted
#' value and `se` the standard error of the mean of rows with those values
#' (`pred = "mean"`: the estimate the paper gives, with its interval, for a
#' month of 35 degrees, 74 per cent humidity and 25 days of haze), or of
#' one new row (`pred = "new"`, which adds the residual variance: a
#' prediction interval): with \eqn{x_0} the point (and 1 for the
#' constant), \eqn{\hat y_0 = x_0'\hat b}{fit = x0'b} and
#' \eqn{se = s \sqrt{x_0'(X'X)^{-1}x_0}}{se = s sqrt(x0'(X'X)^-1 x0)}, or
#' \eqn{s \sqrt{1 + x_0'(X'X)^{-1}x_0}}{s sqrt(1 + x0'(X'X)^-1 x0)} for a
#' new row, the interval \eqn{\hat y_0 \pm t_{n-k} \, se}{fit +- t se}.
#' A weather-crime association in monthly counts is an association
#' across months, not the effect of a hot day on any person.
#'
#' The paper's cut-offs are the arguments of `print()`, which counts the
#' rows and predictors beyond them: Cook's distance above 1, leverage from
#' 0.2 to 0.5 and above 0.5, correlations between predictors above 0.7 and
#' a variance inflation above 10 (a tolerance below 0.1). Its checks of
#' normality are plots of the standardised residuals, `cases$zres`, as
#' [stats::qqnorm()] draws them.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} in their given order,
#' design \eqn{X}{X} with \eqn{k}{k} columns (the constant first with
#' `int`), residuals \eqn{e_i}{e_i}, leverages \eqn{h_i}{h_i}, the symbols
#' above; \eqn{t_{n-k}}{t_(n-k)} the Student quantile at
#' \eqn{(1 + \mathrm{level}) / 2}{(1 + level) / 2}.
#'
#' @section Algorithm:
#' Least squares by a QR decomposition, then the diagnostics in closed
#' form and, at each point of `at`, \eqn{\mathrm{se} = s \sqrt{x_0'(X'X)^{-1}
#' x_0}}{se = s sqrt(x0' (X'X)^-1 x0)} (plus \eqn{s^2}{s^2} under the root
#' for `"new"`) and the interval \eqn{\hat y_0 \pm t_{n-k}\, \mathrm{se}}{fit
#' +- t se}.
#'
#' @section Assumptions:
#' The classical linear model: errors with mean 0, constant variance,
#' uncorrelated (the Durbin-Watson statistic checks first-order serial
#' correlation in row order) and, for exact t intervals, normal.
#'
#' @param y The outcome of each row (a monthly count of offences, say):
#'   finite numbers, not all equal.
#' @param x The predictors: a numeric matrix or data frame, one row per
#'   value of `y` (or one vector); column names name the terms. For
#'   `print()`, an `olsdx` result.
#' @param at `NULL`, or the points at which to predict: a numeric matrix or
#'   data frame with the columns of `x` in their order, one row per point,
#'   or one point as a vector.
#' @param int `TRUE` (default) for a constant in the model.
#' @param pred `"mean"` (default) for the interval of the mean at each
#'   point, `"new"` for that of one new row.
#' @inheritParams freqtbl
#' @inheritParams dktflw
#' @param cook The Cook's distance above which `print()` counts a row
#'   (default 1).
#' @param lev Two leverages: `print()` counts the rows between them and
#'   those above the second (default `c(0.2, 0.5)`).
#' @param r The absolute correlation above which `print()` counts a pair of
#'   predictors (default 0.7).
#' @param vif The variance inflation factor above which `print()` counts a
#'   predictor (default 10).
#' @return An object of class `olsdx`, a list: `coef`, one row per term
#'   (`term`, `est`, `se`, `t`, `p`, `lo`, `hi`, `beta`, `tol`, `vif`, the
#'   last three `NA` for the constant); `fit`, one row (`n`, `k`, `r` the
#'   multiple correlation, `r2`, `adjr2`, `sigma`, `f`, `df1`, `df2`, `p`
#'   the F test's, `dw`, `rss`); `cases`, one row per value of `y` (`fit`,
#'   `resid`, `zres`, `sres`, `tres`, `hat`, `cook`); `cor`, the
#'   correlations of the columns of `x`; `vcov`, the variance of the
#'   coefficients; `pred`, `NULL` without `at`, else one row per point
#'   (`fit`, `se`, `lo`, `hi`); `int`, `ptype` (`pred`) and `level`.
#'   `print()` returns `x` invisibly.
#' @references
#'   Algahtany, M., Kumar, L. and Barclay, E. (2022). A tested method for
#'   assessing and predicting weather-crime associations. *Environmental
#'   Science and Pollution Research*, 29(49), 75013-75030.
#'   \doi{10.1007/s11356-022-20440-6}
#'
#'   Durbin, J. and Watson, G. S. (1950). Testing for serial correlation in
#'   least squares regression. I. *Biometrika*, 37(3-4), 409-428.
#'   \doi{10.1093/biomet/37.3-4.409}
#'
#'   Cook, R. D. (1977). Detection of influential observation in linear
#'   regression. *Technometrics*, 19(1), 15-18.
#'   \doi{10.1080/00401706.1977.10489493}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 84 months of weather and assaults, simulated
#' set.seed(4)
#' w <- data.frame(temp = rnorm(84, 26, 8), hum = runif(84, 10, 60),
#'                 haze = rpois(84, 15))
#' assault <- 5 + 0.7 * w$temp + 0.15 * w$hum + 0.35 * w$haze +
#'   rnorm(84, sd = 4)
#' r <- olsdx(assault, w, at = c(temp = 35, hum = 74, haze = 25))
#' r
#' r$pred
#' # one new month rather than the mean of such months
#' olsdx(assault, w, at = c(temp = 35, hum = 74, haze = 25),
#'       pred = "new")$pred
#' # a stricter count of influential rows
#' print(r, cook = 4 / 84)
#' @export
olsdx <- function(y, x, at = NULL, int = TRUE, pred = "mean", level = 0.95) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.data.frame(at)) at <- as.matrix(at)
  if (is.numeric(at) && is.null(dim(at))) {
    at <- matrix(at, 1L, dimnames = list(NULL, names(at)))
  }
  .Call(C_clab_r_olsdx, y, x, at, int, pred, level)
}

#' @rdname olsdx
#' @export
print.olsdx <- function(x, cook = 1, lev = c(0.2, 0.5), r = 0.7, vif = 10,
                        ...) {
  .oxpchk(cook, lev, r, vif)
  f <- x[["fit"]]
  cat("olsdx: ", f[["n"]], " rows, ", f[["k"]], " coefficients, R2 ",
      format(f[["r2"]], digits = 4), ", adjusted ",
      format(f[["adjr2"]], digits = 4), "\nF ", format(f[["f"]], digits = 4),
      " on ", f[["df1"]], " and ", f[["df2"]], " df, p = ",
      format(f[["p"]], digits = 3), "; Durbin-Watson ",
      format(f[["dw"]], digits = 4), "\n", sep = "")
  print(x[["coef"]], row.names = FALSE)
  h <- x[["cases"]][["hat"]]
  cm <- abs(x[["cor"]][upper.tri(x[["cor"]])])
  cat("rows with Cook's distance above ", format(cook), ": ",
      sum(x[["cases"]][["cook"]] > cook, na.rm = TRUE), "; leverage from ",
      format(lev[1L]), " to ", format(lev[2L]), ": ",
      sum(h >= lev[1L] & h <= lev[2L]), ", above: ", sum(h > lev[2L]),
      "\npairs of predictors correlated above ", format(r), ": ",
      sum(cm > r, na.rm = TRUE), "; predictors with VIF above ",
      format(vif), ": ", sum(x[["coef"]][["vif"]] > vif, na.rm = TRUE), "\n",
      sep = "")
  if (!is.null(x[["pred"]])) {
    cat(if (x[["ptype"]] == "new") "new rows" else "means", " at `at`:\n",
        sep = "")
    print(x[["pred"]], row.names = FALSE)
  }
  invisible(x)
}

#' The thresholds of print.olsdx(): one finite number each, lev two
#' increasing.
#' @noRd
.oxpchk <- function(cook, lev, r, vif) {
  ok <- function(v, k) is.numeric(v) && length(v) == k && all(is.finite(v))
  if (!ok(cook, 1L) || !ok(lev, 2L) || !ok(r, 1L) || !ok(vif, 1L) ||
        lev[1L] > lev[2L]) {
    stop("print.olsdx: `cook`, `r` and `vif` must be one number each and ",
         "`lev` two increasing numbers.", call. = FALSE)
  }
}
