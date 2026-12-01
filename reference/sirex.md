# Indirect standardisation: standardised ratios with shrinkage

The events observed in each group (an area, a police service) against
those expected from stratum rates, the standardised incidence ratio
(SIR) with its exact Poisson interval, funnel-plot limits for a ratio of
1 at its expected count, and the ratio shrunk towards the overall one by
the empirical Bayes estimate of Marshall (a gamma prior fitted by
moments), so that groups with little exposure are not ranked on noise.

## Usage

``` r
sirex(x, n, strat, grp, rates = NULL, level = 0.95)
```

## Arguments

- x:

  The events: numbers from 0; or a `clpre` list from
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md).

- n:

  The exposure of each row: positive numbers.

- strat:

  The stratum of each row: labels.

- grp:

  The group of each row: labels.

- rates:

  `NULL` for the stratum rates pooled over all groups, or the reference
  rate of each stratum: numbers from 0, named by stratum or in the order
  of the strata.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

## Value

An object of class `sirex`, a list: `sir`, a data frame (`group`, `obs`,
`expd`, `sir`, `lo`, `hi`, `eb` the shrunk ratio, `shr` the share of the
prior in it, `flo`, `fhi` the funnel limits, `out` `TRUE` outside them);
`prior`, the prior's mean and variance (a variance of 0 when the ratios
vary no more than chance, and then every `eb` is the mean); and `level`.

## Details

Expected counts found elsewhere (from another standard or an earlier
period) are taken as they are with one stratum and a rate of 1:
`sirex(obs, expd, rep(1,` `length(obs)), area, rates =` `1)` gives each
area's ratio, its exact interval, the funnel limits at its expected
count and the shrunk ratio.

With \\\rho_s\\ the rate of stratum \\s\\ (`rates`, or the events over
the exposure of the stratum pooled over every group), group \\g\\ has
the expected count \\E_g = \sum_s n\_{gs} \rho_s\\ and the ratio
\\\mathrm{SIR}\_g = O_g / E_g\\, \\O_g\\ its events. The exact interval
is Garwood's Poisson interval of \\O_g\\ over \\E_g\\; the funnel limits
are the \\\alpha/2\\ and \\1 - \alpha/2\\ quantiles of a Poisson count
of mean \\E_g\\ over \\E_g\\, and `out` marks a ratio outside them.
Marshall's moment estimates of the gamma prior are \$\$\mu =
\frac{\sum_g O_g}{\sum_g E_g}, \qquad \sigma^2 = \frac{\sum_g E_g
(\mathrm{SIR}\_g - \mu)^2}{\sum_g E_g} - \frac{\mu}{\bar E},\$\$ with
\\\bar E\\ the mean expected count; and, with \\a = \mu / \sigma^2\\ and
\\\nu = \mu^2 / \sigma^2\\, the shrunk ratio is \\(O_g + \nu) / (E_g +
a)\\, of which the share \\a / (E_g + a)\\ (`shr`) is the prior's. When
\\\sigma^2 \le 0\\ every shrunk ratio is \\\mu\\ and `shr` is 1.

Notation: \\O_g\\, \\E_g\\, \\n\_{gs}\\ and \\\rho_s\\ as above, \\G\\
groups, \\\bar E = G^{-1} \sum_g E_g\\. Algorithm: one pass for the
stratum rates and the expected counts, closed forms for the moment
estimates, gamma and Poisson quantiles for the intervals and limits; no
iteration. Assumptions: \\O_g\\ Poisson with mean \\\theta_g E_g\\, the
\\\theta_g\\ drawn from one gamma distribution (exchangeable groups),
the stratum rates taken as known (pooled rates are estimated from the
same data, which the intervals ignore).

A ratio above 1 or outside the funnel marks a group with more recorded
events than the strata predict; it is a reason to look, not a finding
about the group's conduct or about anyone in it.

Errors: `grp` missing; a group with an expected count of 0 (a stratum
rate of 0, or no exposure); `rates` negative or not matching the strata;
and the errors of
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for the counts and exposures.

The empirical Bayes ratio is a weighted mean of the observed ratio and
the prior mean: `proof("sirex")`.

## References

Marshall, R. J. (1991). Mapping disease and mortality rates using
empirical Bayes estimators. *Journal of the Royal Statistical Society,
Series C*, 40(2), 283-294.
[doi:10.2307/2347593](https://doi.org/10.2307/2347593)

Spiegelhalter, D. J. (2005). Funnel plots for comparing institutional
performance. *Statistics in Medicine*, 24(8), 1185-1202.
[doi:10.1002/sim.1970](https://doi.org/10.1002/sim.1970)

Breslow, N. E. and Day, N. E. (1987). *Statistical Methods in Cancer
Research, Volume II: The Design and Analysis of Cohort Studies*. IARC
Scientific Publications No. 82. International Agency for Research on
Cancer, Lyon. Chapter 2, standardised ratios.

## See also

[`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md),
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md).

## Examples

``` r
d <- data.frame(area = rep(c("N", "S", "E"), each = 2),
                age = rep(c("young", "old"), 3),
                x = c(12, 3, 30, 9, 4, 1),
                n = c(4000, 2000, 8000, 3000, 1500, 900))
sirex(d$x, d$n, d$age, d$area)
#> sirex: observed over expected, 95% intervals and funnel limits
#>  group obs      expd       sir        lo       hi eb shr       flo      fhi
#>      E   5  7.094162 0.7048049 0.2288482 1.644779  1   1 0.2819220 1.832493
#>      N  15 18.036409 0.8316511 0.4654688 1.371682  1   1 0.5544341 1.496972
#>      S  39 33.869429 1.1514809 0.8188155 1.574112  1   1 0.6790785 1.358157
#>    out
#>  FALSE
#>  FALSE
#>  FALSE
```
