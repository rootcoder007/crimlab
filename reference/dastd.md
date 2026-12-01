# Directly standardised rates

The rate each group would have with the stratum make-up (age bands, say)
of a standard population: the sum over strata of the standard's weights
times the group's stratum rates. The interval is Fay and Feuer's gamma
interval; the ratio of two standardised rates has a log-normal interval
and their difference a normal one. Use it to compare groups whose
make-up differs (an older population, say); the standardised rate is a
summary for comparison, not a rate any group observed.

## Usage

``` r
dastd(x, n, strat, grp = NULL, std, ref = NULL, per = 1, level = 0.95)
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

  `NULL` (one group) or the group of each row: labels. Each group has
  one row per stratum.

- std:

  The standard population (or weights) of each stratum: numbers from 0
  with a positive sum, named by stratum or in the order of the strata (a
  factor's levels, or the sorted labels).

- ref:

  The reference group: a label or a position; the first group by
  default. Only with `grp`.

- per:

  The rates and differences are given per `per` units of `n` (1e5 for
  rates per 100,000, 100 for percentages): one positive number. Default
  1.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

## Value

An object of class `dastd`, a list: `rates` (`group`, `x` the events,
`rate`, `lo`, `hi`, `var` the variance of the rate), `cmp` (one row per
group but the reference: `group`, `ratio`, `lo`, `hi`, `diff`, `dlo`,
`dhi`), `ref`, `per` and `level`.

## Details

With \\w_s\\ the standard's weight of stratum \\s\\ over the sum of the
weights, and \\x\_{gs}\\ and \\n\_{gs}\\ the events and exposure of
group \\g\\ in it, the rate and its variance are \$\$y_g = \sum_s
\frac{w_s}{n\_{gs}} x\_{gs}, \qquad v_g = \sum_s
\left(\frac{w_s}{n\_{gs}}\right)^2 x\_{gs},\$\$ and, with \\m_g = \max_s
w_s / n\_{gs}\\ and \\\chi^2_q(k)\\ the \\q\\ quantile of a chi-squared
distribution on \\k\\ degrees of freedom, Fay and Feuer's interval is
\$\$\left\[\frac{v_g}{2 y_g} \chi^2\_{\alpha/2}\left(\frac{2 y_g^2}{v_g}
\right),\\ \frac{v_g + m_g^2}{2 (y_g + m_g)} \chi^2\_{1-\alpha/2}
\left(\frac{2 (y_g + m_g)^2}{v_g + m_g^2}\right)\right\]\$\$ (lower
limit 0 when \\y_g = 0\\). The ratio \\y_g / y_0\\ has the interval
\\(y_g / y_0) \exp(\mp z \sqrt{v_g / y_g^2 + v_0 / y_0^2})\\ and the
difference the variance \\v_g + v_0\\. Rates, limits, `var` (times `per`
squared) and differences are given per `per`.

Notation as above, \\s\\ the strata in the order of `std`'s names (or of
the sorted labels), \\z\\ the normal quantile of `level`. Algorithm:
closed forms and chi-squared quantiles, no iteration. Assumptions: the
stratum counts are independent Poisson counts with fixed exposures (the
variance \\v_g\\ is their Poisson variance); the gamma interval is
conservative (Fay and Feuer 1997) and the log-normal ratio interval
asymptotic.

Errors: a group with two rows for one stratum, or none for a stratum of
positive weight; `std` negative, all 0, or not matching the strata; and
the errors of
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for the counts and exposures.

A directly standardised rate lies between the smallest and the largest
stratum rate: `proof("dastd")`.

With the strata's shares in the whole population as the standard,
\\y_g\\ is the adjustment formula of Barocas, Hardt and Narayanan (2023,
ch. 5), the rate when group is set to g, if the strata are the parents
of the group in the causal graph.

## References

Fay, M. P. and Feuer, E. J. (1997). Confidence intervals for directly
standardized rates: a method based on the gamma distribution.
*Statistics in Medicine*, 16(7), 791-801.
[doi:10.1002/(SICI)1097-0258(19970415)16:7\<791::AID-SIM500\>3.0.CO;2-#](https://doi.org/10.1002/%28SICI%291097-0258%2819970415%2916%3A7%3C791%3A%3AAID-SIM500%3E3.0.CO%3B2-%23)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md),
[`sirex()`](https://rootcoder007.github.io/crimlab/reference/sirex.md).

## Examples

``` r
d <- data.frame(age = rep(c("18-29", "30-49", "50+"), 2),
                grp = rep(c("A", "B"), each = 3),
                x = c(30, 22, 5, 41, 30, 12),
                n = c(5000, 9000, 6000, 3000, 8000, 7000))
dastd(d$x, d$n, d$age, d$grp, std = c(30, 45, 25), per = 1e4)
#> dastd: standardised rates per 10000
#>  group  x     rate       lo       hi      var
#>      A 57 31.08333 23.49743 40.39982 17.16806
#>      B 83 62.16071 48.83268 78.21030 52.02280
#> against A:
#>  group    ratio       lo      hi     diff     dlo      dhi
#>      B 1.999809 1.414352 2.82761 31.07738 14.7742 47.38057
```
