# Bayes outbreak detection

The Bayes detector of `surveillance::algo.bayes()` (Riebler 2004; Hoehle
2007) for a series of counts: at each time `t` the reference counts are
the `w` before it (`acty = TRUE`) and, in each of the `b` years before,
the `2 w + 1` counts around the same time of year (`freq` counts per
year); missing counts are left out. With \\s\\ their sum and \\n\\ their
number, the posterior predictive distribution of the count \\x_t\\ under
a Poisson model with the Jeffreys prior is \$\$x_t \sim
\mathrm{NegBin}\left(\mathrm{size} = s + \tfrac12,\\ \mathrm{prob} =
\frac{n}{n + 1}\right),\$\$ as
[`stats::qnbinom()`](https://rdrr.io/r/stats/NegBinomial.html) names its
parameters; its \\1 - \alpha\\ quantile is the upper bound `ub` (the
smallest count whose predictive distribution function is at least \\1 -
\alpha\\), and a count strictly above it raises an alarm:
\\\mathrm{alarm}\_t = 1\\x_t \> \mathrm{ub}\\\\, so a count equal to
`ub` raises none. This is the rule of the code of
`surveillance::algo.bayes()`; Hoehle (2007, sec. 3.1) and the package
manual write the rule as \\x_t \ge \mathrm{ub}\\, which alarms at
equality as well. Notation: counts \\x_1, \dots, x_n\\, \\f\\ = `freq`;
the reference set of \\t\\ is \\\\t - w, \dots, t - 1\\\\ (with `acty`)
and \\\\t - i f - w, \dots, t - i f + w\\\\, \\i = 1, \dots, b\\.
Algorithm: one sum per time and the negative binomial quantile, no
iteration; a time whose reference set is empty or runs before the series
is refused. Assumptions: the reference counts are Poisson with the same
mean as \\x_t\\ (no trend, no outbreak in the past windows); a trend or
a past outbreak raises the bound. An alarm says the count is unusual
against its own past, a reason to look at the records, not evidence of a
cause. The series may be calls for service, emergency visits or reported
crimes of one kind.

## Usage

``` r
bayout(x, freq = 52, b = 0, w = 6, acty = TRUE, alpha = 0.05, at = NULL)
```

## Arguments

- x:

  The counts: numbers from 0, `NA` for a missing count.

- freq:

  The counts per year: one whole number from 1 (52 for weeks). Default
  52.

- b:

  The number of past years: one whole number from 0 (default 0).

- w:

  The half-width of the window: one whole number from 0 (default 6).

- acty:

  `TRUE` to use the `w` counts just before `t` (default `TRUE`).

- alpha:

  The level: one number strictly between 0 and 1 (default 0.05).

- at:

  `NULL` for every time from `b freq + w + 1` on, or the times to
  evaluate (from 1).

## Value

A data frame with one row per time: `t`, `ub` (the upper bound) and
`alarm` (`NA` where the count is missing).

## References

Hoehle, M. (2007). surveillance: an R package for the monitoring of
infectious diseases. *Computational Statistics*, 22(4), 571-582, section
3.1.
[doi:10.1007/s00180-007-0074-8](https://doi.org/10.1007/s00180-007-0074-8)

Riebler, A. (2004). *Empirischer Vergleich von statistischen Methoden
zur Ausbruchserkennung bei Surveillance Daten*. Bachelor's thesis,
Department of Statistics, University of Munich. Not publicly available;
cited as in Hoehle (2007, ref. 18), the surveillance package manual
(`algo.bayes`, Source) and Salmon, Schumacher and Hoehle (2016, Table
1).

Salmon, M., Schumacher, D. and Hoehle, M. (2016). Monitoring count time
series in R: aberration detection in public health surveillance.
*Journal of Statistical Software*, 70(10).
[doi:10.18637/jss.v070.i10](https://doi.org/10.18637/jss.v070.i10)

## See also

Other spatial epidemiology:
[`bufexp()`](https://rootcoder007.github.io/crimlab/reference/bufexp.md),
[`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md),
[`ecolrg()`](https://rootcoder007.github.io/crimlab/reference/ecolrg.md),
[`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md),
[`kerexp()`](https://rootcoder007.github.io/crimlab/reference/kerexp.md),
[`lerprc()`](https://rootcoder007.github.io/crimlab/reference/lerprc.md),
[`sfrail()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md),
[`spbias()`](https://rootcoder007.github.io/crimlab/reference/spbias.md),
[`spsir()`](https://rootcoder007.github.io/crimlab/reference/spsir.md)

## Examples

``` r
bayout(c(3, 5, 2, 4, 6, 3, 4, 12), w = 6, at = 8)
#>   t ub alarm
#> 1 8  8  TRUE
```
