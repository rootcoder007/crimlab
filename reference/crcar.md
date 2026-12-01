# Criminal careers from a person-period table

The criminal career paradigm splits the volume of crime into who takes
part (participation), how often those who take part offend (frequency),
when they start (onset), how long they go on (career length) and when
they stop (desistance), and asks how the offences are spread over people
(Blumstein, Cohen, Roth and Visher 1986; Piquero, Farrington and
Blumstein 2003). `crcar()` computes these from one row per person and
period (a year, or an age), with the number of offences in the period,
or 0 and 1 for none and some: the long form
[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
makes from a wide panel.

## Usage

``` r
crcar(d, id, y, time = "time", k = 3, chr = 5, top = c(0.05, 0.1, 0.2))
```

## Arguments

- d:

  The person-period table: a data frame.

- id:

  The name of the column that identifies a person.

- y:

  The name of the column of offences in the period: counts from 0, or 0
  and 1; `NA` for a period not observed.

- time:

  The name of the column of periods (years or ages): numbers. Default
  `"time"`.

- k:

  The clean periods at the end of observation that make a person a
  desister: a whole number from 1, 3 by default.

- chr:

  The offences that make a person chronic: a number from 1, 5 by
  default.

- top:

  The fractions of people, from the most active, whose share of the
  offences is reported: numbers above 0, at most 1. Default
  `c(0.05, 0.1, 0.2)`.

## Value

An object of class `crcar`, a list: `per`, one row per person in the
order of their first row (`id`, `nobs`, `first`, `last`, `ever`,
`onset`, `lastoff`, `career`, `active`, `total`, `lambda`, `gap`,
`chronic`, `status`; `NA` where not defined, and all but `nobs`, 0, `NA`
for a person with no period observed); `pop`, one row per period
(`time`, `n`, `off`, `prev`, `cum`, `lambda`, `rate`); `top` (`frac`,
`units`, `share`, as
[`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
gives it; `NULL` without offences); `stat`, a named vector: `persons`
(with a period observed), `offenders`, `prev`, `lambda` (offences per
period with an offence, all people), `mean` (offences per offender),
`chronic` (persons), `chrshare` (their share of the offences) and
`gini`; and `k`.

## Details

Per person, over the periods observed (a period with `y` missing is not
observed): `onset` and `lastoff`, the periods of the first and the last
offence; `career = lastoff - onset`; `active`, the periods with an
offence; `total`, the offences; `lambda = total / active`, offences per
period with an offence; `gap`, the longest time between two successive
periods with offences; `chronic`, `total` at least `chr` (5 by default:
the "chronic" offenders of Wolfgang, Figlio and Sellin 1972 had five or
more police contacts). `status` follows a stated rule: `"never"` without
an offence; `"desisted"` when the last `k` periods observed (3 by
default) hold no offence; `"active"` otherwise. In symbols, with
\\y\_{it}\\ the offences of person \\i\\ in observed period \\t\\ and
\\a_i\\ the number of observed periods with \\y\_{it} \> 0\\:
\$\$\mathrm{total}\_i = \sum_t y\_{it}, \quad \mathrm{lambda}\_i =
\frac{\mathrm{total}\_i}{a_i}, \quad \mathrm{career}\_i =
\mathrm{lastoff}\_i - \mathrm{onset}\_i.\$\$ `lambda` is thus offences
per period with an offence, not per period of the career: it leaves out
the periods between onset and the last offence that hold none. The
individual frequency of Blumstein et al. (1986) is a rate per unit of
time active in the career, which counts those periods too; compare the
two only with that difference in mind.

**Setting and notation.** Persons \\i\\, observed periods \\t \in T_i\\
(rows with `y` present), \\y\_{it} \ge 0\\, \\O_i = \\t \in T_i :
y\_{it} \> 0\\\\ with \\a_i = \|O_i\|\\; `first`, `last` the least and
greatest \\t \in T_i\\, `onset` \\= \min O_i\\, `lastoff` \\= \max
O_i\\, `gap` the largest difference \\t\_{(m+1)} - t\_{(m)}\\ of
successive elements of \\O_i\\ (`NA` with fewer than two), and `status`
`"desisted"` when at least \\k\\ periods of \\T_i\\ come after
`lastoff`, `"active"` otherwise. `cum` at \\t\\: the share of the
\\n_t\\ persons observed at \\t\\ with \\\min O_i \le t\\. Nothing is
estimated: no variance or interval.

**Algorithm.** One sort of the rows by person and period, one pass per
person and one per period: \\O(n \log n)\\.

**Assumptions.** The periods are on one scale (years or ages) and a
period without a row or with `y` missing is unobserved, not
offence-free; offences are as recorded (arrests or convictions, not all
offending).

Desistance here is a statement about the periods observed and nothing
more: the data end at `last`, and a person seen to the age of 25 who has
`"desisted"` by this rule may offend at 30. Desistance is a process, and
a rule of `k` clean periods is one of several measures of it (Laub and
Sampson 2001; Bushway, Piquero, Broidy, Cauffman and Mazerolle 2001);
the share called desisters grows as `k` shrinks.

For the population, by period: `n` observed, `off` with an offence,
participation `prev = off / n`, cumulative participation `cum` (the
share of those observed in the period who have offended in it or in an
earlier observed period; its denominator is those observed in the
period, so with persons who enter or leave observation at different
periods it can fall from one period to the next), `lambda`, offences per
offender in the period, and `rate = prev * lambda`, offences per person,
which by age is the aggregate age-crime curve (Farrington 1986). With
\\n_t\\ persons observed in period \\t\\ and \\o_t\\ of them offending,
\$\$\mathrm{prev}\_t = \frac{o_t}{n_t}, \quad \mathrm{lambda}\_t =
\frac{\sum_i y\_{it}}{o_t}, \quad \mathrm{rate}\_t = \mathrm{prev}\_t\\
\mathrm{lambda}\_t = \frac{\sum_i y\_{it}}{n_t},\$\$ the split of the
aggregate rate into participation and frequency of Blumstein et al.
(1986). `top` is the share of all offences due to the top fractions of
people, with the Gini coefficient, by
[`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md).

Errors: `d` not a data frame; `id`, `time` or `y` not a column; `time`
not numbers without missing values; `y` not counts from 0 (or labelled
codes, or missing); a person with two rows for one period; `k` not a
whole number from 1; `chr` not a number from 1; `top` not shares above 0
and at most 1.

## References

Blumstein, A., Cohen, J., Roth, J. A. and Visher, C. A. (eds.) (1986).
*Criminal Careers and "Career Criminals"*. National Academy Press,
Washington, DC. [doi:10.17226/922](https://doi.org/10.17226/922)

Piquero, A. R., Farrington, D. P. and Blumstein, A. (2003). The criminal
career paradigm. *Crime and Justice*, 30, 359-506.
[doi:10.1086/652234](https://doi.org/10.1086/652234)

Wolfgang, M. E., Figlio, R. M. and Sellin, T. (1972). *Delinquency in a
Birth Cohort*. University of Chicago Press, Chicago. ISBN
978-0-226-90553-2.

Farrington, D. P. (1986). Age and crime. *Crime and Justice*, 7,
189-250. [doi:10.1086/449114](https://doi.org/10.1086/449114)

Laub, J. H. and Sampson, R. J. (2001). Understanding desistance from
crime. *Crime and Justice*, 28, 1-69.
[doi:10.1086/652208](https://doi.org/10.1086/652208)

Bushway, S. D., Piquero, A. R., Broidy, L. M., Cauffman, E. and
Mazerolle, P. (2001). An empirical framework for studying desistance as
a process. *Criminology*, 39(2), 491-516.
[doi:10.1111/j.1745-9125.2001.tb00931.x](https://doi.org/10.1111/j.1745-9125.2001.tb00931.x)

## See also

[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
for the long form;
[`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
for the concentration;
[`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md)
for the age-crime curve of a mixture of types;
[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
for groups of trajectories.

## Examples

``` r
d <- data.frame(
  id = rep(1:4, each = 6), age = rep(14:19, 4),
  n = c(0, 1, 2, 0, 0, 0,  0, 0, 0, 0, 0, 0,
        1, 3, 2, 4, 1, 2,  0, NA, 1, 0, NA, NA)
)
r <- crcar(d, id = "id", y = "n", time = "age", k = 2)
r$per
#>   id nobs first last  ever onset lastoff career active total   lambda gap
#> 1  1    6    14   19  TRUE    15      16      1      2     3 1.500000   1
#> 2  2    6    14   19 FALSE    NA      NA     NA      0     0       NA  NA
#> 3  3    6    14   19  TRUE    14      19      5      6    13 2.166667   1
#> 4  4    3    14   17  TRUE    16      16      0      1     1 1.000000  NA
#>   chronic   status
#> 1   FALSE desisted
#> 2   FALSE    never
#> 3    TRUE   active
#> 4   FALSE   active
r$pop
#>   time n off      prev       cum   lambda      rate
#> 1   14 4   1 0.2500000 0.2500000 1.000000 0.2500000
#> 2   15 3   2 0.6666667 0.6666667 2.000000 1.3333333
#> 3   16 4   3 0.7500000 0.7500000 1.666667 1.2500000
#> 4   17 4   1 0.2500000 0.7500000 4.000000 1.0000000
#> 5   18 3   1 0.3333333 0.6666667 1.000000 0.3333333
#> 6   19 3   1 0.3333333 0.6666667 2.000000 0.6666667
r$stat
#>   persons offenders      prev    lambda      mean   chronic  chrshare      gini 
#> 4.0000000 3.0000000 0.7500000 1.8888889 5.6666667 1.0000000 0.7647059 0.6029412 
try(crcar(d, id = "id", y = "n", time = "age", k = 0))
#> Error : crcar: `k` must be at least 1.
```
