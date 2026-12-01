# Cumulative risk of a first event by age

The share of a birth cohort that has had a first arrest, conviction or
prison admission by each age, from first events by age and the
population: the hazard at each age is the first events over those still
without one, and the cumulative risk is one minus the product of the
complements (Bonczar 2003; Pettit and Western 2004). With death rates
the first events count only among the cohort still alive, and no
interval is given.

## Usage

``` r
cumrsk(age, ev, pop, atrisk = NULL, dth = NULL, level = 0.95)
```

## Arguments

- age:

  The ages, increasing.

- ev:

  The first events at each age: numbers from 0.

- pop:

  The population at each age: positive numbers.

- atrisk:

  `NULL` (the population less those already with an event) or the number
  at risk at each age.

- dth:

  `NULL` (no deaths), or the death rate at each age, from 0 to below 1.

- level:

  The level of the interval: one number between 0 and 1. Default `0.95`.

## Value

A data frame of class `cumrsk`: `age`, `hazard`, `atrisk`, `cumrisk`,
`lo`, `hi` (`NA` with death rates). `hazard` and `cumrisk` are shares
from 0 to 1.

## Details

The interval is that of \\\log(-\log S)\\, with \\S\\ one less the
cumulative risk and Greenwood's variance of \\\log S\\, \\V = \sum h_j /
(n_j (1 - h_j))\\ over the ages so far (\\h_j\\ the hazard, \\n_j\\
those at risk): \$\$\mathrm{lo} = 1 - S^{\exp(w)}, \qquad \mathrm{hi} =
1 - S^{\exp(-w)}, \qquad w = \frac{z \sqrt{V}}{\log S},\$\$ with \\z\\
the normal quantile of `level` (Kalbfleisch and Prentice 2002;
`conf.type = "log-log"` of
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)).
Unlike the interval on the log scale of \\S\\ alone, it stays inside
\\\[0, 1\]\\: with few events and \\S\\ near 1 that one gives a lower
limit below 0. Before any event (\\S = 1\\) the interval is the point 0,
and once every one has had an event it is the point 1.

At age \\a_j\\, with \\e_j\\ first events and \\N_j\\ at risk (`atrisk`,
or the population \\P_j\\ times \\1 - F\_{j-1}\\), the hazard is \\h_j =
e_j / N_j\\ and \$\$F_j = 1 - S_j, \qquad S_j = \prod\_{i \le j} (1 -
h_i),\$\$ with Greenwood's variance of \\\log S_j\\, \\V_j = \sum\_{i
\le j} h_i / \\N_i (1 - h_i)\\\\, the \\V\\ of the interval above. With
death rates \\q_i\\, \\F_j = \sum\_{i \le j} L_i h_i\\, with \\L_1 = 1\\
and \\L\_{i+1} = L_i (1 - h_i - q_i)\\ the share alive and without a
first event.

The cumulative risk is a synthetic-cohort figure: it applies the hazards
of one period to a single cohort, and reads as "the share who would have
a first event by this age if these rates held".

Errors: `age` not increasing or not finite; `ev` below 0; `pop` or
`atrisk` not above 0; `dth` not from 0 to below 1; more first events
(and deaths) than people at risk at some age; `level` not between 0 and
1.

## Setting and notation

Ages \\a_1 \< \dots \< a_J\\; at age \\a_j\\, \\e_j\\ first events
(`ev`), \\P_j\\ the population (`pop`), \\N_j\\ those at risk (`atrisk`,
or \\P_j (1 - F\_{j-1})\\ with \\F_0 = 0\\; with death rates too it is
this \\N_j\\), \\q_j\\ the death rate (`dth`), \\h_j\\ the hazard,
\\S_j\\ the share still without an event and \\F_j\\ the cumulative risk
(`cumrisk`). \\z = z\_{(1 + \mathrm{level}) / 2}\\.

## Algorithm

One pass over the ages in order: \\N_j\\, \\h_j = e_j / N_j\\ (refused
above 1), then \\S_j, F_j, V_j\\ as above (\\V_j = \infty\\ once some
\\h_i = 1\\, when \\S_j = 0\\ and the interval is the point 1), or with
death rates \\F_j\\ and \\L\_{j+1}\\, refused when \\L\\ turns negative.
\\O(J)\\.

## Assumptions

The interval treats \\N_j\\ as the number of independent people at risk
observed at age \\a_j\\ (a life table of one cohort); with populations
of different cohorts in one period it is a synthetic-cohort figure whose
sampling variance is not that of a cohort, and with registered counts (a
census of events) the interval measures only the binomial variation of
the hazards. A first event is counted once: counts that include repeat
events overstate the risk. Migration is ignored.

## References

Bonczar, T. P. (2003). *Prevalence of Imprisonment in the U.S.
Population, 1974-2001*. Bureau of Justice Statistics Special Report, NCJ
197976. Washington, DC: U.S. Department of Justice.

Greenwood, M. (1926). *A Report on the Natural Duration of Cancer*.
Reports on Public Health and Medical Subjects, 33. London: His Majesty's
Stationery Office.

Kalbfleisch, J. D. and Prentice, R. L. (2002). *The Statistical Analysis
of Failure Time Data*, 2nd ed. Hoboken, NJ: Wiley.
[doi:10.1002/9781118032985](https://doi.org/10.1002/9781118032985)

Pettit, B. and Western, B. (2004). Mass imprisonment and the life
course: race and class inequality in U.S. incarceration. *American
Sociological Review*, 69(2), 151-169.
[doi:10.1177/000312240406900201](https://doi.org/10.1177/000312240406900201)

## See also

[`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md).

## Examples

``` r
cumrsk(18:22, c(120, 100, 80, 60, 40), rep(10000, 5))
#> cumrsk: cumulative risk of a first event by age
#>  age      hazard atrisk cumrisk         lo         hi
#>   18 0.012000000  10000   0.012 0.01004398 0.01433418
#>   19 0.010121457   9880   0.022 0.01930320 0.02506872
#>   20 0.008179959   9780   0.030 0.02683363 0.03353352
#>   21 0.006185567   9700   0.036 0.03252480 0.03983882
#>   22 0.004149378   9640   0.040 0.03633450 0.04402677
```
