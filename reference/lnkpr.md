# Crime linkage: which crimes belong to one series

Asks whether two crimes were committed by the same offender, from how
far apart they are in space and time and how alike the offender behaved
(the modus operandi: entry method, property taken, a weapon shown). For
every pair of crimes it gives the distance, the time between them and
the Jaccard similarity of their behaviours (the behaviours present in
both over those present in either; 0 when neither shows any). On the
pairs of solved crimes, linked when they belong to the same series, a
logistic regression of being linked on the three measures is fitted and
each measure's power to tell linked from unlinked pairs is the area
under its ROC curve (AUC: the chance that a linked pair is closer,
sooner or more alike than an unlinked one; 0.5 is no better than
chance), as Bennell and Canter (2002) did for commercial burglaries. The
fitted model then scores every pair, including those with an unsolved
crime: `prob` is the estimated chance that the two are linked.

## Usage

``` r
lnkpr(x, y = NULL, t, series, mo = NULL)
```

## Arguments

- x, y:

  The points in planar coordinates (project longitude and latitude with
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  first): `x` and `y` numeric vectors of equal length, or `x` a matrix
  or data frame with columns named `x` and `y`. At least two points; no
  missing values.

- t:

  The time of each crime (days, say): finite numbers.

- series:

  The series of each solved crime: labels, `NA` for an unsolved crime.

- mo:

  `NULL` (the default) for no behaviours (no \\J\\ term), or the
  behaviours: a 0/1 or logical matrix, or a data frame or list of 0/1
  columns, one row per crime.

## Value

An object of class `lnkpr`, a list: `coef`, the logistic regression
(`term`, `est`, `se`, `z`, `p`); `auc`, a named vector (`dist`, `dt`,
`jac`, `model`); `pairs`, one row per pair of crimes (`i`, `j`, their
rows, `dist`, `dt`, `jac`, `linked`, `NA` when either is unsolved, and
`prob`); `dev`, the model's deviance; and `nmo`, the number of
behaviours.

## Details

For crimes \\i\\ and \\j\\ with behaviour sets \\M_i\\ and \\M_j\\, the
measures and the model are \$\$\begin{aligned} d\_{ij} &= \\p_i - p_j\\,
\\ \Delta\_{ij} &= \|t_i - t_j\|, \\ J\_{ij} &= \frac{\|M_i \cap
M_j\|}{\|M_i \cup M_j\|}, \\ \mathrm{logit} \Pr(\mathrm{linked}) &=
\beta_0 + \beta_1 d\_{ij} + \beta_2 \Delta\_{ij} + \beta_3 J\_{ij},
\end{aligned}\$\$ with \\p_i\\ the place (Euclidean distance, in the
units of `x`) and the model fitted as
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
fits it (no \\J\\ term without `mo`). Each AUC is the Mann-Whitney
statistic \$\$\mathrm{AUC} = \frac{R_1 - n_1 (n_1 + 1) / 2}{n_1
n_0},\$\$ with \\n_1\\ and \\n_0\\ the linked and unlinked pairs and
\\R_1\\ the sum of the linked pairs' midranks, ranking by \\-d\\,
\\-\Delta\\, \\J\\ or the linear predictor (ties count one half).

The probabilities are those of the pairs in the data: series with many
crimes give many linked pairs, and the share linked among pairs depends
on how many series there are. The AUC of the model is in-sample and so
optimistic. Pairs from the same series are not independent, so the
standard errors of `coef` are too small. A high `prob` is a lead for an
analyst to check, not evidence that one person committed both crimes.

Errors: fewer than two crimes or more than 3000, places or times not
finite, `series` or `mo` not one per crime, `mo` not 0/1, solved crimes
without both linked and unlinked pairs, or with pairs the measures
separate perfectly (no finite logistic fit).

## Setting and notation

Crimes \\i = 1, \dots, n\\ at places \\p_i\\, times \\t_i\\, behaviour
sets \\M_i\\; pairs \\(i, j)\\, \\i \< j\\, with \\d\_{ij}\\,
\\\Delta\_{ij}\\, \\J\_{ij}\\; linked pairs (same series) \\n_1\\,
unlinked \\n_0\\, among the pairs of solved crimes.

## Algorithm

The three measures for all \\n (n - 1) / 2\\ pairs; the logistic fit of
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
on the solved pairs; midranks for the AUCs; the fitted model applied to
every pair.

## Assumptions

The logistic model with the three measures; independence of the pairs is
assumed by the standard errors and fails (see above). The probabilities
assume the unsolved crimes come from the same mix of series as the
solved ones.

## References

Bennell, C. and Canter, D. V. (2002). Linking commercial burglaries by
modus operandi: tests using regression and ROC analysis. *Science &
Justice*, 42(3), 153-164.
[doi:10.1016/S1355-0306(02)71820-0](https://doi.org/10.1016/S1355-0306%2802%2971820-0)

## See also

[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md).

## Examples

``` r
set.seed(9)
s <- rep(1:6, each = 5)
cx <- runif(6, 0, 5000)[s] + rnorm(30, 0, 1500)
cy <- runif(6, 0, 5000)[s] + rnorm(30, 0, 1500)
day <- runif(6, 0, 300)[s] + rnorm(30, 0, 60)
mo <- matrix(rbinom(30 * 5, 1, 0.3), 30)
sr <- ifelse(runif(30) < 0.2, NA, s)
r <- lnkpr(cbind(x = cx, y = cy), t = day, series = sr, mo = mo)
r$coef
#>          term           est           se          z            p
#> 1 (Intercept)  0.1466816977 0.4786319854  0.3064603 7.592542e-01
#> 2        dist -0.0001929138 0.0001228189 -1.5707178 1.162482e-01
#> 3          dt -0.0157565696 0.0033891231 -4.6491582 3.332925e-06
#> 4         jac  0.5344187921 0.8865379558  0.6028155 5.466315e-01
r$auc
#>      dist        dt       jac     model 
#> 0.5950469 0.7775642 0.5022617 0.7888726 
```
