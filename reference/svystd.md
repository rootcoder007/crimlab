# Directly standardised rates from a survey

Rates, proportions or means standardised to a fixed distribution of a
standardising variable (age bands, say), by group, with standard errors
that respect the design (linearisation over strata and first-stage
units, or replicate weights), and the difference and the ratio of each
group's standardised rate to a reference group's. It does no indirect
standardisation, takes the standard shares as known, and gives Student
intervals, not the gamma intervals used for rare events.

## Usage

``` r
svystd(
  y,
  w = NULL,
  strat = NULL,
  grp = NULL,
  std = NULL,
  strata = NULL,
  psu = NULL,
  fpc = NULL,
  rep = NULL,
  den = NULL,
  per = 1,
  ref = NULL,
  empty = c("stop", "renorm"),
  lonely = c("fail", "certainty", "adjust"),
  df = NULL,
  level = 0.95,
  narm = FALSE,
  ...
)
```

## Arguments

- y:

  The analysis variable: numbers, one per respondent (0 and 1 for a
  proportion; a count of events with `den`).

- w:

  `NULL` (default; every weight 1) or the sampling weights: finite
  numbers from 0.

- strat:

  The standardising variable (age band) of each respondent: labels. It
  must be given: the default `NULL` is refused.

- grp:

  `NULL` (one group, `"all"`) or the group of each respondent: labels.

- std:

  `NULL` (the shares of the weighted sample) or the standard population:
  positive numbers named by the levels of `strat`, shares or counts.

- strata:

  `NULL` (default; one stratum) or the design stratum of each
  respondent: labels.

- psu:

  `NULL` (each respondent its own) or the first-stage unit of each
  respondent: labels.

- fpc:

  `NULL` (default; no finite population correction, \\f_h = 0\\) or the
  number of first-stage units in the population of each respondent's
  stratum.

- rep:

  `NULL` (default; linearisation, or the jackknife built here with
  `type = "jkn"`) or the replicate weights, as in
  [`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md).

- den:

  `NULL` (default; 1 for every respondent: a mean or a proportion) or
  the denominator variable of the rates (exposure, persons).

- per:

  The multiplier of the rates (1000 for rates per 1,000): one positive
  number (default 1).

- ref:

  The reference group of the comparisons: a label or a position; the
  first by default.

- empty:

  `"stop"` to refuse a group with an empty cell, `"renorm"` to rescale
  its shares over the cells it has (default `"stop"`).

- lonely:

  What a design stratum with one first-stage unit does to the variance
  by linearisation: `"fail"`, `"certainty"` (no variance from it) or
  `"adjust"` (its total centred at the mean of all units' totals), as in
  [`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md)
  (default `"fail"`).

- df:

  `NULL` (default; the degrees of freedom stated under Intervals and
  tests) or the degrees of freedom: one number from 1.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

- narm:

  `TRUE` to leave out the rows with a missing `y`, `den`, `strat` or
  `grp` (default `FALSE`).

- ...:

  With `rep` (or for `type = "jkn"`): `type`, `mean`, `fay`, `scale`,
  `rscales`, `ctr`, `id` and `key` of
  [`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md).

## Value

An object of class `svystd`, a list: `est`, one row per group (`grp`,
`est` the standardised rate times `per`, `se`, `lo`, `hi`, `cv` in
percent, `n` the respondents, `df`); `cmp`, each group against the
reference (`grp`, `diff`, `se`, `lo`, `hi`, `stat`, `p`, and `ratio`,
`rlo`, `rhi`; `NULL` with one group); `cell`, one row per group and
level of `strat` (`grp`, `strat`, `share`, `rate` times `per`, `n`);
`std`, the shares; `renorm`, the groups whose shares were rescaled;
`var`, `"taylor"` or the replicate `type`; `nna`; and `level`.

## Setting and notation

A sample \\s\\ of respondents \\i\\ from a finite population \\U\\, with
weights \\w_i\\ (`w`; 1 without), in first-stage units \\j\\ of design
strata \\h\\ (`psu`, `strata`). \\a(i)\\ is the level of the
standardising variable `strat` and \\g(i)\\ the group `grp` of
respondent \\i\\; \\y_i\\ the analysis variable and \\x_i\\ the
denominator `den` (1 without: a mean or a proportion). \\s_a \ge 0\\,
\\\sum_a s_a = 1\\, are the standard shares (`std`, divided by its
total): fixed numbers. The estimand for group \\g\\ is the rate the
group would have with the standard distribution of `strat`, \$\$R_g =
\sum_a s_a R\_{ag}, \qquad R\_{ag} = \frac{\sum\_{i \in U: a(i) = a,\\
g(i) = g} y_i}{\sum\_{i \in U: a(i) = a,\\ g(i) = g} x_i},\$\$ reported
times `per`.

## Estimator

\$\$\hat R\_{ag} = \frac{\sum\_{i \in ag} w_i y_i}{\sum\_{i \in ag} w_i
x_i}, \qquad \hat R_g = \sum_a s_a \hat R\_{ag},\$\$ the sums over the
respondents of cell \\(a, g)\\. Against the reference group \\r\\
(`ref`): the difference \\\hat\delta_g = \hat R_g - \hat R_r\\ and the
ratio \\\hat\rho_g = \hat R_g / \hat R_r\\.

Without `std` the shares are those of the whole weighted sample, \\s_a =
\sum\_{i: a(i) = a} w_i / \sum_i w_i\\, taken as fixed: the rates are
then comparable between the groups, not with rates standardised
elsewhere, and the variance leaves out the sampling error of the shares.

## Variance by linearisation

\\\hat R_g\\ is a smooth function of weighted totals; its influence
values are \$\$z\_{gi} = s\_{a(i)} \frac{w_i (y_i - \hat R\_{a(i) g}
x_i)}{\sum\_{k \in a(i) g} w_k x_k}\$\$ for a respondent of group \\g\\
and 0 for any other, and its variance is the design variance of their
total, as in
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md):
\$\$\widehat V(\hat R_g) = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum\_{j
= 1}^{n_h} (Z\_{hj} - \bar Z_h)^2, \qquad Z\_{hj} = \sum\_{i \in (h, j)}
z\_{gi},\$\$ \\n_h\\ the first-stage units of stratum \\h\\, \\\bar
Z_h\\ the mean of their totals and \\f_h = n_h / N_h\\ with \\N_h\\ from
`fpc` (0 without). The cells are not taken as independent: cells and
groups that share first-stage units covary, and the sums over units
carry that. This is the delta method on the cell rates with their design
covariance matrix (Korn and Graubard 1999; Lumley 2010). The difference
and the ratio have the influence values \$\$z\_{gi} - z\_{ri} \qquad
\textrm{and} \qquad \frac{z\_{gi} - \hat\rho_g z\_{ri}}{\hat R_r},\$\$
and the same variance formula. A design stratum with one first-stage
unit is treated by `lonely` as in
[`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md).

## Variance from replicate weights

With `rep`, the replicate weights of
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
(whose arguments `type`, `mean`, `fay`, `scale`, `rscales`, `ctr`, `id`
and `key` pass through `...`: `mean = 12` for mean bootstrap weights of
12 samples), or `type = "jkn"` without `rep`, every \\\hat R_g\\,
\\\hat\delta_g\\ and \\\hat\rho_g\\ is computed again with each
replicate (the shares unchanged) and its variance is \\c \sum_r s_r
(\hat\theta_r - \bar\theta)^2\\ as in
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md);
a replicate in which a cell of positive share has no denominator is left
out (under `empty = "renorm"` the shares are rescaled in that replicate
instead).

## Intervals and tests

\\\hat R_g \pm t\_{1 - \alpha / 2, d} \sqrt{\widehat V}\\ and the same
for the difference, with \\t\_{p, d}\\ Student's quantile on \\d\\
degrees of freedom: first-stage units less strata; with replicates the
replicates used less 1 (units less strata for the jackknife built here);
or `df`. The interval of the ratio is made on the log scale,
\$\$\exp\\\Big(\log \hat\rho_g \pm t\_{1 - \alpha / 2, d}
\frac{\mathrm{se}(\hat\rho_g)}{\hat\rho_g}\Big)\$\$ (`NA` unless
\\\hat\rho_g \> 0\\). `stat` is \\\hat\delta_g /
\mathrm{se}(\hat\delta_g)\\ and `p` its two-sided probability under
Student's \\t\\ on \\d\\, for the null hypothesis \\R_g = R_r\\: an
approximation. `cv` is \\100\\ \mathrm{se} / \|\hat R_g\|\\.

## Algorithm

Closed form: one pass over the rows for the cell totals and the
influence values, and the unit totals of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md);
with replicates, one pass per replicate.

## Assumptions

The standard shares are known constants. The linearisation is a
first-order approximation, good when every cell has enough respondents
and the design has many first-stage units; a cell with few respondents
makes \\\hat R\_{ag}\\, and with a large share the whole rate, unstable.
The first-stage units are taken as drawn independently within design
strata. A standardised rate is a summary for comparison, not the rate
observed in any group; it hides differences between the groups that
change sign over the levels of `strat`.

## Edge cases

A group with no respondents (or no denominator) in a cell of positive
share has no standardised rate: it is refused, naming the cell, or with
`empty = "renorm"` its shares are rescaled over the cells it has, \\s_a
/ \sum\_{a' \textrm{ present}} s\_{a'}\\, and `renorm` names the groups
so treated (their rates are then standardised to another distribution
than the others'). A share of 0 needs no respondents. Groups and levels
are sorted by their labels as text. Missing values: with `narm = TRUE` a
row with a missing `y`, `den`, `strat` or `grp` is left out of the rates
and keeps its first-stage unit in the variance (counted in `nna`);
otherwise it is refused. `w`, `strata`, `psu`, `fpc` and `rep` must be
complete.

Errors: `y` not numeric; `w` not finite numbers from 0; `strat` or `grp`
not labels; `std` not positive numbers named by the levels of `strat`
(the names missing or unknown are listed); an empty cell; a stratum with
one first-stage unit under `lonely = "fail"`; `fpc` as
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
refuses it; `lonely` or `fpc` with replicates; `rep` and its options as
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
refuses them; `per` not positive; `ref` not a group; `df` below 1;
`level` outside 0 to 1.

## Relation to other software

The rates and their linearisation standard errors are those of the
'survey' package's
`svyby(~y, ~grp, svystandardize(design, by = ~strat, over = ~grp, population = std), svymean)`,
and the difference its `svycontrast()`. With replicate weights 'survey'
takes the ratio's variance by the delta method on the replicate
covariance of the two rates; here it is the replicate variance of the
ratio itself.
[`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md)
standardises counts with a Poisson variance and no design.

## References

Korn, E. L. and Graubard, B. I. (1999). *Analysis of Health Surveys*.
Wiley, New York.
[doi:10.1002/9781118032619](https://doi.org/10.1002/9781118032619)

Lumley, T. (2010). *Complex Surveys: A Guide to Analysis Using R*.
Wiley, Hoboken.
[doi:10.1002/9780470580066](https://doi.org/10.1002/9780470580066)

## See also

[`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md)
for standardised rates from counts (Poisson variance, no design),
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
and
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md).

## Examples

``` r
set.seed(1)
n <- 400
d <- data.frame(region = rep(c("north", "south"), each = n / 2),
                block = rep(1:40, each = 10),
                age = sample(c("18-34", "35-64", "65+"), n, TRUE),
                sex = sample(c("f", "m"), n, TRUE),
                w = runif(n, 50, 150))
d$victim <- rbinom(n, 1, ifelse(d$age == "18-34", 0.3, 0.15))
std <- c("18-34" = 0.3, "35-64" = 0.5, "65+" = 0.2)
svystd(d$victim, d$w, d$age, d$sex, std, d$region, d$block, per = 1000)
#> svystd: standardised over 3 levels (taylor)
#>  grp      est       se       lo       hi       cv   n df
#>    f 187.5642 25.43232 136.0792 239.0492 13.55926 190 38
#>    m 202.8335 29.58877 142.9341 262.7328 14.58772 210 38
#>  grp     diff       se        lo       hi      stat         p    ratio
#>    m 15.26928 41.70492 -69.15792 99.69648 0.3661265 0.7163012 1.081408
#>        rlo      rhi
#>  0.7026236 1.664396
try(svystd(d$victim, d$w, d$age, d$sex, std[1:2], d$region, d$block))
#> Error : svystd: `std` and the levels of `strat` do not match: 65+.
```
