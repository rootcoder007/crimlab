# Location quotient

Says which kinds of event are over-represented in which area (offence
types by neighbourhood, charges by court, bias types by division): the
share a type takes of an area's events, over the share it takes in the
reference, with an interval for each cell. A quotient above 1 says the
area has more of the type than its total would lead one to expect; it
says nothing of the area's volume or rate of crime (Brantingham and
Brantingham 1997).

## Usage

``` r
locqt(
  area,
  type = NULL,
  w = NULL,
  ref = NULL,
  pop = NULL,
  ci = c("delta", "exact"),
  level = 0.95
)

# S3 method for class 'locqt'
plot(x, ..., main = NULL, pal = NULL)
```

## Arguments

- area:

  The area of each event (numbers, text or a factor), or, with `type`
  left out, the table of areas (rows) by types (columns): a numeric
  matrix, a 2-d table or a data frame of numeric columns, with counts
  from 0.

- type:

  `NULL` (the default) when `area` is a table, or the type of each
  event: labels, one per value of `area`.

- w:

  `NULL` (each row one event), or the count of each row of `area` and
  `type`: numbers from 0.

- ref:

  `NULL`, or the reference of each type: positive counts of an
  independent reference population (their sampling error enters the
  delta interval), or shares that sum to 1 (taken as known). Named
  values are matched to the types by name, others are in the order of
  the types (sorted labels, or the columns of the table).

- pop:

  `NULL`, or the denominator of each area (its population): positive
  numbers, matched to the areas as `ref` is to the types.

- ci:

  `"delta"` (the default) or `"exact"`.

- level:

  The confidence level of the intervals. Default `0.95`.

- x:

  A `locqt` result.

- ...:

  Passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html).

- main:

  `NULL` (a default title) or one string.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

A list of class `locqt`: `tab`, a data frame with a row for each area
and type, areas first (`area`, `type`, `n`, `expd` the expected count,
`lq`, `se` the standard error of the log quotient, `lo`, `hi` and
`small`); `lq` and `n`, the matrices of quotients and counts, areas by
types; `miss`, the events left out for a missing label; `base`
(`"table"`, `"ref"` or `"pop"`); `ci` and `level`.

## Details

With \\n\_{ij}\\ the events of type \\j\\ in area \\i\\, \\n\_{i\cdot}\\
and \\n\_{\cdot j}\\ the totals of the area and of the type and \\n\\
their total, \$\$LQ\_{ij} = \frac{n\_{ij} / n\_{i\cdot}}{n\_{\cdot j} /
n} = \frac{n\_{ij}}{E\_{ij}}, \qquad E\_{ij} = \frac{n\_{i\cdot}
n\_{\cdot j}}{n}.\$\$ With `ref` the reference share of type \\j\\ is
\\r_j / \sum_k r_k\\ instead of \\n\_{\cdot j} / n\\ (the province's mix
of offences, say): \\E\_{ij} = n\_{i\cdot} r_j / \sum_k r_k\\. With
`pop` the quotient compares the area's share of a type with its share of
a denominator \\p_i\\ (residents, or an ambient population as in
Andresen 2007), which is the ratio of the area's rate to the rate of all
areas: \$\$LQ\_{ij} = \frac{n\_{ij} / n\_{\cdot j}}{p_i / \sum_k p_k} =
\frac{n\_{ij} / p_i}{n\_{\cdot j} / \sum_k p_k}, \qquad E\_{ij} =
n\_{\cdot j} \frac{p_i}{\sum_k p_k}.\$\$

The interval of `ci = "delta"` is \\LQ \exp(\pm z s)\\ with \\s^2\\ the
variance of \\\log LQ\\ by the delta method. For a table of counts drawn
as one multinomial sample, the area's row being part of both totals,
\$\$s\_{ij}^2 = \frac{1}{n\_{ij}} - \frac{1}{n\_{i\cdot}} -
\frac{1}{n\_{\cdot j}} - \frac{1}{n} + \frac{2 n\_{ij}}{n\_{i\cdot}
n\_{\cdot j}},\$\$ which is 0 for an area that is the whole table, whose
quotient is 1 whatever the counts. (The form \\1/n\_{ij} -
1/n\_{i\cdot} + 1/n\_{\cdot j} - 1/n\\ sometimes given is that of two
independent samples; it is the one used with `ref` given as counts,
\\1/n\_{ij} - 1/n\_{i\cdot} + 1/r_j - 1/\sum_k r_k\\, and with `ref`
given as shares, taken as known, \\s^2 = 1/n\_{ij} - 1/n\_{i\cdot}\\.)
With `pop`, the counts of a type being independent Poisson counts and
the denominators known, \\s^2 = 1/n\_{ij} - 1/n\_{\cdot j}\\. A cell of
0 has quotient 0, lower limit 0 and the upper limit \\-\log(\alpha / 2)
/ E\_{ij}\\, the exact Poisson limit for a count of 0 (3.69 over the
expected count at 95 per cent).

`ci = "exact"` gives the Clopper-Pearson interval of the binomial share
behind the quotient, divided by the reference share taken as known: the
share \\n\_{ij} / n\_{i\cdot}\\ of the area's events, or with `pop` the
share \\n\_{ij} / n\_{\cdot j}\\ of the type's events (exact for Poisson
counts given the type's total). It holds its level for small counts
where the delta interval does not, and without `pop` or `ref` it ignores
the sampling error of the reference share, which matters only for an
area that is a large part of the whole. `small` marks the cells with an
expected count below 5, where the delta interval should not be trusted.

Missing values: an event whose `area` or `type` is missing is left out
and counted in `miss`; a table or a weight with a missing value is
refused. An area or a type without events has no quotient (`NA`).
Weights that are not whole numbers are allowed, but the intervals are
those of counts.

Errors: `area` not labels or a numeric table of two dimensions; `type`
or `w` of another length; a count below 0 or not finite; no events;
`ref` or `pop` not one positive number per type or area, or both given;
`ci` not one of the two; `level` outside (0, 1).

The plot is a heat map of the base-2 log quotients (areas down, types
across), each cell labelled with its quotient, and returns what it drew.

## Setting and notation

Areas \\i\\, types \\j\\, counts \\n\_{ij}\\ (rows weighted by `w`),
margins \\n\_{i\cdot}\\, \\n\_{\cdot j}\\, total \\n\\, reference
\\r_j\\, denominators \\p_i\\, expected \\E\_{ij}\\, \\z = z\_{(1 +
\mathrm{level})/2}\\.

## Algorithm

The table of counts, then closed forms for every cell.

## Assumptions

The delta interval assumes one multinomial sample of events (or
independent samples with `ref` as counts) and is large-sample; events
recorded, not events that happened.

## References

Brantingham, P. L. and Brantingham, P. J. (1997). Mapping crime for
analytic purposes: location quotients, counts and rates. In D. Weisburd
and T. McEwen (eds), *Crime Mapping and Crime Prevention*, Crime
Prevention Studies 8, 263-288. Criminal Justice Press, Monsey, NY.

Andresen, M. A. (2007). Location quotients, ambient populations, and the
spatial analysis of crime in Vancouver, Canada. *Environment and
Planning A*, 39(10), 2423-2444.
[doi:10.1068/a38187](https://doi.org/10.1068/a38187)

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

## See also

[`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md)
for the correlation of types across areas,
[`dissix()`](https://rootcoder007.github.io/crimlab/reference/dissix.md)
for the unevenness of two groups over areas,
[`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
for the concentration of events in places.

## Examples

``` r
m <- matrix(c(30, 10, 5, 20, 40, 15, 10, 10, 60), 3, byrow = TRUE,
            dimnames = list(c("A", "B", "C"),
                            c("theft", "assault", "burglary")))
q <- locqt(m)
q
#> locqt: 3 areas by 3 types, 200 events
#>   theft assault burglary
#> A 2.222   0.741    0.278
#> B 0.889   1.778    0.500
#> C 0.417   0.417    1.875
#> 3 cells above 1 and 4 below at the 95% level (delta intervals); 0 with an expected count below 5
q$tab[q$tab$lo > 1, c("area", "type", "lq", "lo", "hi")]
#>   area     type       lq       lo       hi
#> 1    A    theft 2.222222 1.798238 2.746172
#> 5    B  assault 1.777778 1.495576 2.113228
#> 9    C burglary 1.875000 1.623135 2.165948
# one row per event, and rates against the areas' populations
ev <- data.frame(area = rep(c("A", "B", "C"), c(45, 75, 80)),
                 type = rep(rep(colnames(m), 3), t(m)))
locqt(ev$area, ev$type, pop = c(A = 1000, B = 3000, C = 2500))$lq
#>     assault burglary     theft
#> A 1.0833333  0.40625 3.2500000
#> B 1.4444444  0.40625 0.7222222
#> C 0.4333333  1.95000 0.4333333
op <- par(no.readonly = TRUE)
plot(q)

par(op)
```
