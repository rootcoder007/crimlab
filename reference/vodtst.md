# Veil-of-darkness test

Compares each group's share of stops made in daylight, when a driver's
race can be seen, with its share in darkness, when it cannot. The ratio
of the two odds against a reference group is the factor by which
visibility changes that group's chance of being stopped; 1 means no
change.

## Usage

``` r
vodtst(day, night = NULL, ref = 1, shift = NULL, level = NULL)
```

## Arguments

- day:

  Stops by group in daylight: non-negative numbers, as a numeric vector,
  a 1-d table, a list of single numbers or a one-row data frame. With
  `night` left out, one table of groups by stops: a matrix, 2-d table or
  data frame whose two columns are named `day` and `night`, in either
  order (columns are never taken by position).

- night:

  Stops by group in darkness: positive numbers, in the forms of `day`;
  named inputs are matched to `day` by name, and an error lists any
  group named in one and not the other. Unnamed inputs are matched by
  position: only names protect against a mismatch. `NULL`, the default,
  when `day` is the one table of both.

- ref:

  The reference group, by name (matched exactly, case included; a factor
  by its label) or by position in `day` as given. Default `1`.

- shift:

  `NULL`, or one positive number per group: daylight exposure over
  darkness exposure, in the forms of `day`, matched by name. With
  `NULL`, the default, no `adj` is computed.

- level:

  `NULL` (the default: no interval), or the confidence level of the
  intervals: one number strictly between 0 and 1.

## Value

A data frame with one row per group, in the order of `day`: `group`,
`ref` (`TRUE` for the reference group), `shday`, `shnight`, `ratio`,
`sign` (the sign of `shday - shnight`) and, when `shift` is given,
`adj`; with `level`, also `se` (of the log ratio), `lo`, `hi` and `p`,
and with `shift` `adjlo` and `adjhi`.

## Details

The ratio identifies the visibility effect only when the mix of drivers
on the road is the same in daylight and darkness. `shift` states how
much each group's exposure differs between the two, and `adj` is the
ratio with that difference taken out. See `proof("vodtst")`.

With \\D_g\\ and \\N_g\\ the stops of group \\g\\ in daylight and
darkness, \\r\\ the reference group and \\\sigma_g\\ = `shift`,
\$\$\mathrm{ratio}\_g = \frac{D_g / D_r}{N_g / N_r}, \qquad
\mathrm{adj}\_g = \frac{\mathrm{ratio}\_g}{\sigma_g / \sigma_r},\$\$ and
`shday`, `shnight` are \\D_g / \sum D\\ and \\N_g / \sum N\\. A ratio
above 1 is consistent with the group being stopped more when it can be
seen; it is a screen of a pattern of stops, not a finding about any
officer or stop.

With `level`, the ratio is an odds ratio of the two-by-two table of
group \\g\\ and the reference by daylight and darkness, and its interval
is that of Woolf (1955), treating the counts as independent Poisson (or
the table as multinomial) counts: \$\$\widehat{\mathrm{se}}\_g =
\sqrt{\frac{1}{D_g} + \frac{1}{D_r} + \frac{1}{N_g} + \frac{1}{N_r}},
\qquad \exp\left(\log \mathrm{ratio}\_g \pm z\_{1 - \alpha/2}
\widehat{\mathrm{se}}\_g\right),\$\$ with \\z\_{1-\alpha/2}\\ the normal
quantile at `level`, and `p` the two-sided Wald test of
\\\mathrm{ratio}\_g = 1\\, \\2 \Phi(-\|\log \mathrm{ratio}\_g\| /
\widehat{\mathrm{se}}\_g)\\, asymptotic (large counts). `shift` is taken
as known, so `adjlo`, `adjhi` are `lo`, `hi` divided by \\\sigma_g /
\sigma_r\\. The reference row, and a group with no daylight stops (its
ratio 0), have `NA` there. The test assumes stops independent of one
another; stops clustered by officer or place make the interval too
narrow. Clock-time adjustment and the restriction to the inter-twilight
window (Grogger and Ridgeway 2006) are not done here: they come before
the counts (see
[`vodprp()`](https://rootcoder007.github.io/crimlab/reference/vodprp.md)).

## Setting and notation

Groups \\g\\ with stops \\D_g\\ (daylight) and \\N_g\\ (darkness),
reference \\r\\, exposure shifts \\\sigma_g\\; \\\alpha = 1 -\\ `level`.

## Algorithm

Closed forms per group: the ratio, `adj`, the shares, and with `level`
Woolf's standard error, the interval \\\exp(\log \mathrm{ratio}\_g \pm
z\_{1-\alpha/2} \widehat{\mathrm{se}}\_g)\\ and the Wald p.

## References

Grogger, J. and Ridgeway, G. (2006). Testing for racial profiling in
traffic stops from behind a veil of darkness. *Journal of the American
Statistical Association*, 101(475), 878-887.
[doi:10.1198/016214506000000168](https://doi.org/10.1198/016214506000000168)

Woolf, B. (1955). On estimating the relation between blood group and
disease. *Annals of Human Genetics*, 19(4), 251-253.
[doi:10.1111/j.1469-1809.1955.tb01348.x](https://doi.org/10.1111/j.1469-1809.1955.tb01348.x)

## Examples

``` r
vodtst(day = c(white = 600, black = 400),
       night = c(white = 700, black = 300))
#>   group   ref shday shnight    ratio sign
#> 1 white  TRUE   0.6     0.7 1.000000   -1
#> 2 black FALSE   0.4     0.3 1.555556    1
# one table of groups by day and night
stops <- data.frame(day = c(600, 400), night = c(700, 300),
                    row.names = c("white", "black"))
vodtst(stops)
#>   group   ref shday shnight    ratio sign
#> 1 white  TRUE   0.6     0.7 1.000000   -1
#> 2 black FALSE   0.4     0.3 1.555556    1
# with Woolf's interval and test
vodtst(stops, level = 0.95)
#>   group   ref shday shnight    ratio sign         se       lo       hi
#> 1 white  TRUE   0.6     0.7 1.000000   -1         NA       NA       NA
#> 2 black FALSE   0.4     0.3 1.555556    1 0.09449112 1.292571 1.872046
#>              p
#> 1           NA
#> 2 2.926411e-06
```
