# Accuracy of a hot-spot map

Asks how well a map of predicted hot spots (from
[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md),
[`prohs()`](https://rootcoder007.github.io/crimlab/reference/prohs.md),
[`rtmfit()`](https://rootcoder007.github.io/crimlab/reference/rtmfit.md)
or any score per cell) caught the crimes that followed. The hot cells
are those of highest predicted score whose areas together first reach
the share `top` of the study area (or the cells marked `TRUE` when
`pred` is logical). Then:

## Usage

``` r
hsacc(pred, obs, area = NULL, top = 0.1, prev = NULL, ties = "in")
```

## Arguments

- pred:

  The predicted score of each cell (higher is hotter), or `TRUE` for the
  cells of a map's hot spots.

- obs:

  The crimes of each cell in the evaluation period: numbers from 0, not
  all 0.

- area:

  `NULL` for cells of equal area, or the area of each cell: positive.

- top:

  The shares of the area to mark hot: numbers above 0 and at most 1, one
  row of the result each (not read when `pred` is logical). Default
  `0.1`.

- prev:

  `NULL` or the crimes of each cell in the period the map was made from:
  numbers from 0.

- ties:

  Which of the cells whose score ties across the cut-off of `top` are
  hot: `"in"` (the default) all of them, so that the hot area may pass
  `top`; `"out"` none of them, so that it may fall short; or `"frac"`
  each by the share of their area that the cut-off still needs, so that
  the hot area is `top` and `cells`, `area`, `n` and `nmax` may be
  fractional. The sources cited do not say how ties are broken. With any
  of the three the result does not depend on the order of the cells;
  with no tie across the cut-off all three give the first cells by score
  whose areas reach `top`.

## Value

A data frame with one row per `top`: `top`, `cells`, `area` (hot),
`ashare`, `n`, `N`, `hit`, `pai`, `nmax`, `pei` and `rri` (`NA` without
`prev`): `ashare` is \\a / A\\, `hit` is \\n / N\\.

Errors: `obs` all 0 or negative; lengths that differ; an area not
positive; a `top` not above 0 and at most 1; a `ties` not one of the
three.

## Details

- the hit rate `n / N`, the share of the crimes of the evaluation period
  (`obs`) in hot cells, and the predictive accuracy index
  `PAI = (n / N) / (a / A)`, the hit rate over the hot share of the area
  (Chainey, Tompson and Uhlig 2008);

- the predictive efficiency index `PEI = n / nmax`, the crimes caught
  over the most an area of the same size could have caught, its cells
  taken by observed crimes per unit area, of equal density the larger
  first (Drawve 2016): 1 for a perfect map of that size;

- with `prev`, the counts of the period the map was made from, the
  recapture rate index of Levine (2008), `(n / n_prev) / (N / N_prev)`:
  whether the hot cells kept their crimes better than the whole area.

In symbols, with \\H\\ the hot cells, \\a = \sum\_{i \in H} a_i\\ of
total area \\A\\, \\n = \sum\_{i \in H} o_i\\ of \\N\\ crimes in the
evaluation period, and \\n\_{\mathrm{prev}}\\ of \\N\_{\mathrm{prev}}\\
in the period before, \$\$\mathrm{PAI} = \frac{n / N}{a / A}, \quad
\mathrm{PEI} = \frac{n}{n\_{\max}}, \quad \mathrm{RRI} = \frac{n /
n\_{\mathrm{prev}}}{N / N\_{\mathrm{prev}}},\$\$ where \\n\_{\max}\\
counts the crimes of the cells of highest observed density \\o_i / a_i\\
whose areas first reach \\a\\ (cells tied at the cut all taken). A PAI
of 1 is no better than cells picked at random; higher is better, and PAI
grows as the hot area shrinks, so compare maps at the same `top`. `pai`,
`pei` and `rri` are `NaN` when their denominator is 0.

A hot cell is a place where crimes were recorded, not a judgement on the
people who live or pass there; recorded counts follow where police look
as well as where crime happens.

## Setting and notation

Cells \\i = 1, \dots, n\\ with predicted score, area \\a_i\\, crimes
\\o_i\\ in the evaluation period (and \\o^{\mathrm{prev}}\_i\\ before);
\\H\\, \\a\\, \\A\\, \\n\\, \\N\\, \\n\_{\max}\\ as above, for each
share `top`.

## Algorithm

Sort the cells by decreasing score; take them in turn until their area
first reaches `top` times \\A\\ (ties at the cut by `ties`); the same
with the cells sorted by decreasing observed density for \\n\_{\max}\\;
then the closed forms. \\O(n \log n)\\.

## Assumptions

None for the indices, which describe the two periods. Comparing maps
assumes the same cells and the same `top`; the counts are recorded
crimes, with their recording biases.

## References

Chainey, S., Tompson, L. and Uhlig, S. (2008). The utility of hotspot
mapping for predicting spatial patterns of crime. *Security Journal*,
21(1-2), 4-28.
[doi:10.1057/palgrave.sj.8350066](https://doi.org/10.1057/palgrave.sj.8350066)

Levine, N. (2008). The "hottest" part of a hotspot: comments on "The
utility of hotspot mapping for predicting spatial patterns of crime".
*Security Journal*, 21(4), 295-302.
[doi:10.1057/sj.2008.5](https://doi.org/10.1057/sj.2008.5)

Drawve, G. (2016). A metric comparison of predictive hot spot techniques
and RTM. *Justice Quarterly*, 33(3), 369-397.
[doi:10.1080/07418825.2014.904393](https://doi.org/10.1080/07418825.2014.904393)

## See also

[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
and
[`prohs()`](https://rootcoder007.github.io/crimlab/reference/prohs.md)
for the maps,
[`hsper()`](https://rootcoder007.github.io/crimlab/reference/hsper.md)
for how long hot spots last.

## Examples

``` r
set.seed(12)
risk <- rgamma(400, 0.5)
before <- rpois(400, risk)
after <- rpois(400, risk)
hsacc(pred = before, obs = after, top = c(0.05, 0.1, 0.2), prev = before)
#>    top cells area ashare   n   N       hit      pai nmax       pei       rri
#> 1 0.05    42   42  0.105  59 177 0.3333333 3.174603  110 0.5363636 0.5451713
#> 2 0.10    42   42  0.105  59 177 0.3333333 3.174603  110 0.5363636 0.5451713
#> 3 0.20   110  110  0.275 107 177 0.6045198 2.198254  177 0.6045198 0.6045198
```
