# Reliability of stationary staffing over a grid of cyclic demands

For each pair of relative amplitude and service rate on a grid, the day
of sinusoidal arrivals is staffed period by period by the stationary
(SIPP) rule, and the time-dependent probability of delay that staffing
achieves is computed by
[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md):
the share of periods that meet the target (the reliability maps of
Green, Kolesar and Soares 2001, Sections 4-5).

## Usage

``` r
erlmap(lbar, ra, mu, tgt, np = 24, plen = 1, days = 2)

# S3 method for class 'erlmap'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- lbar:

  The daily mean arrival rate: one number above 0.

- ra:

  The relative amplitudes: numbers in \[0, 1\].

- mu:

  The service rates: numbers above 0.

- tgt:

  The target probability of delay: one number in (0, 1).

- np:

  The periods of the day: one whole number from 2. Default `24`.

- plen:

  The period length: one number above 0. Default `1`.

- days:

  The repeats of the day: one whole number from 1. Default `2`.

- x:

  An `erlmap` result.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  The title (default a description).

- col:

  One colour for the curves.

- pal:

  A palette name for the colours (one per service rate).

## Value

A list of class `erlmap`: `tab`, a data frame with a row per grid point
(`ra`, `mu`, `rel`, `pdmax`, `pdavg`, `need` the server-periods of the
staffing); `tgt`; `lbar`.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
reliability against the relative amplitude, one line per service rate
(the layout of the reliability figures of Green, Kolesar and Soares
2001); it returns the table.

## Setting and notation

Daily mean rate \\\bar\lambda\\, relative amplitude \\R_A\\, \\J\\
periods of length \\\ell\\, cycle \\T = J\ell\\: \\\lambda(t) =
\bar\lambda(1 + R_A\sin(2\pi t/T))\\; each period takes its exact mean
\$\$\lambda_j = \bar\lambda\Big(1 + R_A\frac{T}{2\pi\ell}\big\[\cos
\tfrac{2\pi(j-1)}{J} - \cos\tfrac{2\pi j}{J}\big\]\Big).\$\$

## Estimator

SIPP staffing: \\s_j = \min\\s \> \lambda_j/\mu : C(s, \lambda_j/\mu)
\le \alpha\\\\; then
[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
gives the achieved \\\bar P_j\\ and the reliability, the share of
periods with \\\bar P_j \le \alpha\\.

## Algorithm

One
[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
run per grid point (Runge-Kutta, see there); the cost grows with
\\\bar\lambda/\mu\\ and the grid size.

## Assumptions

Those of
[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md);
the stationary staffing ignores the lag of the load behind the arrivals,
which is what the map exposes (low reliability for slow service and
large amplitude).

## References

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research* 49(4), 549-564.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management* 16(1), 13-39.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)

## See also

[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md).

## Examples

``` r
m <- erlmap(lbar = 10, ra = c(0.1, 0.5, 0.9), mu = c(0.5, 2), tgt = 0.2)
m
#> erlmap: reliability of stationary staffing, mean rate 10, target P(delay) <= 0.2
#>   ra  mu    rel  pdmax  pdavg need
#>  0.1 0.5 0.6250 0.2468 0.1718  614
#>  0.5 0.5 0.4583 0.6321 0.2282  612
#>  0.9 0.5 0.3750 0.9783 0.2607  606
#>  0.1 2.0 1.0000 0.1897 0.1342  200
#>  0.5 2.0 0.8750 0.2258 0.1478  196
#>  0.9 2.0 0.8333 0.2466 0.1344  198
plot(m)
```
