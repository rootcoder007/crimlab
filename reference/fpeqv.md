# Everyday equivalents of a quantity of CO2-equivalent

Converts grams of CO2-equivalent into two everyday comparisons:
kilometres driven in an average European passenger car (175 gCO2/km) and
tree-months of carbon sequestration (917 gCO2 per tree per month), the
two comparisons the Green Algorithms calculator prints, with their
sources. Use it to make the `co2eg` of
[`co2fp`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)
easier to read in a report.

## Usage

``` r
fpeqv(co2eg)

# S3 method for class 'fpeqv'
print(x, ...)
```

## Arguments

- co2eg:

  Numeric scalar, grams of CO2-equivalent; finite and non-negative (for
  example the `co2eg` element of a
  [`co2fp`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)
  result).

- x:

  A result of `fpeqv()`.

- ...:

  Not used here.

## Value

A list of class `fpeqv` with `carkm` (numeric, kilometres), `treemon`
(numeric) and `sources` (named character vector, `car` and `tree`,
naming each factor's source).

## Details

The conversions are plain divisions: \\km = g / 175\\ and
\\\mbox{tree-months} = g / 917\\, \\g\\ the grams of CO2-equivalent.
Both factors are averages and the comparisons are illustrations, not
offsets: a tree-month is the carbon one mature tree takes up in a month,
not a promise that planting one cancels the emission. Errors when
`co2eg` is not a single finite, non-negative number.

## Setting and notation

\\g\\ the grams of CO2-equivalent; the two factors 175 gCO2/km and 917
gCO2 per tree-month are fixed constants.

## Algorithm

Two divisions (a closed form).

## References

Green Algorithms data v3.1, context table: car factor from Helmers et
al. (2019) and the UK BEIS 2019 conversion factors; tree sequestration
from Bernal et al. (2018) via the same table.

Helmers, E., Leitao, J., Tietge, U. and Butler, T. (2019).
CO2-equivalent emissions from European passenger vehicles in the years
1995-2015 based on real-world use: assessing the climate benefit of the
European "diesel boom". *Atmospheric Environment*, 198, 122-132.
[doi:10.1016/j.atmosenv.2018.10.039](https://doi.org/10.1016/j.atmosenv.2018.10.039)

Bernal, B., Murray, L. T. and Pearson, T. R. H. (2018). Global carbon
dioxide removal rates from forest landscape restoration activities.
*Carbon Balance and Management*, 13, 22.
[doi:10.1186/s13021-018-0110-8](https://doi.org/10.1186/s13021-018-0110-8)

## See also

[`co2fp`](https://rootcoder007.github.io/crimlab/reference/co2fp.md)

## Examples

``` r
fpeqv(1200)
#> Footprint in everyday terms
#>   Car travel: 6.857 km
#>   Tree uptake: 1.309 tree-months

# the footprint of a small computation, in everyday terms
fp <- co2fp(sum(sqrt(seq_len(2e5))), loc = "CA-ON", cpupwrw = 45,
            memgb = 8)
unlist(fpeqv(fp$co2eg)[c("carkm", "treemon")])
#>        carkm      treemon 
#> 2.485069e-09 4.742499e-10 

# a vector is refused: convert one total at a time
try(fpeqv(c(10, 20)))
#> Error : fpeqv: `co2eg` must be a single non-negative number.
```
