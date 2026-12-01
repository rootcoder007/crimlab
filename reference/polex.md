# A simulated policy panel for the examples

Twenty districts in four regions over 36 months; a reform adopted region
by region in three stages (months 13, 19 and 25), with the fourth region
never adopting it; crime counts, crime rates and arrest rates. The
numbers are made up, with a known effect of the reform (a fall of 3 in
the crime rate per 100,000), so the examples and tests can check that
each estimator recovers it.

## Usage

``` r
polex(seed = 20240101)
```

## Arguments

- seed:

  The seed, one whole number (default 20240101).

## Value

A data frame of 720 rows (20 districts by 36 months, district by
district): `district` (character, `"D01"` to `"D20"`), `region`
(character, `"R1"` to `"R4"`), `month` (integer, 1 to 36), `refmonth`
(numeric, the month of adoption 13, 19 or 25; `NA` for never, region
R4), `reformed` (numeric 0 or 1, \\r\_{it}\\), `population` (numeric,
the district's population, constant over months), `logpop` (its natural
log), `crimes` (integer count), `crmrate` and `arrrate` (numeric, crimes
and arrests per 100,000 people).

## Details

The panel is simulated: it describes no real place, district or reform,
and its numbers must not be read as data. The same seed gives the same
panel in every front end of the package (the draws are those of R's
default generator after `set.seed(seed)`), and the policy functions'
examples use it.

The generating model, for districts \\i = 1, \dots, 20\\ and months \\t
= 1, \dots, 36\\, with \\U\\ uniform on (0, 1) and \\Z\\ standard normal
draws taken in this order (all populations, all district levels, all
month effects, then the counts, then the two rates, district by district
and month by month): \$\$N_i = \mathrm{round}(40000 + 210000\\U_i),
\quad a_i = 30 + 5 Z_i, \quad m_t = 1.5 Z_t,\$\$ district \\i\\ lies in
region \\g = ((i - 1) \bmod 4) + 1\\, adopting in month \\s_g = 13, 19,
25\\ or never (\\g = 4\\), \\r\_{it} = 1\\t \ge s_g\\\\, and
\$\$\lambda\_{it} = \max(1,\\ a_i + m_t + 0.05\\t - 3\\r\_{it}),\$\$
\$\$\mathrm{crimes}\_{it} \sim \mathrm{Poisson}(\lambda\_{it} N_i /
10^5), \quad \mathrm{crmrate}\_{it} = \lambda\_{it} + Z\_{it}, \quad
\mathrm{arrrate}\_{it} = 0.4\\\lambda\_{it} + 1.2\\r\_{it} +
0.8\\Z'\_{it},\$\$ the rates rounded to 3 decimals. So the effect of the
reform is \\-3\\ on `crmrate` (exactly, where \\\lambda \> 1\\ with and
without it) and \\-3 \times 0.4 + 1.2 = 0\\ on `arrrate`, with a common
linear trend of 0.05 a month; the adoption is staggered and the effect
constant over time and districts.

## Setting and notation

Districts \\i = 1, \dots, 20\\, months \\t = 1, \dots, 36\\, regions
\\g\\, and the symbols of the generating model above; every quantity is
a draw of that model.

## Algorithm

`set.seed(seed)`, then the draws in the stated order (R's default
generator, uniform, normal and Poisson draws), in every front end.

## Assumptions

None: the data are made up, and the model holds by construction.

## Examples

``` r
# the panel is simulated: made-up numbers with a known effect of -3
p <- polex()
head(p)
#>   district region month refmonth reformed population   logpop crimes crmrate
#> 1      D01     R1     1       13        0     152152 11.93264     80  39.732
#> 2      D01     R1     2       13        0     152152 11.93264     56  42.708
#> 3      D01     R1     3       13        0     152152 11.93264     68  41.228
#> 4      D01     R1     4       13        0     152152 11.93264     68  43.296
#> 5      D01     R1     5       13        0     152152 11.93264     62  42.036
#> 6      D01     R1     6       13        0     152152 11.93264     59  40.197
#>   arrrate
#> 1  15.394
#> 2  16.387
#> 3  16.043
#> 4  17.148
#> 5  15.443
#> 6  15.568
# the same seed gives the same panel
identical(polex(7), polex(7))
#> [1] TRUE
```
