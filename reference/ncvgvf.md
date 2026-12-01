# NCVS standard errors from generalised variance functions

The standard error, interval and relative standard error of a published
victimisation total, percentage or rate of the National Crime
Victimization Survey from the parameters of its generalised variance
functions (GVFs), single-year or pooled, and the GVF test of the
difference between two estimates. It works on summary numbers: no
microdata.

## Usage

``` r
ncvgvf(
  x,
  n = NULL,
  a = NULL,
  b = NULL,
  c = NULL,
  est = c("total", "pc", "rate"),
  np = 1000,
  rhoy = NULL,
  test = FALSE,
  rho = NULL,
  level = 0.95,
  ci = c("log", "wald"),
  year = NULL,
  set = NULL,
  crime = NULL,
  table = FALSE
)
```

## Arguments

- x:

  The estimates: totals, percentages (0 to 100) or rates per `np`.

- n:

  For percentages and rates, \\\hat N\\: the victimisations of the
  domain (percentages) or its persons or households (rates); one per
  estimate (or one for all).

- a, b, c:

  The GVF parameters: a number per estimate (or one for all), or a list
  of the years' values of each pooled estimate. `a` is used for totals
  only.

- est:

  `"total"` (the default), `"pc"` or `"rate"`.

- np:

  The base of a rate: 1,000 by default.

- rhoy:

  The correlation of the two most recent years of each pooled estimate:
  one per estimate (or one for all).

- test:

  `TRUE` to test the difference between the two estimates.

- rho:

  The correlation \\\hat\rho\\ of the test.

- level:

  The confidence level of the interval. Default 0.95.

- ci:

  `"log"` (the default) or `"wald"`.

- year:

  `NULL`, or the collection year of each estimate (one for all), a list
  of the years of each pooled estimate: the year of the bundled
  parameters and correlations.

- set:

  With `year`, the parameter set of each estimate (or one for all):
  `"person"`, `"pdom"`, `"property"` or `"propdom"`.

- crime:

  With `year`, the type of crime of the correlations: a row of the `rho`
  table (`"violent"`, `"burglary"`).

- table:

  `TRUE` to return the bundled tables.

## Value

With `table = TRUE`, a list of two data frames, `par` and `rho`. With
`test = FALSE`, a data frame with a row per estimate: `est`, `a`, `b`
and `c` (the parameters used, pooled for a pooled estimate), `se`, `lo`,
`hi` and `cv`. With `test = TRUE`, one row: `ea`, `sea`, `eb`, `seb`,
`diff` (the first less the second), `se` (its standard error), `z` and
`p`.

## Details

The variance of a total \\\hat t\\, a percentage \\\hat p\\ of a domain
of \\\hat N\\ victimisations, and a rate \\\hat r\\ per \\n_p\\ (1,000
for BJS's rates) of a domain of \\\hat N\\ persons or households are
\$\$V_t = a \hat t^2 + b \hat t + c\\ \hat t \sqrt{\hat t},\$\$ \$\$V_p
= b \frac{\hat p (100 - \hat p)}{\hat N} + c \frac{\hat p (\sqrt{100
\hat p} - \hat p)}{\sqrt{\hat N}},\$\$ \$\$V_r = b \frac{\hat r (n_p -
\hat r)}{\hat N} + c \frac{\hat r (\sqrt{n_p \hat r} - \hat
r)}{\sqrt{\hat N}}\$\$ (Couzens et al., sections 3.1.1 to 3.1.3; the
second terms as the guide's worked examples 5 to 12 compute them), with
\\a\\, \\b\\ and \\c\\ the Census Bureau's parameters of the year, the
type of crime (personal or property) and the kind of estimate (overall
or domain). The standard error is \\\sqrt{V}\\: `NaN` when \\V\\ is
negative, as a negative \\a\\ makes it for a very large total. `cv` is
its percent relative standard error, \\100 \sqrt{V} / \hat\theta\\.

For an estimate pooled over \\n_Y\\ years the parameters are those of
the years combined with \\\hat\rho\\, the correlation of the two most
recent years of the set (`rhoy`): \$\$a_p = \bar a \frac{n_Y + \hat\rho
(3 n_Y - 4)}{n_Y^2}, \quad b_p = \bar b \frac{n_Y + \hat\rho (3 n_Y -
4)}{n_Y}, \quad c_p = \bar c \frac{n_Y + \hat\rho (3 n_Y -
4)}{n_Y^{3/2}},\$\$ \\\bar a\\ the mean of the years' \\a\\ (Couzens et
al., section 3.2.1). Give a list for `a`, `b` or `c` to pool: one vector
of the years' values per estimate; a single number is the same in every
year. A single year (\\n_Y = 1\\) takes its parameters as they are. A
pooled total is the total over the years (an annual average is it and
its standard error divided by \\n_Y\\).

The interval: with \\q\\ the normal quantile at `level` (1.96 at
`level = 0.95`), `ci = "wald"` is \\\hat\theta \pm q \sqrt{V}\\, the
interval of BJS's bulletins (Tapp and Coen 2025, Methodology), and
`ci = "log"` (the default) the range-preserving one that Williams et al.
(2015, section 4.1) recommend: the log-transform interval of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
for totals and rates, the logit interval of
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
for percentages.

`test = TRUE` compares the two estimates of `x`: \$\$z =
\frac{\|\hat\theta_1 - \hat\theta_2\|}{\sqrt{V_1 + V_2 - 2 \hat\rho
\sqrt{V_1 V_2}}},\$\$ with \\\hat\rho\\ (`rho`) the crime-specific
correlation of two consecutive years, and \\p = 2 \Phi(-z)\\ from the
normal. The guide sets \\\hat\rho = 0\\ for two domains of one year, two
pooled estimates, two years that are not consecutive and two types of
crime (Couzens et al., section 3.1.1).

The parameters and the correlations are published by year, and those of
1993 to 2014 are bundled: with `year` (and `set`), `a`, `b` and `c` not
given are those of the year and parameter set, and with `crime`, `rhoy`
and `rho` not given are the 2-year correlations of the type of crime:
for a pooled estimate that of its two most recent years; for the test of
two single years, that of the two years, 0 for one year (two domains)
and for years three or more apart, and for two years two apart 0 unless
the table has the pair (the guide sets it to 0, the 2016 documentation
prints those of 2012-2014 and 2013-2015); for two pooled estimates 0
(the guide's example 4). A correlation that is needed and not bundled is
refused, as is a year without bundled parameters: those of the years
from 2015 on are printed in the codebook of each year's file (ICPSR,
National Archive of Criminal Justice Data) and must be given. Given
values always win.

`table = TRUE` returns the bundled tables: `par`, a row per year and
set, `year`, `set` (`"person"`, `"pdom"`, `"property"` and `"propdom"`,
the overall and domain parameters of personal and of property crimes,
sets 1 to 4 of the sources), `a`, `b` and `c`; and `rho`, a row per type
of crime (`crime`) and a column per pair of years (`"2011-2012"`). The
parameters 1993-2014 are those of appendix B of Couzens et al.
(identical, for 1993 to 2012, to appendix B.4 of Shook-Sa, Couzens and
Berzofsky 2015); the correlations of consecutive years 1993-2014 those
of its appendix C, tables C-1 to C-4; those of 2014-2015, 2012-2014 and
2013-2015 those of appendix G of the 2016 technical documentation (BJS
2017, NCJ 251442, whose 2013-2014 column matches table C-2 and C-4). The
rows of `rho`, in the order of the tables: `personal`, `violent`,
`vcomp` and `vatt` (completed and attempted violence), `rsa`, `rape`,
`rapec`, `rapea`, `sexasl`, `robbery`, `robc`, `robci`, `robcn`, `roba`,
`robai`, `roban` (completed or attempted, with or without injury),
`assault`, `aggasl`, `aggci`, `agga`, `smpasl`, `smpci`, `smpa`,
`ptheft` (purse snatching or pocket picking), `ptc`, `pta`; `property`,
`burglary`, `burc`, `burf`, `buru`, `bura` (completed, forcible entry,
unlawful entry, attempted), `mvt`, `mvtc`, `mvta`, `theft`, `thc`,
`th50`, `th249`, `th250`, `thna` (completed thefts by value), `tha`.
They are works of the United States government, transcribed by the
script `dev/ncvgvf.R` of the source repository and stored in the
package's `presets` folder (`gvf.tsv`, `gvfrho.tsv`).

Notation, algorithm and assumptions: \\x\\ the estimate, \\a, b, c\\ the
parameters, closed forms (the interval and test as above). A generalised
variance function assumes the estimate's relative variance follows the
fitted curve of the year's estimates; it is a smoothed approximation,
not the design variance of this estimate.

Errors: `b` or `c` not given without `year`; `x` not numbers of 0 or
more, a percentage above 100 or a rate above `np`; `n` missing for a
percentage or a rate, or not positive; `a`, `b` or `c` not one value (or
one vector of years) per estimate, or the vectors of an estimate of
different lengths; `rhoy` or `rho` outside -1 to 1; `level` not strictly
between 0 and 1; `test = TRUE` without exactly two estimates; `year` not
whole numbers (or a list of them) one per estimate, `set` missing or not
one of its four names, `crime` not a row of the table, a year or a
correlation not bundled.

## References

Couzens, G. L., Shook-Sa, B., Lee, P. and Berzofsky, M. (2015). *Users'
Guide to the National Crime Victimization Survey (NCVS) Generalized
Variance Functions*. NCJ 249479. RTI International, for the Bureau of
Justice Statistics, Washington, DC. Appendices B (GVF parameters,
1993-2014) and C (2-year correlations, 1993-2014, tables C-1 to C-4).

Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to
National Crime Victimization Survey (NCVS) Direct Variance Estimation*.
NCJ 249474. Bureau of Justice Statistics, Washington, DC. Appendix B.4.

Bureau of Justice Statistics (2017). *National Crime Victimization
Survey, 2016: Technical Documentation*. NCJ 251442. Washington, DC.
Appendices F and G.

Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct Variance
Estimation, Estimate Reliability, and Confidence Intervals for the
National Crime Victimization Survey*. NCJ 249242. Bureau of Justice
Statistics, Washington, DC.

Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*. NCJ
310547. Bureau of Justice Statistics, Washington, DC.

## See also

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
and
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
for the estimates and tests from the microdata;
[`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
to compare the two.

## Examples

``` r
# violent victimisations in 2012, the overall personal-crime parameters
ncvgvf(6842593, a = -0.00025343, b = 6439, c = 3.704)
#>       est           a    b     c       se      lo      hi       cv
#> 1 6842593 -0.00025343 6439 3.704 313834.1 6254326 7486191 4.586479
# 2011 against 2012, two consecutive years: rho = 0.11
ncvgvf(c(5812523, 6842593), a = c(-0.00060211, -0.00025343),
       b = c(2439, 6439), c = c(9.511, 3.704), test = TRUE, rho = 0.11)
#>        ea      sea      eb      seb     diff       se        z          p
#> 1 5812523 356534.3 6842593 313834.1 -1030070 448321.5 2.297614 0.02158374
# household burglaries of 2010 to 2012, pooled
ncvgvf(10554559, a = list(c(-0.00020353, -0.00028723, -0.00020722)),
       b = list(c(2450, 4182, 2345)), c = list(c(2.035, 2.809, 2.116)),
       rhoy = 0.14)
#>        est             a        b        c       se      lo       hi      cv
#> 1 10554559 -9.564911e-05 3690.544 1.651992 291449.3 9998512 11141530 2.76136
# the rate of simple assault in 2012 per 1,000 persons
ncvgvf(18.2, 261996322, b = 6439, c = 3.704, est = "rate")
#>    est a    b     c        se      lo       hi      cv
#> 1 18.2 0 6439 3.704 0.9618827 16.4091 20.18636 5.28507
# the same from the bundled tables
ncvgvf(6842593, year = 2012, set = "person")
#>       est           a    b     c       se      lo      hi       cv
#> 1 6842593 -0.00025343 6439 3.704 313834.1 6254326 7486191 4.586479
ncvgvf(c(5812523, 6842593), year = 2011:2012, set = "person",
       crime = "violent", test = TRUE)
#>        ea      sea      eb      seb     diff       se        z          p
#> 1 5812523 356534.3 6842593 313834.1 -1030070 448321.5 2.297614 0.02158374
ncvgvf(10554559, year = list(2010:2012), set = "property",
       crime = "burglary")
#>        est             a        b        c       se      lo       hi      cv
#> 1 10554559 -9.564911e-05 3690.544 1.651992 291449.3 9998512 11141530 2.76136
head(ncvgvf(table = TRUE)$par)
#>   year      set           a    b     c
#> 1 1993   person -0.00042893 6085 5.818
#> 2 1993     pdom -0.00073642 3923 9.934
#> 3 1993 property -0.00034948  838 3.406
#> 4 1993  propdom -0.00033613 2011 3.019
#> 5 1994   person -0.00040854 2864 5.768
#> 6 1994     pdom -0.00051953 2838 7.021
```
