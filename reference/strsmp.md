# Stratified random sample: allocation and draw

Plans and draws a stratified random sample from a frame: the total
sample size `n` is shared out among the strata, then the units of each
stratum are drawn without replacement from a seed, so that the same seed
gives the same rows in R and on the command line. The result carries the
columns that
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
takes for its `w`, `strata` and `fpc` arguments.

## Usage

``` r
strsmp(
  strata,
  n,
  alloc = c("prop", "neyman", "optimal", "equal"),
  sd = NULL,
  cost = NULL,
  nmin = 2,
  seed = NULL
)
```

## Arguments

- strata:

  The stratum of each unit of the frame: labels, one per unit (a column
  of the frame).

- n:

  The total sample size: one whole number from 1.

- alloc:

  `"prop"` (the default), `"neyman"`, `"optimal"` or `"equal"`.

- sd:

  `NULL`, or the standard deviation in each stratum: numbers from 0, in
  the order of the sorted stratum labels or named by them.

- cost:

  `NULL` (equal costs), or the cost of a unit in each stratum for
  `"optimal"`: positive numbers, as `sd`.

- nmin:

  The fewest units drawn in a stratum (all of them when it has fewer):
  one whole number from 1; 2, the default, is the least that gives a
  stratum a variance.

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647.

## Value

A list: `alloc`, a data frame with a row per stratum (`stratum`, `N`,
`x` the real allocation, `n`, `f` the sampling fraction and `w` the
design weight); `draw`, a data frame with a row per drawn unit in frame
order (`row`, its row in the frame, `stratum`, `w` and `fpc`, the
stratum's population); and `seed`, the seed used.

## Details

With \\N_h\\ the units of stratum \\h\\ in the frame, \\S_h\\ the
standard deviation of the variable of interest within it (a guess, from
an earlier survey say) and \\c_h\\ the cost of one interview there, the
share of stratum \\h\\ is proportional to \\a_h\\: `"prop"`, \\a_h =
N_h\\ (proportional allocation); `"neyman"`, \\a_h = N_h S_h\\, the
allocation of least variance of the stratified mean for a fixed \\n\\
(Neyman 1934); `"optimal"`, \\a_h = N_h S_h / \sqrt{c_h}\\, least
variance for a fixed cost (Cochran 1977, section 5.5); `"equal"`, \\a_h
= 1\\. The real allocation \\x_h = n a_h / \sum_g a_g\\ is kept between
\\\min(n\_{min}, N_h)\\ and \\N_h\\: a stratum that would pass its
population is taken whole, one that would fall below the minimum gets
the minimum, and the rest is shared again among the others, until none
is out of bounds (Lohr 2021, section 3.4). Where every remaining \\a_h\\
is 0, the rest is shared in proportion to \\N_h\\. The whole numbers
\\n_h\\ are the integer parts of \\x_h\\, the units left over going to
the largest fractional parts (the first stratum on a tie), never past
\\N_h\\.

The draw gives every unit of the frame a uniform from the package's
generator
([`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
splitmix64, from `seed`) and takes in each stratum the \\n_h\\ units
with the smallest: a simple random sample without replacement within
each stratum. The design weight of a drawn unit is \\N_h / n_h\\, its
chance of selection \\f_h = n_h / N_h\\, and `fpc` is \\N_h\\, so that
`svymx(y, draw$w, draw$stratum, fpc = draw$fpc)` applies the finite
population correction \\1 - f_h\\.

Errors: `strata` not labels or with a missing value; `n` not a whole
number from 1, above the units of the frame, or below the minimum of
every stratum; `nmin` not a whole number from 1; `alloc` not one of the
four; `sd` left out for `"neyman"` or `"optimal"`; `sd` or `cost` not
one number per stratum (or named by stratum), `sd` negative or `cost`
not above 0; `seed` not a whole number from 0 to 2147483647.

## Setting and notation

A frame of \\N = \sum_h N_h\\ units in strata \\h = 1, \dots, H\\ (the
sorted labels of `strata`); \\n\\ the total sample size, \\n_h\\ the
units drawn in stratum \\h\\, \\x_h\\ its real allocation, \\a_h\\ its
share as above and \\n\_{min}\\ the argument `nmin`. The quantities are
fixed: the only random element is the draw, from `seed`.

## Algorithm

\(1\) The shares \\a_h\\. (2) Repeat: share the units not yet fixed
among the strata not yet fixed in proportion to \\a_h\\; if any stratum
passes \\N_h\\, fix all such at \\N_h\\; else if any falls below
\\\min(n\_{min}, N_h)\\, fix all such at that bound; else stop. At most
\\H\\ passes. (3) Round as above. (4) Draw.

## Assumptions

Neyman and optimal allocation give the least variance of the stratified
mean of one variable when the \\S_h\\ (and \\c_h\\) are the true ones;
with guessed values the allocation is still valid (the estimates stay
unbiased under the design weights) but no longer optimal. Nothing is
assumed of the outcome: the inference is design-based.

## References

Neyman, J. (1934). On the two different aspects of the representative
method: the method of stratified sampling and the method of purposive
selection. *Journal of the Royal Statistical Society*, 97(4), 558-625.
[doi:10.2307/2342192](https://doi.org/10.2307/2342192)

Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley, New York.
ISBN 978-0-471-16240-7.

Lohr, S. L. (2021). *Sampling: Design and Analysis*, 3rd ed. Chapman and
Hall/CRC.
[doi:10.1201/9780429298899](https://doi.org/10.1201/9780429298899)

## See also

[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
for the estimates from the sample;
[`clssmp()`](https://rootcoder007.github.io/crimlab/reference/clssmp.md)
for a sample of clusters;
[`rndalc()`](https://rootcoder007.github.io/crimlab/reference/rndalc.md)
for the allocation of a trial.

## Examples

``` r
# a frame of 900 addresses in three districts
set.seed(3)
fr <- data.frame(dist = rep(c("east", "north", "west"), c(500, 300, 100)),
                 victim = rbinom(900, 1, rep(c(0.1, 0.2, 0.4),
                                             c(500, 300, 100))))
s <- strsmp(fr$dist, 90, seed = 11)
s$alloc
#>   stratum   N  x  n   f  w
#> 1    east 500 50 50 0.1 10
#> 2   north 300 30 30 0.1 10
#> 3    west 100 10 10 0.1 10
# Neyman allocation, from guessed standard deviations
strsmp(fr$dist, 90, "neyman", sd = c(0.3, 0.4, 0.49), seed = 11)$alloc
#>   stratum   N        x  n         f         w
#> 1    east 500 42.31975 42 0.0840000 11.904762
#> 2   north 300 33.85580 34 0.1133333  8.823529
#> 3    west 100 13.82445 14 0.1400000  7.142857
# the drawn rows into svymx()
d <- s$draw
svymx(fr$victim[d$row], d$w, d$stratum, fpc = d$fpc, stat = "prop")
#> svymx: prop, 90 respondents, 3 strata, 90 first-stage units
#>  dom       est         se        lo        hi       cv  n df
#>  all 0.1777778 0.03772743 0.1027904 0.2527651 21.22168 90 87
try(strsmp(fr$dist, 2000))
#> Error : strsmp: `n` must be at most 900, the units of the frame.
```
