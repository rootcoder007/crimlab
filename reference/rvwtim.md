# Was the review held, and in time?

A stay in a restrictive unit is to be reviewed by a set day. `rvwtim()`
takes the length of each stay and the day of its first review, and gives
how many stays of each length were never reviewed, how many of those
past the day a review was due had none, and how long the reviews that
were held took. Sprott, Doob and Iftene (2021, Tables 2 and 15) asked
this of the reviews by Independent External Decision Makers of stays in
Canada's Structured Intervention Units; the question is the same for any
review a rule sets a day for (a bail review, a segregation review, a
hearing).

## Usage

``` r
rvwtim(days, first, due, by = NULL, cuts = NULL, level = 0.95)
```

## Arguments

- days:

  The length of each stay in days: numbers from 0.

- first:

  The day of the stay on which it was first reviewed, `NA` for a stay
  never reviewed: numbers from 0.

- due:

  The day by which a review is due: one number above 0.

- by:

  `NULL` (the default) for all stays as one group, or the group of each
  stay: labels.

- cuts:

  `NULL` (two bands of length, up to `due` and over it) or the lengths
  that part the bands: increasing numbers above 0.

- level:

  The level of the exact intervals: one number between 0 and 1 (default
  0.95).

## Value

A list: `cov`, a data frame with one row per group (then `"all"`) and
band of length (`group`, `band`, `n`, `rev` the stays reviewed, `never`,
`share` the share never reviewed, `lo`, `hi`); `sum`, one row per group
(`group`, `n`, `rev`, `past` the stays longer than `due`, `pastnever`
those of them never reviewed, `share`, `lo`, `hi`, `late` the stays
first reviewed after `due`, `med` the median day of the first review);
`due`; and `level`.

## Details

A stay still open is entered with its length to the day the data end.
The shares carry exact (Clopper-Pearson) intervals.

With stay lengths \\L_i\\, first reviews \\F_i\\ (`NA`: never), due day
\\\delta\\ and cuts \\c_1 \< \dots \< c_q\\, stay \\i\\ is in band \\1 +
\\\\l : L_i \> c_l\\\\ ("up to \\c_1\\", "over \\c_l\\ to \\c\_{l+1}\\",
"over \\c_q\\"). In each band and group, `share` is \\k/n\\ with \\k\\
the stays never reviewed; in `sum`, `past` counts \\L_i \> \delta\\,
`share` is the share of those never reviewed, `late` counts \\F_i \>
\delta\\ and `med` is the median of the \\F_i\\ observed. Each share of
\\k\\ of \\n\\ has the Clopper-Pearson interval
\$\$\Big\[B^{-1}\big(\tfrac{\alpha}{2}; k, n - k + 1\big),\\
B^{-1}\big(1 - \tfrac{\alpha}{2}; k + 1, n - k\big)\Big\],\$\$
\\B^{-1}(\cdot; a, b)\\ the beta quantile, \\\alpha = 1 -\\ `level`, the
lower limit 0 when \\k = 0\\ and the upper 1 when \\k = n\\ (`NA` for
\\n = 0\\); exact in coverage at least `level`, and conservative. The
median of the review day is over the stays reviewed only: stays still
open and not yet reviewed are censored, and that median is not a
Kaplan-Meier estimate of the time to review.

Notation as above, stays \\i\\ in groups \\g\\ (`by`). Algorithm: one
pass per band and group, beta quantiles for the limits; nothing is
iterated. Assumptions: the stays are independent trials for the
intervals (repeated stays of one person are not), the recorded review
day is the day it was held, and an open stay's length runs to the end of
the data.

## References

Sprott, J. B., Doob, A. N. and Iftene, A. (2021). *Do Independent
External Decision Makers Ensure that "An Inmate's Confinement in a
Structured Intervention Unit Is to End as Soon as Possible"?
\[Corrections and Conditional Release Act, Section 33\]*. Reports and
Public Policy Documents 51, Schulich School of Law, Dalhousie
University, 10 May 2021.
<https://digitalcommons.schulichlaw.dal.ca/reports/51/>

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

## Examples

``` r
days <- c(12, 40, 75, 90, 130, 150, 64, 20)
first <- c(NA, 31, 48, NA, 61, NA, 33, NA)
rvwtim(days, first, due = 60, cuts = c(60, 120))
#> $cov
#>   group           band n rev never     share          lo        hi
#> 1   all       up to 60 3   1     2 0.6666667 0.094299324 0.9915962
#> 2   all over 60 to 120 3   2     1 0.3333333 0.008403759 0.9057007
#> 3   all       over 120 2   1     1 0.5000000 0.012579117 0.9874209
#> 
#> $sum
#>   group n rev past pastnever share         lo        hi late  med
#> 1   all 8   4    5         2   0.4 0.05274495 0.8533672    1 40.5
#> 
#> $due
#> [1] 60
#> 
#> $level
#> [1] 0.95
#> 
```
