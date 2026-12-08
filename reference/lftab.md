# Actuarial life table of grouped times

How long cases take, from the counts of cases ending (and censored) in
each band of time: the conditional probability of ending in each band
with the censored counted as half a case at risk, the survival (the
share still open at the end of each band) with Greenwood's standard
error and a plain, log or log-log interval, the hazard, and the median,
linear within its band.

## Usage

``` r
lftab(breaks, events = NULL, cens = 0, level = 0.95, ci = "log-log", q = NULL)
```

## Arguments

- breaks:

  The band edges, increasing (the last may be `Inf`), or band labels as
  [`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md)
  reads them (`"0-3"`, `"Over 12"`, `"1 day"`, `"2-7 days"`,
  `"8+ days"`, `"under 1 year"`), in order.

- events:

  The cases ending in each band: numbers from 0; or `NULL` with `q`.

- cens:

  The cases censored in each band: one number or one per band (default
  0).

- level:

  The level of the intervals: one number between 0 and 1 (default 0.95).

- ci:

  `"log-log"`, `"log"` or `"plain"` (default `"log-log"`).

- q:

  `NULL`, or in place of `events` the conditional probability of ending
  in each band for a case entering it: numbers from 0 to 1.

## Value

An object of class `lftab`, a list: `tab` (`lower`, `upper`, `entering`,
`atrisk`, `events`, `cens`, `q`, `surv`, `se`, `lo`, `hi`, `hazard`),
`median` (`Inf` when survival stays above one half or crosses it in an
open band) and `ci`.

## Details

With \\n_j\\ the cases entering band \\j\\, from \\l_j\\ to \\u_j\\, of
width \\h_j\\, \\d_j\\ ending and \\c_j\\ censored in it (Cutler and
Ederer 1958): \$\$\begin{aligned} n'\_j &= n_j - \frac{c_j}{2}, \\ q_j
&= \frac{d_j}{n'\_j}, \\ S_j &= \prod\_{i \le j} (1 - q_i), \\
\widehat{V}(S_j) &= S_j^2 \sum\_{i \le j} \frac{d_i}{n'\_i (n'\_i -
d_i)}, \\ \lambda_j &= \frac{d_j}{h_j (n'\_j - d_j / 2)},
\end{aligned}\$\$ with \\q_j\\ capped at 1 and the hazard `NA` in an
open last band. With \\g_j = \sqrt{\widehat V(S_j)} / S_j\\ and \\z\\
the normal quantile of the `level`, the intervals are \\S_j \pm z\\
\mathrm{se}\_j\\ (`"plain"`, clipped to 0 and 1), \\S_j e^{\pm z g_j}\\
(`"log"`, capped at 1) and \\S_j^{\exp(\pm z g_j / \log S_j)}\\
(`"log-log"`, inside 0 and 1); `NA` when \\S_j\\ is 0 or 1. The median
is \\l_j + h_j (S\_{j-1} - 1/2) / (S\_{j-1} - S_j)\\ in the first band
where \\S_j \le 1/2\\. The half-case rule assumes the censored leave
evenly over their band.

From published conditional probabilities: `q` in place of `events` gives
the \\q_j\\ directly (a table that reports the share of the cases
entering each band that end in it, not the counts). Then \\S_j =
\prod\_{i \le j} (1 - q_i)\\, the hazard is \\q_j / (h_j (1 - q_j /
2))\\, the value of the formula above, and the median is as above; with
no counts there is no standard error, so `entering`, `atrisk`, `events`,
`cens`, `se`, `lo` and `hi` are `NA`. `level` and `ci` are still
checked.

Band labels become edges in one of two ways, tried in this order. With
shared ends (`"0 to 3"`, `"3 to 6"`, `"Over 6"`), each band starts where
the last ends: the band is \\\[l_j, u_j)\\, an open bottom band
(`"under 1"`, `"<1"`) starts at 0 and an open top band ends at
\\\infty\\. As whole units (`"1 day"`, `"2-7 days"`, `"8+ days"`), the
ends are whole numbers and each band starts one after the last ends:
band \\\[a_j, b_j\]\\ of whole numbers stands for \\\[a_j, b_j + 1)\\,
the completed-units convention of life tables (a stay recorded as 1 day
lies in \\\[1, 2)\\); here `"under 1 year"` and `"<1"` are \\\[0, 1)\\,
`"over 5"` starts at 6 and `"6+"` at 6. So
`c("1 day", "2-7 days", "8+ days")` gives the edges 1, 2, 8 and
\\\infty\\. Labels that join in neither way (`"0-3"`, `"3-6"`, `"7-9"`),
or with a band open in the middle, are refused, naming the bands: give
the edges as numbers then (`c(0, 1, 2, 5, Inf)` for the other
convention, a stay of 1 day in \\(0, 1\]\\). The edges used are the
`lower` and `upper` columns of `tab`.

**Notation.** Bands \\j = 1, \dots, J\\ as above; \\n_1\\ all cases,
\\n\_{j+1} = n_j - d_j - c_j\\.

**Algorithm.** One pass down the bands, closed form; the variance is
Greenwood's formula with the effective numbers at risk.

**Assumptions.** Cases independent, censoring unrelated to the time to
ending, censored cases leaving evenly over their band, and the hazard
constant within a band (for the median's linear interpolation). The
intervals are pointwise and asymptotic.

Errors: bands not contiguous, not increasing, open other than the last,
or with no case; band labels that cannot be read or that join in neither
way above; neither or both of `events` and `q`; `events` or `cens` below
0 or of the wrong length; `q` not probabilities from 0 to 1, one per
band; `cens` other than 0 with `q`; `level` outside 0 to 1; an unknown
`ci`.

## References

Cutler, S. J. and Ederer, F. (1958). Maximum utilization of the life
table method in analyzing survival. *Journal of Chronic Diseases*, 8(6),
699-712.
[doi:10.1016/0021-9681(58)90126-7](https://doi.org/10.1016/0021-9681%2858%2990126-7)

## Examples

``` r
lftab(c(0, 3, 6, 12, 24, Inf), events = c(40, 30, 20, 10, 5),
      cens = c(2, 2, 3, 3, 4))
#> lftab: life table, log-log intervals, median 4.851282 
#>  lower upper entering atrisk events cens         q       surv         se
#>      0     3      119  118.0     40    2 0.3389831 0.66101695 0.04357669
#>      3     6       77   76.0     30    2 0.3947368 0.40008921 0.04548923
#>      6    12       45   43.5     20    3 0.4597701 0.21614015 0.03896034
#>     12    24       22   20.5     10    3 0.4878049 0.11070593 0.03110609
#>     24   Inf        9    7.0      5    4 0.7142857 0.03163027 0.02088777
#>           lo         hi     hazard
#>  0.568007817 0.73860814 0.13605442
#>  0.310878228 0.48760071 0.16393443
#>  0.145266720 0.29631969 0.09950249
#>  0.059213092 0.18020436 0.05376344
#>  0.006579202 0.09308838         NA
# from published conditional probabilities
lftab(c("0 to 3", "3 to 6", "6 to 12", "Over 12"),
      q = c(0.4, 0.3, 0.25, 1))$median
#> [1] 4.666667
```
