# Which labelling reproduces a reported contrast?

A reported odds ratio, risk ratio or risk difference depends on which
group is the reference, which outcome is the event and which margin of
the table holds the groups. `relchk()` recomputes the contrast from the
table under every such reading and says which ones reproduce the
reported value: the labelling the report states, another one, or none.
Use it to check a figure in a report, a paper or a briefing note against
the table it came from. A value that no reading reproduces is a reason
to ask the author, not proof of an error: the table may be a different
one, or the figure adjusted.

## Usage

``` r
relchk(
  x,
  value,
  type = "or",
  group = NULL,
  ref = NULL,
  event = NULL,
  digits = NULL,
  tol = NULL
)
```

## Arguments

- x:

  The table of counts, groups in rows and outcomes in columns: a matrix,
  a 2-d table, a data frame of numeric columns, or a list of numeric
  vectors of one length (the columns). At least 2 x 2; counts finite and
  at least 0 with no NA, no row or column all 0, and no label missing or
  given twice. Rows and columns without names are labelled "1", "2", ...
  .

- value:

  The reported value: one finite number.

- type:

  The kind of contrast the report claims: `"or"` (odds ratio), `"rr"`
  (risk ratio) or `"rd"` (risk difference). Default `"or"`.

- group, ref, event:

  The labelling the report claims, each `NULL` (not stated) or a label
  (matched exactly, case included; a factor by its label) or a position:
  `group` and `ref` name rows of `x`, `event` a column.

- digits:

  The decimals `value` was rounded to: a reading matches when it lies
  within half a unit of the last decimal, at either end, so that both
  rounding conventions at the half are accepted. By default the fewest
  decimals that print `value` exactly (give `digits = 2` for a value
  reported as 2.30). Give `digits` or `tol`, not both.

- tol:

  Instead of `digits`, the largest difference allowed: one number
  from 0. Either way, a reading also matches when it differs only in the
  last few bits.

## Value

An object of class `relchk`, a list: `verdict` (`"holds"`: a reading the
claim allows matches; `"other"`: only readings it does not allow match;
`"none"`), `ok` (`TRUE` when the claim holds), `value`, `tol` (the
difference allowed), `digits` (`NA` when `tol` was given or no decimals
print `value` exactly; then `tol` is 0), `type`, `claim` (the stated
`group`, `ref` and `event`, `NA` where not stated) and `reads`, a data
frame with one row per reading: `grp` (`"rows"` or `"cols"`: the margin
holding the groups), `type`, `group`, `ref`, `event`, `value`, `match`
and `claim` (`TRUE` for the readings the claim allows: groups in rows,
the kind `type`, and the stated labels).

## Details

A reading compares group `group` with group `ref` for outcome `event`,
the other outcomes pooled as non-events. With \\a\\ and \\b\\ the events
and non-events of `group`, and \\c\\ and \\d\\ those of `ref`, the three
contrasts are \$\$\mathrm{OR} = \frac{a d}{b c}, \qquad \mathrm{RR} =
\frac{a / (a + b)}{c / (c + d)}, \qquad \mathrm{RD} = \frac{a}{a + b} -
\frac{c}{c + d}.\$\$ The odds ratio and the risk ratio are above 1 when
the event is more common in `group` than in `ref`; the risk difference
is then above 0 and is on the scale of a proportion. Every ordered pair
of groups and every outcome is read, with the groups in the rows and,
the table transposed, in the columns, and all three kinds of contrast:
an \\r \times c\\ table gives \\3 r c (r + c - 2)\\ readings.

A reading matches when \\\|y - v\| \le t + 4 \epsilon m\\, with \\y\\
the reading, \\v\\ the reported `value`, \\m = \max(\|y\|, \|v\|)\\,
\\t\\ the tolerance (half a unit of the last decimal, \\0.5 \times
10^{-k}\\ for \\k\\ = `digits`, or `tol`) and \\\epsilon\\ the machine
epsilon.

Notation: an \\r \times c\\ table of counts \\n\_{jk}\\; for a reading,
\\a = n\_{gE}\\, \\b = \sum\_{k \ne E} n\_{gk}\\, and \\c\\, \\d\\
likewise for the reference row (the transposed table for the column
readings). Algorithm: every reading enumerated, closed forms, \\O(r c
(r + c))\\. Assumptions: the reported figure is an unadjusted contrast
of this very table; nothing is estimated and no sampling error is
involved.

No correction is made for zero cells: a reading whose denominator is 0
is `Inf` (a positive numerator) or `NaN` (0 over 0) and matches nothing.
Counts need not be whole numbers (weighted totals are read as they are).

For a 2 x 2 table the odds ratio inverts when the reference group or the
event changes and is unchanged when both change or the table is
transposed; the risk ratio inverts with the reference group, and the
risk difference changes sign with either; `proof("relchk")` names the
Lean theorems.

Errors: `x` not a table of counts in one of the forms below, smaller
than 2 x 2, with a missing, infinite or negative count, a row or a
column all 0, or a label missing or given twice; `value` not one finite
number; `type` not one of `"or"`, `"rr"`, `"rd"`; both `digits` and
`tol` given; `digits` not a whole number from 0 to 15; `tol` negative;
`group`, `ref` or `event` naming no row or column; `group` and `ref` the
same row.

## References

Agresti, A. (2013). *Categorical Data Analysis* (3rd ed.). Wiley.
Sections 2.2 and 2.3, the difference of proportions, the relative risk
and the odds ratio.

Sinclair, J. C. and Bracken, M. B. (1994). Clinically useful measures of
effect in binary analyses of randomized trials. *Journal of Clinical
Epidemiology*, 47(8), 881-889.
[doi:10.1016/0895-4356(94)90191-0](https://doi.org/10.1016/0895-4356%2894%2990191-0)

Altman, D. G., Deeks, J. J. and Sackett, D. L. (1998). Odds ratios
should be avoided when events are common. *BMJ*, 317(7168), 1318.
[doi:10.1136/bmj.317.7168.1318](https://doi.org/10.1136/bmj.317.7168.1318)

## See also

[`catchk()`](https://rootcoder007.github.io/crimlab/reference/catchk.md)
for a reported category table;
[`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
for the theorems.

## Examples

``` r
tab <- matrix(c(20, 10, 80, 90), 2,
              dimnames = list(c("A", "B"), c("yes", "no")))
# 2.25 is the odds ratio of A against B for "yes"
relchk(tab, 2.25, ref = "B", event = "yes")
#> relchk: reported 2.25, to 2 decimals
#> claim: or, ref B, event yes
#> verdict: the claim holds
#>   grp type group ref event value claim
#>  rows   or     B   A    no  2.25 FALSE
#>  rows   or     A   B   yes  2.25  TRUE
#>  cols   or    no yes     B  2.25 FALSE
#>  cols   or   yes  no     A  2.25 FALSE
# 0.44 is the same contrast read with the reference group swapped
relchk(tab, 0.44, ref = "B", event = "yes")
#> relchk: reported 0.44, to 2 decimals
#> claim: or, ref B, event yes
#> verdict: only readings the claim does not allow match
#>   grp type group ref event     value claim
#>  rows   or     B   A   yes 0.4444444 FALSE
#>  rows   or     A   B    no 0.4444444 FALSE
#>  cols   or    no yes     A 0.4444444 FALSE
#>  cols   or   yes  no     B 0.4444444 FALSE
# a risk ratio reported as an odds ratio
relchk(tab, 2.0, type = "or", digits = 1)
#> relchk: reported 2, to 1 decimal
#> claim: or
#> verdict: only readings the claim does not allow match
#>   grp type group ref event value claim
#>  rows   rr     A   B   yes     2 FALSE
```
