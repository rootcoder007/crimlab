# Relative size factor of the largest amount in each subset

For each vendor, payee or employee, the largest amount divided by the
next largest: the relative size factor of Nigrini (2011). An amount many
times the subset's usual size can be an error of entry (a misplaced
decimal point), a payment to the wrong account, or a fraud slipped in
among honest ones; a vendor with one large invoice among small ones
stands out here although its invoice is small beside the ledger's
largest. A large factor is a reason to read the invoice, not a finding.

## Usage

``` r
rsfac(x, by, cut = NULL)
```

## Arguments

- x:

  The amounts: numbers; amounts that are not positive and finite, and
  those whose subset is missing, are set aside.

- by:

  The subset of each amount: labels (numbers, text or a factor), one per
  amount.

- cut:

  `NULL` (the default), or the factor above which a subset is flagged.

## Value

A data frame with a row per subset: `group`, `n`, `total` (the sum of
its amounts), `max`, `second`, `rsf`, `rsfm` and `flag` (`TRUE` above
`cut`; `NA` without `cut` or without a factor).

## Details

Within a subset of \\n\\ positive amounts with largest \\x\_{(1)}\\ and
next largest \\x\_{(2)}\\ (equal to it when the largest occurs twice),
\$\$RSF = x\_{(1)} / x\_{(2)}, \qquad RSF_m = x\_{(1)} /
\bar{x}\_{-(1)},\$\$ with \\\bar{x}\_{-(1)}\\ the mean of the \\n - 1\\
amounts other than the largest. Both are `NA` for a subset of one
amount. The rows come in decreasing order of \\RSF\\ (`NA` last; equal
factors by subset, in the order of their bytes). The book sets no single
cut-off: give `cut` to flag the subsets above it.

Errors: `x` not numeric; `by` not of the length of `x`; no positive
amount with a subset; `cut` not `NULL` or one number from 1.

## Setting and notation

Subsets (vendors) \\g\\; in each the \\n\\ positive finite amounts kept,
sorted decreasingly \\x\_{(1)} \ge x\_{(2)} \ge \dots\\.

## Algorithm

A sort within each subset and the two ratios (closed form); the rows
then ordered by decreasing \\RSF\\.

## Assumptions

None beyond the data: the factor describes each subset. Reading a large
factor as unusual assumes the subset's honest amounts are of similar
size.

## References

Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques for
Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
[doi:10.1002/9781118386798](https://doi.org/10.1002/9781118386798)

## See also

[`nigtst()`](https://rootcoder007.github.io/crimlab/reference/nigtst.md)
for the digits of the amounts;
[`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md)
and
[`mahaoutl()`](https://rootcoder007.github.io/crimlab/reference/mahaoutl.md)
for outliers of a measurement.

## Examples

``` r
x <- c(120, 135, 110, 1250, 300, 310, 290, 95, 2000)
v <- c("a", "a", "a", "a", "b", "b", "b", "c", "c")
rsfac(x, v, cut = 5)
#>   group n total  max second       rsf      rsfm  flag
#> 1     c 2  2095 2000     95 21.052632 21.052632  TRUE
#> 2     a 4  1615 1250    135  9.259259 10.273973  TRUE
#> 3     b 3   900  310    300  1.033333  1.050847 FALSE
try(rsfac(x, v[-1]))
#> Error : rsfac: `by` must have one label per amount, 9.
```
