# Same-same-same and same-same-different duplicate transactions

Duplicate payments: the same invoice paid twice, or paid once to each of
two vendors, a billing scheme of the Association of Certified Fraud
Examiners' manual. The same-same-same test finds the transactions equal
on every column of `same` and `diff` (exact duplicates); the
same-same-different test finds those equal on the columns of `same` (the
amount, the date, the invoice number) that differ on a column of `diff`
(the vendor), the pattern of Nigrini (2011) and of the duplicate tests
of the IIA's guide (2009). A group is a reason to pull the invoices:
recurring charges, instalments and split deliveries make honest
duplicates.

## Usage

``` r
ssdup(data, same, diff = NULL)
```

## Arguments

- data:

  The transactions: a data frame with a row per transaction.

- same:

  The columns on which the rows of a group are equal.

- diff:

  `NULL` (only the exact duplicates on `same`), or the columns on which
  a same-same-different group differs.

## Value

A data frame: `type` (`"sss"` or `"ssd"`), `grp` (the group, from 1
within each type in the order of its first row), `row` (the row of
`data`), `n` (the rows of the group), then the columns of `data`; the
same-same-same groups first, each group's rows together in order. No
rows when there is no duplicate.

## Details

Two values are equal when they are equal as text
([`as.character()`](https://rdrr.io/r/base/character.html)), so 10 and
10.0 are equal and two missing values are equal, as in
[`duprows()`](https://rootcoder007.github.io/crimlab/reference/duprows.md),
which finds the rows. A same-same-different group is a group of rows
equal on `same` in which `diff` takes at least two values; it may hold
an exact duplicate as well, which is then in both kinds of group.

Errors: `data` not a data frame; `same` not column names; `diff` not
`NULL` or column names; a column in both; those of
[`duprows()`](https://rootcoder007.github.io/crimlab/reference/duprows.md)
(a column `data` does not have, or has twice).

In symbols, with \\\kappa_S(i)\\ the text of the columns \\S\\ of row
\\i\\, the same-same-same groups are the classes of \\\\i : \kappa\_{S
\cup D}(i) = \kappa\_{S \cup D}(i')\\\\ with at least two rows, and the
same-same-different groups the classes of \\\kappa_S\\ with at least two
rows among which \\\kappa_D\\ takes at least two values (\\S\\ = `same`,
\\D\\ = `diff`). Without `diff`, only the first kind, on \\S\\.

## Setting and notation

Rows \\i\\ of `data`; \\S\\ the columns of `same`, \\D\\ those of
`diff`, \\\kappa\\ the key of a row over a set of columns (their values
as text).

## Algorithm

One key per row over \\S \cup D\\ (then over \\S\\), grouping by equal
keys (hashing, \\O(n)\\); the groups are numbered in the order of their
first row.

## Assumptions

None: the groups are exact; equality is equality of the text of the
values, so values that differ only in formatting beyond what
[`as.character()`](https://rdrr.io/r/base/character.html) normalises are
not matched.

## References

Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques for
Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
[doi:10.1002/9781118386798](https://doi.org/10.1002/9781118386798)

The Institute of Internal Auditors (2009). *Global Technology Audit
Guide (GTAG) 13: Fraud Prevention and Detection in an Automated World*.
Altamonte Springs, FL: The IIA.

Association of Certified Fraud Examiners. *Fraud Examiners Manual*.
Austin, TX: ACFE (updated continuously). <https://www.acfe.com/>

## See also

[`duprows()`](https://rootcoder007.github.io/crimlab/reference/duprows.md)
for duplicated rows of any table;
[`rsfac()`](https://rootcoder007.github.io/crimlab/reference/rsfac.md)
for amounts out of size for a vendor.

## Examples

``` r
p <- data.frame(
  inv = c("A1", "A1", "A2", "B7", "B7", "C3"),
  amt = c(500, 500, 120, 980, 980, 75),
  date = c("2024-03-01", "2024-03-01", "2024-03-02", "2024-03-05",
           "2024-03-05", "2024-03-06"),
  vendor = c("v1", "v1", "v1", "v2", "v3", "v2")
)
ssdup(p, same = c("inv", "amt", "date"), diff = "vendor")
#>   type grp row n inv amt       date vendor
#> 1  sss   1   1 2  A1 500 2024-03-01     v1
#> 2  sss   1   2 2  A1 500 2024-03-01     v1
#> 3  ssd   1   4 2  B7 980 2024-03-05     v2
#> 4  ssd   1   5 2  B7 980 2024-03-05     v3
try(ssdup(p, same = "total"))
#> Error : ssdup: no such column(s): total.
```
