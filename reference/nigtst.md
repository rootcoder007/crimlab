# Nigrini's digit tests of amounts

The tests of Nigrini (2012) that
[`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
does not run, on the amounts of a ledger: the summation test, the
last-two digits test, the number duplication test and the conformity
labels of the mean absolute deviation. They point to the amounts to read
first; a departure is a reason to look, not a finding of fraud, and many
honest ledgers (fixed prices, fees, instalments) depart.

## Usage

``` r
nigtst(x, lo = 10, top = 10)
```

## Arguments

- x:

  The amounts: numbers; `NA`, infinite values, amounts not above 0 and
  amounts below `lo` are set aside.

- lo:

  The smallest amount used. Default `10`.

- top:

  The most duplicated amounts to return. Default `10`.

## Value

A list: `conf`, a data frame of `test` (`"first"`, `"second"`,
`"firsttwo"`), `mad` and `conf` (`"close"`, `"acceptable"`, `"marginal"`
or `"nonconformity"`; `NA` where no digit could be read); `sum`, a data
frame of `digit` (10 to 99), `n`, `sum`, `share` and `exp` (1 / 90);
`last`, a data frame of `digit` (0 to 99), `count` and `exp`; `chisq`, a
named vector of `chisq`, `df` and `p` (`NA` with no amount of at least
10); `dup`, a data frame of `amount`, `count` and `share`; `n`.

## Details

The amounts used are the finite positive ones of at least `lo` (10 by
default, as Nigrini 2012 drops amounts below 10 from the first-two
digits tests); \\n\\ is their number. With \\D(x)\\ the first two digits
of \\x\\
([`bdig()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
with `nd = 2`):

The summation test. \\S_d\\ is the sum of the amounts whose first two
digits are \\d\\, \\d = 10, \ldots, 99\\; under Benford's law the 90
sums are equal, so each share \\S_d / \sum_k S_k\\ is expected to be \\1
/ 90\\. A share well above it is a few large amounts, or many amounts of
one size.

The last-two digits test. \\L(x) = \lfloor x \rfloor \bmod 100\\, of the
amounts from 10 to \\2^{53}\\ (where doubles stop holding every whole
number); the 100 values are expected to be equally frequent, and
\$\$\chi^2 = \sum\_{l=0}^{99} (O_l - m / 100)^2 / (m / 100),\$\$ with
\\m\\ amounts, on 99 degrees of freedom. Invented amounts tend to end in
00, 50 or a favourite pair.

The number duplication test: the amounts that occur more than once, the
most frequent first (equal counts by amount), the first `top`, with
their count and their share of \\n\\.

The conformity of the first, second and first-two digits by the mean
absolute deviation \\MAD = (1 / K) \sum_d \|p_d - e_d\|\\ over the \\K\\
digits: for the first and first-two digits the `mad` of
[`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md);
for the second digit, with \\p_d\\ the share of second digits \\d = 0,
\ldots, 9\\ and \\e_d = \sum\_{k=1}^{9} \log\_{10}(1 + 1 / (10 k +
d))\\. The labels are Nigrini's (2012, table 7.1): first digits below
0.006 close conformity, below 0.012 acceptable, below 0.015 marginally
acceptable, from 0.015 nonconformity; second digits 0.008, 0.010 and
0.012; first-two digits 0.0012, 0.0018 and 0.0022. A value at a cut-off
takes the label above it. The first and first-two digit thresholds were
checked against Cerqueti and Lupi (2023), who give them from Nigrini's
table; the second digit ones against secondary sources only (see the
package notes).

Errors: `x` not numeric; no positive amount of at least `lo`; `lo` not
one number from 0; `top` not one whole number from 1.

## Setting and notation

The amounts \\x_1, \dots, x_n\\ kept (finite, at least `lo`); \\D(x)\\
their first two digits, \\S_d\\, \\L(x)\\, \\O_l\\ the count of last-two
digits \\l\\, \\m\\ the amounts from 10 to \\2^{53}\\, \\p_d\\ and
\\e_d\\ the observed and Benford shares of a digit, \\K\\ the digits of
a test (9, 10, 90).

## Algorithm

Counts and closed forms only: one pass for the digits, sums and last-two
digits; the duplicates by a table of the distinct amounts, ordered by
decreasing count then increasing amount. The labels compare each MAD
with its three cut-offs.

## Assumptions

Benford's law is a model of amounts spread over several orders of
magnitude without built-in limits; the chi-square of the last two digits
assumes independent amounts and is large-sample (about 5 amounts per
cell at least, \\m \ge 500\\). The MAD labels have no sampling theory:
for large \\n\\ they flag small departures less than a test would, for
small \\n\\ more.

## References

Nigrini, M. J. (2012). *Benford's Law: Applications for Forensic
Accounting, Auditing, and Fraud Detection*. Wiley. ISBN 9781118152850.
[doi:10.1002/9781119203094](https://doi.org/10.1002/9781119203094)

Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques for
Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
[doi:10.1002/9781118386798](https://doi.org/10.1002/9781118386798)

Cerqueti, R. and Lupi, C. (2023). Severe testing of Benford's law.
*TEST*, 32(2), 677-694.
[doi:10.1007/s11749-023-00848-z](https://doi.org/10.1007/s11749-023-00848-z)

## See also

[`bdig()`](https://rootcoder007.github.io/crimlab/reference/bdig.md) and
[`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md) for
the first digits against Benford's law;
[`rsfac()`](https://rootcoder007.github.io/crimlab/reference/rsfac.md),
[`rndnum()`](https://rootcoder007.github.io/crimlab/reference/rndnum.md)
and
[`ssdup()`](https://rootcoder007.github.io/crimlab/reference/ssdup.md)
for the other tests of transactions.

## Examples

``` r
set.seed(1)
x <- round(exp(runif(2000, log(10), log(1e5))), 2)
x <- c(x, rep(4999, 25))
r <- nigtst(x)
r$conf
#>       test         mad       conf
#> 1    first 0.007936532 acceptable
#> 2   second 0.010213801   marginal
#> 3 firsttwo 0.002163146   marginal
r$chisq
#>        chisq           df            p 
#> 2.315432e+02 9.900000e+01 1.256572e-12 
head(r$dup)
#>    amount count        share
#> 1 4999.00    25 0.0123456790
#> 2   10.78     2 0.0009876543
#> 3   10.95     2 0.0009876543
#> 4   11.28     2 0.0009876543
#> 5   11.40     2 0.0009876543
#> 6   12.13     2 0.0009876543
head(r$sum[order(-r$sum$share), ])
#>    digit  n      sum      share        exp
#> 61    70 21 551211.6 0.02473120 0.01111111
#> 70    79 19 505876.1 0.02269713 0.01111111
#> 56    65 14 479331.5 0.02150615 0.01111111
#> 60    69 12 433272.4 0.01943962 0.01111111
#> 50    59 13 429553.6 0.01927277 0.01111111
#> 42    51 24 394336.5 0.01769269 0.01111111
try(nigtst(c(1, 2, 3)))
#> Error : nigtst: `x` holds no positive amount of at least `lo`.
```
