# Round amounts and amounts just under a limit

Two screens of the amounts of a ledger, of all of it or of each subset
(an employee's expense claims, a branch's cash deposits). The round
number test: invented amounts are round more often than real ones, so
the share of amounts that are multiples of 10, 100 or 1000 is set
against the share a smooth spread of amounts gives. The limit test: an
amount kept just under an approval limit, or cash deposits kept under
the reporting threshold (10,000 dollars for a large cash transaction
report under Canada's Proceeds of Crime (Money Laundering) and Terrorist
Financing Act; "structuring" under 31 U.S.C. 5324 in the United States)
piles amounts up just below the limit and thins them out above it.
Either is a reason to look at the amounts flagged, not a finding:
prices, fees and limits that people respect honestly make round amounts
and gaps of their own.

## Usage

``` r
rndnum(x, by = NULL, lim = NULL, w = NULL, dp = 2, mult = c(10, 100, 1000))
```

## Arguments

- x:

  The amounts: numbers; amounts that are not positive and finite, and
  those whose subset is missing, are set aside.

- by:

  `NULL` (the whole ledger), or the subset of each amount: labels, one
  per amount.

- lim:

  `NULL`, or the limit for the limit test.

- w:

  `NULL` (a tenth of `lim`), or the width of the bands below and above
  the limit.

- dp:

  The decimals the amounts are recorded to (2: cents). Default `2`.

- mult:

  The multiples of the round number test. Default `c(10, 100, 1000)`.

## Value

A list: `round`, a data frame with a row per subset and multiple:
`group` (`NA` without `by`), `mult`, `n`, `k`, `share`, `exp` and `p`;
`lim`, `NULL` without `lim`, else a data frame with a row per subset:
`group`, `lim`, `w`, `below`, `above`, `p`, `theta`, `se` and `pd` (the
density test's p-value).

## Details

The round number test. The amounts are recorded to `dp` decimals; an
amount is a multiple of \\m\\ when \\\mathrm{round}(x 10^{dp})\\ is a
multiple of \\m 10^{dp}\\. When the amounts are spread smoothly over
many multiples of \\m\\, each is one with probability \\p_0 = 1 / (m
10^{dp})\\, so with \\k\\ multiples among \\n\\ amounts the p-value is
the upper binomial tail \\P(K \ge k)\\, \\K \sim \mathrm{Binomial}(n,
p_0)\\.

The limit test, with a limit \\L\\ and a band of width \\w\\: \\n_b\\
amounts in \\\[L - w, L)\\ and \\n_a\\ in \\\[L, L + w)\\. A smooth
density gives about as many in each narrow band, so the p-value is \\P(B
\ge n_b)\\, \\B \sim \mathrm{Binomial}(n_b + n_a, 1/2)\\ (`NA` with both
bands empty). The band is `w`, a tenth of the limit by default (9,000 to
9,999.99 under 10,000): a choice of the analyst, not a rule of law; a
band too wide holds the slope of the density as well. The density test
of McCrary (2008),
[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
with its own binsize and bandwidth on the logarithms of the amounts at
\\\log L\\ (amounts spread over orders of magnitude have a smooth
density on that scale, and a gap on either), asks the same of the whole
spread of the amounts: \\\theta\\, the log of the density just above the
limit less the log just below, is negative when amounts are held under
it; its p-value is two-sided. It is `NA` where the density cannot be
estimated (fewer than 10 amounts, or a side of the limit with too few
bins).

Errors: `x` not numeric; `by` not `NULL` or of the length of `x`; no
positive amount; `dp` not a whole number from 0 to 6; `mult` not
positive whole numbers; `lim` not `NULL` or one positive number; `w` not
`NULL` or one positive number; an amount of \\2^{53} / 10^{dp}\\ or
more, whose last digits a double does not hold.

## Setting and notation

The \\n\\ positive finite amounts \\x_i\\ of a subset (or the ledger);
\\dp\\ the decimals, \\m\\ a multiple (`mult`), \\k\\ the amounts that
are multiples of \\m\\, \\p_0\\ their expected share; \\L\\ the limit,
\\w\\ the band, \\n_b\\, \\n_a\\ the amounts in the bands below and
above; \\\theta\\ the jump of the log density of \\\log x\\ at \\\log
L\\.

## Algorithm

Counts and exact binomial tails (`pbinom`) for the two tests; the
density test is
[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
on the logarithms, with its own defaults (see there for its algorithm);
its failure gives `NA`.

## Assumptions

Independent amounts. The round number test assumes the amounts spread
smoothly over many multiples (then each is one with chance \\p_0\\); the
limit test assumes a density nearly flat across the two bands, so that
an amount in the union falls below with chance \\1/2\\; both fail for
honest prices and fees that are round by design.

## References

Nigrini, M. J. (2011). *Forensic Analytics: Methods and Techniques for
Forensic Accounting Investigations*. Wiley. ISBN 9780470890462.
[doi:10.1002/9781118386798](https://doi.org/10.1002/9781118386798)

Nigrini, M. J. (2012). *Benford's Law: Applications for Forensic
Accounting, Auditing, and Fraud Detection*. Wiley. ISBN 9781118152850.
[doi:10.1002/9781119203094](https://doi.org/10.1002/9781119203094)

McCrary, J. (2008). Manipulation of the running variable in the
regression discontinuity design: a density test. *Journal of
Econometrics*, 142(2), 698-714.
[doi:10.1016/j.jeconom.2007.05.005](https://doi.org/10.1016/j.jeconom.2007.05.005)

Proceeds of Crime (Money Laundering) and Terrorist Financing Act, S.C.
2000, c. 17 (Canada).

Financial Transactions and Reports Analysis Centre of Canada (FINTRAC).
*Reporting large cash transactions to FINTRAC*; *Money laundering and
terrorist financing indicators*. Compliance guidance.
<https://fintrac-canafe.canada.ca>

31 U.S.C. 5324. Structuring transactions to evade reporting requirement
prohibited (United States).

## See also

[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)
for the density test alone;
[`nigtst()`](https://rootcoder007.github.io/crimlab/reference/nigtst.md)
for the digits of the amounts.

## Examples

``` r
set.seed(2)
x <- round(exp(runif(3000, log(100), log(50000))), 2)
# deposits held under 10,000
x <- c(x, round(runif(60, 9500, 9999), 2), rep(5000, 30))
r <- rndnum(x, lim = 10000)
r$round
#>   group mult    n  k       share   exp            p
#> 1  <NA>   10 3090 32 0.010355987 1e-03 7.979152e-22
#> 2  <NA>  100 3090 30 0.009708738 1e-04 1.216653e-48
#> 3  <NA> 1000 3090 30 0.009708738 1e-05 1.588180e-78
r$lim
#>   group   lim    w below above            p      theta        se          pd
#> 1  <NA> 10000 1000   106    46 6.286547e-07 -0.3874844 0.1178541 0.001009622
try(rndnum(x, dp = 1.5))
#> Error : rndnum: `dp` must be a whole number.
```
