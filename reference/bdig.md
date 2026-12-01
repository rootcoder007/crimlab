# Benford digit screens

`bdig()` takes the first `nd` significant digits of each value. With
`dp = -1` they are the digits of the shortest decimal that gives back
the double, decided exactly, so 0.29 gives 29 where truncating `x` times
a power of ten gives 28; with `dp` from 0 to 22 the data are taken as
recorded to `dp` decimals. `bnft()` tests the digits against Benford's
law, `P(d) = log10(1 + 1 / d)`, by the chi-square statistic with its
exact upper tail, a Monte Carlo p-value from samples of Benford digits
of the same size, and Nigrini's mean absolute deviation. A departure
from Benford's law is a reason to look, not a finding of fabrication:
many honest data sets (bounded amounts, assigned numbers) do not follow
it.

## Usage

``` r
bdig(x, nd = 1, dp = -1, sgn = "pos")

bnft(dig, nd = 1, nsim = 0, seed = NULL)
```

## Arguments

- x:

  Numbers. Zeros, non-finite values (including `NA`), values of the
  excluded sign and values outside the exact range are set aside and
  counted.

- nd:

  The number of leading digits: from 1 to 9 for `bdig()`, 1 to 6 for
  `bnft()` (default 1).

- dp:

  `-1`, or the number of decimals the data were recorded to (default
  -1).

- sgn:

  Which values to keep: `"pos"`, `"neg"` or `"both"` (by absolute
  value). Default `"pos"`.

- dig:

  Digits as `bdig()` returns them (0 is skipped).

- nsim:

  The number of Monte Carlo samples: a whole number from 0 (default 0).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

## Value

`bdig()`: a list of `dig` (an integer per value, 0 when set aside) and
`cnt` (zeros, non-finite, excluded sign, out of range). `bnft()`: a list
of `obs` (a data frame of `digit`, observed `count` and Benford
`exp`ected count) and `stat` (`m` digits used, `chisq`, `df`, `p`, `pmc`
(Monte Carlo, `NaN` without samples) and `mad`).

## Details

With \\nd\\ digits the prefixes run over \\d = 10^{nd-1}, \ldots,
10^{nd} - 1\\ (\\k = 9 \cdot 10^{nd-1}\\ cells), \\P(d) = \log\_{10}(1 +
1/d)\\, \\O_d\\ the observed counts of the \\m\\ digits used and \\E_d =
m P(d)\\: \$\$X^2 = \sum_d \frac{(O_d - E_d)^2}{E_d}, \quad p =
P(\chi^2\_{k-1} \ge X^2), \quad MAD = \frac{1}{k} \sum_d \|O_d / m -
P(d)\|.\$\$ The Monte Carlo p-value draws `nsim` samples of \\m\\
Benford prefixes, \\\lfloor 10^{nd - 1 + u} \rfloor\\ with \\u\\
uniform, and is \\(1 + \\\\X^{2\*} \ge X^2\\) / (nsim + 1)\\ (North,
Curtis and Sham 2002). Nigrini (2012) gives conformity ranges for the
MAD of the first digit and of the first two digits.

**Notation.** Values \\x_i\\, \\i = 1, \dots, n\\; the prefix of \\x_i\\
is the integer \\d_i = \lfloor \|x_i\| 10^{nd - 1 - \lfloor \log\_{10}
\|x_i\| \rfloor} \rfloor\\ taken on the shortest round-trip decimal of
\\x_i\\ (`dp = -1`) or on \\x_i\\ rounded to `dp` decimals, so that no
binary representation error moves a digit.

**Algorithm.** `bdig()` decides the prefix \\D\\ by comparing \\x_i\\
with the correctly rounded doubles of the block bounds \\D\\ 10^q\\ and
\\(D + 1) 10^q\\ (exact powers of ten up to \\10^{22}\\), so no decimal
string is formed and no rounding of a logarithm decides a digit; values
outside that exact range are set aside. `bnft()` counts the prefixes,
gives \\X^2\\, its upper \\\chi^2\_{k-1}\\ tail and the MAD in closed
form, and simulates `nsim` Benford samples of size \\m\\ for `pmc`.

**Assumptions.** The chi-square tail is asymptotic (expected counts
\\E_d\\ small for many cells with two or more digits, and the digits
treated as independent draws); `pmc` is exact for that multinomial null
up to Monte Carlo error. Benford's law itself is expected only of data
spanning several orders of magnitude.

Errors: `nd` or `dp` out of range, an unknown `sgn`, `dig` values that
are not `nd`-digit numbers (or 0), `nsim` not a whole number from 0.

## References

Benford, F. (1938). The law of anomalous numbers. *Proceedings of the
American Philosophical Society*, 78(4), 551-572.

Nigrini, M. J. (2012). *Benford's Law: Applications for Forensic
Accounting, Auditing, and Fraud Detection*. Wiley.
[doi:10.1002/9781119203094](https://doi.org/10.1002/9781119203094)

North, B. V., Curtis, D. and Sham, P. C. (2002). A note on the
calculation of empirical p values from Monte Carlo procedures. *The
American Journal of Human Genetics*, 71(2), 439-441.
[doi:10.1086/341527](https://doi.org/10.1086/341527)

## Examples

``` r
set.seed(1)
x <- exp(runif(500, 0, 10))
d <- bdig(x)$dig
bnft(d, nsim = 199, seed = 1)$stat
#>            m        chisq           df            p          pmc          mad 
#> 500.00000000  15.41054423   8.00000000   0.05163739   0.05000000   0.01580472 
```
