# Lengths of stay: their distribution and its fit

The lengths of stay of a set of placements (or of people): the mean with
its t interval, the median and quartiles, the longest; the share of
stays in each band and at or below each threshold (15 days, the Mandela
Rules' limit, say), with the share of each band carrying a flag (no
review on record); and the fit of lognormal, exponential and Pareto laws
by maximum likelihood, compared by AIC: a heavy tail (Pareto or
lognormal beating the exponential) separates a few long stays from many
short ones. A stay still open is a lower bound on its length; see
[`losbnd()`](https://rootcoder007.github.io/crimlab/reference/losbnd.md)
for the mean it bounds.

## Usage

``` r
lostay(days, w = NULL, breaks = NULL, thr = NULL, flag = NULL, level = 0.95)
```

## Arguments

- days:

  The stays: numbers from 0 to 2^53.

- w:

  `NULL` (the default: each value one stay), or how many stays each
  value stands for: whole numbers from 0 with a positive total.

- breaks:

  `NULL` (the default: no bands), or band edges, increasing; a band is
  `(lo, hi]`.

- thr:

  `NULL` (the default: no thresholds), or thresholds: numbers from 0.

- flag:

  `NULL` (the default: no flag), or `TRUE`/`FALSE` for each stay.

- level:

  The level of the interval of the mean: one number between 0 and 1
  (default 0.95).

## Value

An object of class `lostay`, a list: `stay`, a named vector (`n`,
`days`, `mean`, `sd`, `median`, `q1`, `q3`, `max`, `se`, `lo`, `hi`);
`bands` (with `breaks`: `lo`, `hi`, `n`, `share` of all stays, with
`flag` `flagged` the share of the band's stays); `thr` (`thr`, `atmost`,
`above`); `fit` (`model`, `aic`, `best`; the fits use the stays above
0); and `par` (`meanlog`, `sdlog`, `alpha`).

## Details

With stays \\x_i\\ counted \\w_i\\ times (1 without `w`) and \\N =
\sum_i w_i\\, the mean is \\\bar x = \sum_i w_i x_i / N\\, the standard
deviation \\s\\ is on \\N - 1\\, and the interval is \\\bar x \pm
t\_{1 - \alpha/2, N - 1}\\ s / \sqrt N\\, with \\1 - \alpha\\ the
`level`; it is a rough guide when the stays are skewed. The median and
quartiles are the type-7 quantiles of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) of the
stays repeated by their counts. A band is \\(lo, hi\]\\; `atmost` is the
share of stays \\x_i \le\\ `thr`.

The fits use the \\m\\ stays above 0 (weighted). With \\\hat\mu\\ and
\\\hat\sigma^2\\ the mean and variance (on \\m\\) of \\\log x\\,
\\\hat\lambda = m / \sum x\\ and \\x\_{\min}\\ the smallest positive
stay, \$\$\begin{aligned} \ell\_{LN} &= -\sum \log x - \frac{m}{2}
\log(2 \pi \hat\sigma^2) - \frac{m}{2}, \\ \ell\_{E} &= m
\log\hat\lambda - \hat\lambda \sum x, \\ \ell\_{P} &= m \log\hat\alpha +
m \hat\alpha \log x\_{\min} - (\hat\alpha + 1) \sum \log x,
\end{aligned}\$\$ with the Pareto exponent \\\hat\alpha = m / \sum
\log(x / x\_{\min})\\ (Clauset, Shalizi and Newman 2009, with
\\x\_{\min}\\ fixed at the smallest stay rather than chosen), and
\\\mathrm{AIC} = 2k - 2\ell\\ with \\k\\ = 2, 1 and 2 parameters; `best`
marks the least AIC. AIC ranks the three laws; it does not test that any
of them fits.

**Notation.** Stays \\x_i\\, \\i = 1, \dots, n\\, frequency weights
\\w_i\\; the sums in the log-likelihoods are weighted, \\\sum \log x =
\sum_i w_i \log x_i\\, over the stays above 0.

**Algorithm.** Every fit is closed form (the maximum likelihood
estimates above); there is no iteration.

**Assumptions.** The stays are independent draws from one law; the t
interval assumes an approximately normal mean (poor for heavy tails);
the Pareto fit takes \\x\_{\min}\\ as known; open stays are treated as
complete, which biases every summary downwards.

Errors: stays not finite numbers from 0; `w` not whole numbers from 0 or
with a total of 0; `breaks` not increasing; `thr` below 0; `flag` not
one logical per stay; `level` outside 0 to 1.

## References

Clauset, A., Shalizi, C. R. and Newman, M. E. J. (2009). Power-law
distributions in empirical data. *SIAM Review*, 51(4), 661-703.
[doi:10.1137/070710111](https://doi.org/10.1137/070710111)

## Examples

``` r
set.seed(3)
s <- round(rlnorm(400, 2.3, 1.1)) + 1
r <- lostay(s, breaks = c(0, 5, 15, 31, 61, Inf), thr = 15)
r$bands
#>   lo  hi   n  share
#> 1  0   5  93 0.2325
#> 2  5  15 157 0.3925
#> 3 15  31  84 0.2100
#> 4 31  61  43 0.1075
#> 5 61 Inf  23 0.0575
r$fit
#>         model      aic  best
#> 1   lognormal 3105.502  TRUE
#> 2 exponential 3228.711 FALSE
#> 3      pareto 3249.590 FALSE
```
