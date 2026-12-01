# Power and sample size of a two-sample comparison of means

The power and the chance of a false acceptance (\\\beta\\) of the test
that two means are equal, against a true difference `delta`, for a z
test (known standard deviation) or a two-sample t test (pooled standard
deviation); or, given the power wanted, the smallest sample sizes that
reach it. The test of the equality of the refractive indices of known
and questioned glass of Kaye (2020, sec. 2.6.1) is the z case.

## Usage

``` r
pwr2s(
  delta,
  sd,
  n1 = NULL,
  n2 = n1,
  alpha = 0.05,
  power = NULL,
  ratio = 1,
  alt = c("two.sided", "greater", "less"),
  test = c("z", "t")
)

# S3 method for class 'pwr2s'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- delta:

  The true differences to compute the power at: finite numbers (one row
  each).

- sd:

  The standard deviation of one observation: one positive number.

- n1, n2:

  The sample sizes: whole numbers from 1 (with `n1 + n2` above 2 for
  `"t"`); `n2` defaults to `n1`. `NULL` for `n1` with `power` given.

- alpha:

  The sizes of the test: numbers strictly between 0 and 1 (one row
  each). Default 0.05.

- power:

  `NULL`, or the power wanted: one number above `alpha` and below 1; the
  sample sizes are then solved for.

- ratio:

  With `power`: \\n_2 / n_1\\, one positive number. Default 1.

- alt:

  `"two.sided"` (the default), `"greater"` (the second mean higher) or
  `"less"`.

- test:

  `"z"` (known `sd`, the default) or `"t"`.

- x:

  A `pwr2s` result.

- ...:

  Further graphical arguments, for `plot.pwr2s()`.

- main, col, pal:

  The title, colours and palette, as for the package's other plots, for
  `plot.pwr2s()`.

## Value

A data frame of class `pwr2s`, one row per `delta` and `alpha` (`delta`
varying fastest): `delta`, `sd`, `n1`, `n2`, `alpha`, `se`
(\\\sigma_d\\), `crit`, `dcrit`, `power`, `beta`; with attributes `alt`
and `test`. Its plot method draws the power against the true difference,
one curve per `alpha`, the rows' differences marked by dotted lines.

Errors: values out of range; `power` with `n1`, or neither; `delta` of 0
with `power` (no size reaches it); no size up to 1e7 reaching it.

## Setting and notation

Two independent samples of sizes \\n_1\\ and \\n_2\\ from normal
distributions with means \\\theta_1, \theta_2\\ and one standard
deviation \\\sigma\\ (`sd`); the statistic is the difference of the
sample means \\D\\, with standard error \\\sigma_d = \sigma
\sqrt{1/n_1 + 1/n_2}\\. \\H_0: \delta = \theta_2 - \theta_1 = 0\\; the
power is computed at the alternative \\\delta\\ = `delta`, \\\Delta =
\delta / \sigma_d\\ standard errors from 0.

## Power

`test = "z"`, with \\\Phi\\ the standard normal distribution function
and \\z_q = \Phi^{-1}(q)\\: \$\$\mathrm{power} = \begin{cases}
\Phi(\Delta - z\_{1-\alpha/2}) + \Phi(-\Delta - z\_{1-\alpha/2}) &
\text{two-sided} \\ \Phi(\Delta - z\_{1-\alpha}) & \text{greater} \\
\Phi(-\Delta - z\_{1-\alpha}) & \text{less} \end{cases}\$\$ and \\\beta
= 1 - \mathrm{power}\\; the rejection region is \\\|D\| \ge
c\\\sigma_d\\, `crit` = \\c\\ and `dcrit` = \\c\\\sigma_d\\.
`test = "t"`: the statistic \\D / (s_p \sqrt{1/n_1 + 1/n_2})\\ has the
noncentral t distribution with \\\nu = n_1 + n_2 - 2\\ degrees of
freedom and noncentrality \\\Delta\\; with \\F\_{\nu,\Delta}\\ its
distribution function and \\c = t\_{\nu, 1-\alpha/2}\\ (two-sided) or
\\t\_{\nu, 1-\alpha}\\, \$\$\mathrm{power} = 1 - F\_{\nu,\Delta}(c) +
F\_{\nu,\Delta}(-c)\$\$ (two-sided; one tail for the one-sided tests).
`dcrit` is then \\c\\\sigma_d\\ with `sd` in place of \\s_p\\.

## Sample size

With `power`, \\n_2 = \lceil r\\ n_1 \rceil\\, \\r\\ = `ratio`, and
\\n_1\\ is the smallest whole number from 2 whose power reaches `power`
(the power rises with \\n_1\\): found by doubling and then bisection
over whole numbers, at most \\10^7\\.

## Algorithm and assumptions

The noncentral t distribution is
[`stats::pt()`](https://rdrr.io/r/stats/TDist.html) with `ncp`
(algorithm AS 243 of Lenth 1989; the command line has the same
algorithm). Independent normal observations with one known (`"z"`) or
common (`"t"`) standard deviation; power is a prospective quantity, and
the power at the observed difference ("post hoc power") is not a measure
of the evidence (Kaye 2020, sec. 2.6.1.2).

Reproduces Kaye (2020) Table 2.7: power 0.17, 0.058 and 0.011 and
\\\beta\\ 0.83, 0.94 and 0.99 at \\\alpha\\ 0.05, 0.01 and 0.001 for
\\\delta = \sigma_d\\ (\\\sigma = 4 \times 10^{-5}\\, 10 known and 5
questioned fragments).

## References

Kaye, D. H. (2020). Frequentist methods for statistical inference. In
Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
Forensic Statistics*, chapter 2, sections 2.5.1 and 2.6.1, Table 2.7,
Figure 2.6. Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-2](https://doi.org/10.1201/9780367527709-2)

Lenth, R. V. (1989). Algorithm AS 243: cumulative distribution function
of the non-central t distribution. *Journal of the Royal Statistical
Society, Series C*, 38(1), 185-189.
[doi:10.2307/2347693](https://doi.org/10.2307/2347693)

## See also

[`pwranv()`](https://rootcoder007.github.io/crimlab/reference/pwranv.md),
[`pwrsim()`](https://rootcoder007.github.io/crimlab/reference/pwrsim.md),
[`rndtst()`](https://rootcoder007.github.io/crimlab/reference/rndtst.md).

## Examples

``` r
# Table 2.7: delta one standard error, 10 known and 5 questioned
s <- 4e-5
sdd <- s * sqrt(1 / 10 + 1 / 5)
pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01, 0.001))
#>         delta    sd n1 n2 alpha          se     crit        dcrit      power
#> 1 2.19089e-05 4e-05 10  5 0.050 2.19089e-05 1.959964 4.294066e-05 0.17007505
#> 2 2.19089e-05 4e-05 10  5 0.010 2.19089e-05 2.575829 5.643359e-05 0.05770713
#> 3 2.19089e-05 4e-05 10  5 0.001 2.19089e-05 3.290527 7.209183e-05 0.01100431
#>        beta
#> 1 0.8299250
#> 2 0.9422929
#> 3 0.9889957
# fragments per side for 80% power at that difference
pwr2s(sdd, s, power = 0.8)[c("n1", "n2", "power")]
#>   n1 n2    power
#> 1 53 53 0.804999
op <- par(no.readonly = TRUE)
plot(pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01)))

par(op)
```
