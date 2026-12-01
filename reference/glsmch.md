# Glass elemental comparison: match intervals, t intervals, Hotelling's T2 and simulated match rates

Compares the elemental concentrations of a recovered glass fragment with
replicate measurements of a known source by the ASTM "mean plus or minus
n SD" match interval (E2330, E2927, E2926), by per-element two-sample t
intervals, or by Hotelling's two-sample \\T^2\\ test; and, from a
covariance matrix of the log concentrations, simulates the rate at which
the chosen criterion declares a match when the true means differ by
\\\delta\\ on the log scale (Pan, Chen and Kafadar 2020, sec. 18.3-18.4;
Pan and Kafadar 2018).

## Usage

``` r
glsmch(
  k,
  r,
  nsd = 4,
  rsd = 0.03,
  mthd = c("astm", "t", "t2"),
  level = 0.95,
  log = FALSE,
  sim = NULL
)
```

## Arguments

- k:

  Known-source replicates: a numeric matrix or data frame, one row per
  replicate, one column per element (named or not), at least two rows.

- r:

  Recovered fragment: a matrix of replicates with the columns of `k`, or
  a vector of its mean concentrations (one per element).

- nsd:

  \\k\\, the number of SDs of the match interval: positive. Default `4`.

- rsd:

  \\c\\, the minimum relative SD: at least 0. Default `0.03`.

- mthd:

  `"astm"`, `"t"` or `"t2"`: the criterion. Default `"astm"`.

- level:

  Level of the `"t"` intervals and of the `"t2"` test: one number
  strictly between 0 and 1. Default `0.95`.

- log:

  `TRUE` to compare natural logarithms (all concentrations then
  positive). Default `FALSE`.

- sim:

  `NULL`, or a list with `v` (the covariance matrix of the log
  concentrations, \\p \times p\\, positive definite) and optionally
  `delta` (default `seq(0, 0.3, by = 0.05)`), `nrep` (3), `nsim`
  (10000), `wdf` (`NULL`: no Wishart draw), `tdf` (`Inf`: normal;
  otherwise above 2) and `seed` (`NULL`: R's generator in its current
  state).

## Value

A list of class `glsmch` (plot method: the match rates of `sim` against
`delta`,
[`plot.glsmch()`](https://rootcoder007.github.io/crimlab/reference/frplot.md)):

- tab:

  Data frame by element: `elem`, `mean`, `sd`, `lo`, `hi`, `r`
  (recovered mean), `out` (outside the interval). For `"astm"` the
  interval is the match interval; for `"t"` and `"t2"` it is the t
  interval for the difference of means (`r` then holds the recovered
  mean and `mean` the known one).

- match:

  `TRUE` when the criterion finds no difference.

- t2:

  For `"t2"`: named `stat` (\\T^2\\), `f`, `df1`, `df2`, `p`; otherwise
  `NULL`.

- rate:

  With `sim`: data frame `delta`, `rate`, `se`; otherwise `NULL`.

Errors: non-numeric or missing values; `r` with other columns than `k`;
fewer than two known replicates; non-positive values with `log = TRUE`;
the `t2` conditions above; `sim$v` not a positive-definite p x p matrix.

## Setting and notation

\\p\\ elements (columns). The known source gives \\m\\ replicate vectors
\\x_1, \dots, x_m\\ (rows of `k`), the recovered fragment \\n\\
replicates \\y_1, \dots, y_n\\ (rows of `r`) or only its mean vector.
With `log = TRUE` every concentration is replaced by its natural
logarithm first. For element \\j\\: \\\bar x_j\\, \\s_j\\ the mean and
the standard deviation (divisor \\m - 1\\) of the known replicates,
\\\bar y_j\\ the recovered mean. The estimand of the tests is \\\mu_X -
\mu_Y\\, the difference of the mean concentration vectors; equal means
do not establish a common source.

## ASTM match interval (mthd = "astm")

\$\$s_j^\* = \max(c\\\bar x_j, s_j) \text{ (raw) or } \max(c, s_j)
\text{ (log)}, \quad L_j = \bar x_j - k s_j^\*, \quad U_j = \bar x_j + k
s_j^\*,\$\$ with \\k\\ = `nsd` (4 for E2330 and E2927, 3 for E2926) and
\\c\\ = `rsd` (0.03: the "minimum SD"; on the log scale a relative SD of
3 percent is an absolute 0.03, as in Pan and Kafadar's step 3). The
fragments are "indistinguishable" (`match = TRUE`) when \\L_j \le \bar
y_j \le U_j\\ for every \\j\\. The interval uses the SD, not a standard
error, and ignores the recovered fragment's own variation and the
correlation between elements; it has no stated error rate.

## t intervals (mthd = "t")

For each element the pooled two-sample interval for \\\mu\_{Xj} -
\mu\_{Yj}\\, \$\$\bar x_j - \bar y_j \pm t\_{m + n - 2, (1 +
\gamma)/2}\\ s\_{pj} \sqrt{1/m + 1/n}, \quad s\_{pj}^2 = \frac{(m - 1)
s\_{xj}^2 + (n - 1) s\_{yj}^2}{m + n - 2},\$\$ \\\gamma\\ = `level` (the
handbook compares 0.95, 0.998 and 0.999); `match` when every interval
holds 0. The handbook shows these intervals (Fig. 18.9) without printing
their formula; the pooled form above is the textbook one and is this
function's choice. No multiplicity adjustment is made.

## Hotelling's T2 (mthd = "t2")

With \\S_p\\ the pooled covariance matrix (divisor \\m + n - 2\\) and
\\d = \bar x - \bar y\\, \$\$T^2 = \frac{m n}{m + n} d^\top S_p^{-1} d,
\quad F = \frac{m + n - p - 1}{(m + n - 2) p} T^2 \sim F\_{p, m + n -
p - 1}\$\$ under \\H_0: \mu_X = \mu_Y\\, exactly for normal replicates
with a common covariance (Hotelling 1931); `p` is the upper tail.
`match` when \\p \> 1 - \gamma\\. Needs \\m + n - 2 \ge p\\ and \\S_p\\
of full rank; the handbook's point is that casework rarely has them.

## Simulated match rates (sim)

`sim` gives \\V\\, a \\p \times p\\ covariance of the log concentrations
of one replicate. For each \\\delta\\ and each of `nsim` runs (Pan, Chen
and Kafadar 2020, sec. 18.4.1, steps 1-6): (2) when `wdf` is given,
\\\hat V_1, \hat V_2\\ are drawn independently as \\W / \nu\\, \\W \sim
\mathrm{Wishart}\_p(\nu, V)\\, \\\nu\\ = `wdf`, so that their mean is
\\V\\; otherwise both are \\V\\; (3) `nrep` known replicates from
\\N_p(0, \hat V_1)\\; (5) `nrep` recovered replicates from \\N_p(\delta
\mathbf{1}, \hat V_2)\\; (4, 6) the criterion `mthd`, on the log scale,
decides match or not. The rate is the share of matches; its binomial
standard error is \\\sqrt{r(1 - r)/N}\\. With `tdf` = \\\nu_t\\ finite,
each replicate is multivariate t instead: \\Z \sqrt{\nu_t / C}\\, \\Z
\sim N_p(0, \hat V (\nu_t - 2)/\nu_t)\\, \\C \sim \chi^2\_{\nu_t}\\, so
that its covariance is \\\hat V\\. The handbook says only that
t-distributed data were used; this scaling (and a shared \\C\\ across
the elements of one replicate) is this function's choice, so rates under
t need not equal the published tables. The rate at \\\delta = 0\\ is one
minus the false exclusion rate; at \\\delta \> 0\\ it is the false
inclusion rate for that difference. A relative difference of
\\e^\delta - 1\\ on the raw scale corresponds to \\\delta\\.

## Edge cases and what is not done

Zero SDs are floored by `rsd`; negative lower limits are kept as
computed. `t` and `t2` need replicates of the recovered fragment (a
matrix `r`); `t2` refuses \\m + n - 2 \< p\\ and a singular pooled
covariance (naming the reason). Missing values are refused. Estimating
\\V\\ from a database (pooled within-sample covariances) is left to the
user. Likelihood ratios for glass are in
[`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md) and
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md).

## Algorithm

Closed forms for the three criteria (\\T^2\\ through the Cholesky factor
of \\S_p\\, refused when it fails). The simulation draws, for each
\\\delta\\ and run, the Wishart matrices (when `wdf` is given,
`rWishart`) and the normal or t replicates from R's generator (`rnorm`,
`rchisq`), then applies the criterion: \\O(\mathrm{nsim}\\
\mathrm{nrep}\\ p^2)\\ per \\\delta\\.

## Assumptions

Replicates independent within each source; for the t intervals and
\\T^2\\, normal replicates with a common variance (covariance) in the
two sources; the simulated rates assume the given covariance \\V\\ and a
constant shift \\\delta\\ on every element.

## References

Pan, K., Chen, J. and Kafadar, K. (2020). Forensic glass evidence. In
Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
Forensic Statistics*, 411-442. Chapman and Hall/CRC, Boca Raton. Table
18.1 and sections 18.3-18.4.
[doi:10.1201/9780367527709-18](https://doi.org/10.1201/9780367527709-18)

Pan, K. and Kafadar, K. (2018). Statistical modeling and analysis of
trace element concentrations in forensic glass evidence. *Annals of
Applied Statistics*, 12(2), 788-814.
[doi:10.1214/18-AOAS1180](https://doi.org/10.1214/18-AOAS1180)

Hotelling, H. (1931). The generalization of Student's ratio. *Annals of
Mathematical Statistics*, 2(3), 360-378.
[doi:10.1214/aoms/1177732979](https://doi.org/10.1214/aoms/1177732979)

## See also

[`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md),
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md),
[`tfrp()`](https://rootcoder007.github.io/crimlab/reference/tfrp.md)

## Examples

``` r
k <- rbind(c(30500, 2217, 206), c(30110, 2150, 194), c(30580, 2226, 208))
colnames(k) <- c("Mg", "Al", "Ti")
glsmch(k, c(30400, 2321, 240))
#> $tab
#>   elem       mean         sd         lo         hi     r   out
#> 1   Mg 30396.6667 251.462390 26749.0667 34044.2667 30400 FALSE
#> 2   Al  2197.6667  41.525093  1933.9467  2461.3867  2321 FALSE
#> 3   Ti   202.6667   7.571878   172.3792   232.9542   240  TRUE
#> 
#> $match
#> [1] FALSE
#> 
#> $t2
#> NULL
#> 
#> $rate
#> NULL
#> 
v <- diag(0.04^2, 3)
glsmch(k, c(30400, 2321, 240), log = TRUE,
       sim = list(v = v, delta = c(0, 0.1, 0.2), nsim = 500, seed = 1))
#> $tab
#>   elem      mean          sd        lo        hi         r   out
#> 1   Mg 10.322065 0.008290422 10.202065 10.442065 10.322198 FALSE
#> 2   Al  7.695032 0.018995034  7.575032  7.815032  7.749753 FALSE
#> 3   Ti  5.311091 0.037750950  5.160087  5.462095  5.480639  TRUE
#> 
#> $match
#> [1] FALSE
#> 
#> $t2
#> NULL
#> 
#> $rate
#>   delta  rate          se
#> 1   0.0 1.000 0.000000000
#> 2   0.1 0.616 0.021750586
#> 3   0.2 0.006 0.003453694
#> 
```
