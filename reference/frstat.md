# FRStat: the ratio of the two error rates at an observed score

The statistic of the U.S. Defense Forensic Science Center (Swofford et
al. 2018) for a friction-ridge comparison: at the observed similarity
score of a case, the share of same-source (mated) comparisons that score
as low or lower (the rate of erroneous exclusion if the score were the
threshold) over the share of different-source (non-mated) comparisons
that score as high or higher (the rate of erroneous identification).
Neumann et al. (2020, sec. 13.6) explain why this ratio of tail
probabilities is not a likelihood ratio, nor a score-based likelihood
ratio: it is returned with its two rates so that it is not read as one.

## Usage

``` r
frstat(x, same, diff, mthd = c("emp", "gauss"), dir = c("high", "low"))
```

## Arguments

- x:

  The case scores: finite numbers.

- same, diff:

  Calibration scores of mated and non-mated pairs: finite numbers, at
  least two each.

- mthd:

  `"emp"` (empirical tails) or `"gauss"` (normal tails). Default
  `"emp"`.

- dir:

  `"high"` (larger scores more similar) or `"low"` (a distance). Default
  `"high"`.

## Value

A data frame, one row per case score: `x`, `pex` (the rate of erroneous
exclusion), `pid` (the rate of erroneous identification), `ratio` and
`log10ratio`.

Errors: non-finite scores; fewer than two scores in a class; with
`"gauss"`, a class whose scores do not vary.

## Setting and notation

Calibration scores \\s_1, \dots, s\_{N_s}\\ of mated and \\d_1, \dots,
d\_{N_d}\\ of non-mated pairs, from a design that samples one random
pair per comparison (the common-source sampling of sec. 13.4.2.1); a
case score \\x\\. With `dir = "high"` a larger score means more similar.

## Estimators

\$\$\mathrm{FRStat}(x) = \frac{\hat P(S \le x \mid \text{mated})}{\hat
P(S \ge x \mid \text{non-mated})} =
\frac{\mathrm{pex}(x)}{\mathrm{pid}(x)}.\$\$ `mthd = "emp"`: the
empirical shares, \\\mathrm{pex} = N_s^{-1} \sum_i 1(s_i \le x)\\,
\\\mathrm{pid} = N_d^{-1} \sum_j 1(d_j \ge x)\\; a ratio with
\\\mathrm{pid} = 0\\ is `Inf` (0/0 is `NaN`). `mthd = "gauss"`: normal
tails with the class means and standard deviations (divisor \\N - 1\\),
\\\mathrm{pex} = \Phi((x - \hat\mu_s)/\hat\sigma_s)\\, \\\mathrm{pid} =
1 - \Phi((x - \hat\mu_d)/\hat\sigma_d)\\, computed with the upper tail
directly so that small rates keep their digits. Swofford et al. fit
other parametric families chosen by a Kolmogorov-Smirnov test; Neumann
et al. note that such a test does not check the tails that the ratio
depends on. With `dir = "low"` (a distance) the inequalities are
reversed: \\\hat P(S \ge x \mid \text{mated}) / \hat P(S \le x \mid
\text{non-mated})\\.

## Assumptions and what is not done

The calibration pairs represent the case's conditions; the statistic
addresses common-source propositions only and takes no account of the
rarity of the features of the trace (Neumann et al. 2020, limitations 1
to 3). No interval is computed. Ties at \\x\\ count in both tails.

## References

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In Banks, D., Kafadar, K.,
Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
chapter 13, section 13.6. Chapman and Hall/CRC, Boca Raton. ISBN
978-1-138-29540-7.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

Swofford, H. J., Koertner, A. J., Zemp, F., Ausdemore, M., Liu, A. and
Salyards, M. J. (2018). A method for the statistical interpretation of
friction ridge skin impression evidence: method development and
validation. *Forensic Science International*, 287, 113-126.
[doi:10.1016/j.forsciint.2018.03.043](https://doi.org/10.1016/j.forsciint.2018.03.043)

## See also

[`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)
(score-based likelihood ratios),
[`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md),
[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md).

## Examples

``` r
set.seed(1)
s <- rnorm(200, 2)
d <- rnorm(500, -1)
frstat(c(0, 1, 2), s, d)
#>   x   pex   pid        ratio log10ratio
#> 1 0 0.005 0.156   0.03205128 -1.4941546
#> 2 1 0.135 0.022   6.13636364  0.7879111
#> 3 2 0.530 0.002 265.00000000  2.4232459
frstat(c(0, 1, 2), s, d, "gauss")
#>   x        pex        pid       ratio log10ratio
#> 1 0 0.01423028 0.16098637   0.0883943 -1.0535758
#> 2 1 0.13251836 0.02604598   5.0878619  0.7065353
#> 3 2 0.48474346 0.00189982 255.1523752  2.4067996
```
