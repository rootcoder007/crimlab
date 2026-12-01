# Validation metrics of a set of likelihood ratios

The performance of a likelihood-ratio system on a validation set of
same-source and different-source comparisons, in the metrics of Ramos et
al. (2020): the log-likelihood-ratio cost and its split into
discrimination and calibration, the quadratic (Brier) score, the rates
of misleading evidence with exact intervals, the area under the ROC
curve with its DeLong interval, the equal error rate of the ROC convex
hull, the DET points, the observed rates of strong misleading evidence
beside the bound \\1/k\\, and the calibrated ratio of each reported one.
The metrics describe the validation set; they speak to a case only as
far as the set resembles it.

## Usage

``` r
lrperf(same, diff, p0 = 0.5, k = c(10, 100, 1000), level = 0.95)
```

## Arguments

- same, diff:

  Likelihood ratios from same-source and different-source comparisons:
  positive finite numbers.

- p0:

  The prior of the same-source proposition for `brier`, in (0, 1).
  Default `0.5`.

- k:

  The thresholds of `bound`: numbers from 1. Default `c(10, 100, 1000)`.

- level:

  The confidence level of the intervals. Default `0.95`.

## Value

A list: `stat`, a named vector (`cllr`, `min`, `cal`, `brier`, `auc`,
`auclo`, `auchi`, `eer`); `rme`, a data frame (`kind`, `n`, `x`, `rate`,
`lo`, `hi`); `det`, a data frame (`log10lr`, the threshold; `fpr`;
`fnr`); `bound`, a data frame (`k`, `diff`, `same`, `bound`); `cal`, a
data frame (`src`, `lr`, `cal`).

Errors: either set empty or not positive finite numbers; `p0`, `k` or
`level` out of range.

## Setting and notation

\\N_s\\ same-source ratios \\\mathrm{LR}\_i\\ and \\N_d\\
different-source ratios \\\mathrm{LR}\_j\\; a prior \\\pi_0\\ for the
same-source proposition and the posterior \\P = \pi_0 \mathrm{LR} /
(\pi_0 \mathrm{LR} + 1 - \pi_0)\\.

## Metrics

`cllr`, `min`, `cal`: as
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md)
(bits). `brier`: the quadratic rule of equation 7.2 of Ramos et al.
(2020), averaged within each class and weighted by the prior, \$\$B =
\frac{\pi_0}{N_s} \sum_i (1 - P_i)^2 + \frac{1 - \pi_0}{N_d} \sum_j
P_j^2.\$\$ Rates of misleading evidence (`rme`): \\\\\\\mathrm{LR}\_i \<
1\\ / N_s\\ and \\\\\\\mathrm{LR}\_j \> 1\\ / N_d\\, with two-sided
Clopper-Pearson intervals at `level`. `auc`: \\\hat A = (N_s N_d)^{-1}
\sum\_{i,j} \psi(\mathrm{LR}\_i, \mathrm{LR}\_j)\\, \\\psi\\ 1 when the
first is larger, 1/2 when equal, 0 otherwise. `eer`: on the DET points
\\(F_t, M_t) = (\\\\\mathrm{LR}\_j \ge t\\/N_d, \\\\\mathrm{LR}\_i \<
t\\/N_s)\\ for every threshold \\t\\, with \\(1, 0)\\ and \\(0, 1)\\,
the lower convex hull is taken and `eer` is the false-alarm rate where
the hull meets \\F = M\\; it equals \\\max\_\pi \min_t \\\pi M_t + (1 -
\pi) F_t\\\\ (the ROCCH-EER of Brummer and du Preez 2006). `bound`: for
each \\k\\, the observed \\\\\\\mathrm{LR}\_j \ge k\\/N_d\\ and
\\\\\\\mathrm{LR}\_i \le 1/k\\/N_s\\ beside \\1/k\\, which bounds both
for ratios that are calibrated (Royall's bound, as Kaye 2020 gives it).
`cal`: each ratio and its value after
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md).

## Variance and intervals

The DeLong variance of \\\hat A\\: with \\V_i = N_d^{-1} \sum_j
\psi(\mathrm{LR}\_i, \mathrm{LR}\_j)\\ and \\W_j = N_s^{-1} \sum_i
\psi(\mathrm{LR}\_i, \mathrm{LR}\_j)\\, \$\$\widehat{\mathrm{Var}}(\hat
A) = \frac{s_V^2}{N_s} + \frac{s_W^2}{N_d},\$\$ \\s^2\\ the sample
variances (divisor \\n - 1\\; a term is 0 when its set holds one ratio);
the interval is \\\hat A \pm z \widehat{\mathrm{se}}\\, cut to \\\[0,
1\]\\. The other metrics have no interval here.

## Assumptions

Independent comparisons whose ground truth is known. Comparisons sharing
items (the usual design of a validation set) are dependent and the
intervals understate the uncertainty. The intervals are for the
validation set's sampling, not for its relevance to a case. `min` and
`cal` use calibration fitted to the same data, so `min` flatters the
system.

## Algorithm

Closed forms for the costs and rates; the calibration by the
pool-adjacent-violators fit of
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md);
the AUC over all pairs of ratios (the Mann-Whitney statistic) with
DeLong's variance; the ROC convex hull of the sorted ratios for the
equal error rate; exact (Clopper-Pearson) intervals by the beta
quantiles.

## References

Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
Validation of forensic automatic likelihood ratio methods. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 7, section 7.3. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-7](https://doi.org/10.1201/9780367527709-7)

Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same
handbook, chapter 10, section 10.3.3.
[doi:10.1201/9780367527709-10](https://doi.org/10.1201/9780367527709-10)

Brummer, N. and du Preez, J. (2006). Application-independent evaluation
of speaker detection. *Computer Speech and Language*, 20(2-3), 230-275.
[doi:10.1016/j.csl.2005.08.001](https://doi.org/10.1016/j.csl.2005.08.001)

DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988). Comparing
the areas under two or more correlated receiver operating characteristic
curves: a nonparametric approach. *Biometrics*, 44(3), 837-845.
[doi:10.2307/2531595](https://doi.org/10.2307/2531595)

## See also

[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md),
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md),
[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md),
[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md).

## Examples

``` r
r <- lrperf(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
r$stat
#>      cllr       min       cal     brier       auc     auclo     auchi       eer 
#> 0.4239265 0.2500000 0.1739265 0.1056345 0.9375000 0.7642620 1.0000000 0.1250000 
r$rme
#>   kind n x rate          lo        hi
#> 1 same 4 1 0.25 0.006309463 0.8058796
#> 2 diff 4 1 0.25 0.006309463 0.8058796
```
