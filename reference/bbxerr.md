# Error rates of a black-box study, with inconclusives

The false positive and false negative rates of examiners' conclusions on
pairs of known truth (fingerprints, firearms, handwriting, hair), under
the three ways of counting inconclusive conclusions that the literature
argues over, with exact two-sided intervals, the one-sided upper bound
PCAST (2016) asks for, the likelihood ratios of a positive and of a
negative conclusion (Kaye 2020, equation 10.1) with the intervals of
Simel et al. (1991), the likelihood ratio of every category of
conclusion, and, with examiners identified, intervals from resampling
examiners.

## Usage

``` r
bbxerr(
  truth,
  call,
  examiner = NULL,
  pos = "id",
  neg = "excl",
  inc = c("exclude", "include", "error"),
  level = 0.95,
  nboot = 0,
  seed = NULL,
  narm = FALSE
)
```

## Arguments

- truth:

  Whether each pair is mated: `TRUE`/`FALSE` or 1/0.

- call:

  The conclusion of each response: labels.

- examiner:

  `NULL` (no resampling of examiners), or the examiner of each response:
  labels.

- pos, neg:

  The labels of an identification and of an exclusion. Defaults
  `pos = "id"`, `neg = "excl"`.

- inc:

  How inconclusives count: `"exclude"` (the default), `"include"` or
  `"error"`.

- level:

  The confidence level. Default `0.95`.

- nboot:

  The number of examiner resamples, 0 for none. Default `0`.

- seed:

  `NULL` (one is drawn from R's generator) or a whole number from 0 to
  2147483647.

- narm:

  `TRUE` to drop responses with a missing value. Default `FALSE`.

## Value

A list: `rate`, a data frame (`kind` `"fpr"`/`"fnr"`, `x`, `n`, `est`,
`lo`, `hi`, `up`, and `blo`, `bhi` with resampling); `lr`, a data frame
(`kind` `"lr+"`/`"lr-"`, `est`, `lo`, `hi`, `meth`); `cat`, a data frame
(`call`, in byte order, `mated`, `nonmated`, `lr`, `lo`, `hi`); `inc`;
`seed`, the seed of the resampling (drawn when `seed` is `NULL`; `NULL`
without resampling).

## Details

Errors: lengths that differ; a truth that is not logical or 0/1; no
mated or no non-mated response; missing values without `narm`; `nboot`
above 0 without `examiner`.

## Setting and notation

Each response has a truth (mated: same source, or non-mated) and a
conclusion: `pos` (identification), `neg` (exclusion) or anything else
(inconclusive). Among \\n_m\\ mated responses \\t_p\\ are `pos`, \\f_n\\
`neg` and \\i_m\\ inconclusive; among \\n_n\\ non-mated, \\f_p\\ `pos`,
\\t_n\\ `neg` and \\i_n\\ inconclusive.

## Estimators

`inc = "exclude"` (conclusive responses only, Kaye 2020, Table 2.2):
\\\mathrm{FPR} = f_p / (f_p + t_n)\\, \\\mathrm{FNR} = f_n / (f_n +
t_p)\\; `"include"` (inconclusives as correct non-errors): \\f_p /
n_n\\, \\f_n / n_m\\; `"error"` (inconclusives as errors): \\(f_p +
i_n)/n_n\\, \\(f_n + i_m)/n_m\\. Each is \\x / n\\ with \\x\\ and \\n\\
as listed in `rate`. The likelihood ratios of a positive and of a
negative conclusion are \$\$\mathrm{LR}^+ = \frac{1 -
\mathrm{FNR}}{\mathrm{FPR}}, \qquad \mathrm{LR}^- =
\frac{\mathrm{FNR}}{1 - \mathrm{FPR}}\$\$ (equation 10.1 of Kaye 2020),
and, for every category \\c\\ of conclusion (`cat`), \\\mathrm{LR}\_c =
(x\_{mc}/n_m)/(x\_{nc}/n_n)\\, the chance of that conclusion for mated
over non-mated pairs, all responses counted.

## Intervals

Rates: two-sided Clopper-Pearson, \\\[B^{-1}(\alpha/2; x, n - x + 1),
B^{-1}(1 - \alpha/2; x + 1, n - x)\]\\, \\\alpha = 1 - \mathrm{level}\\;
`up` is the one-sided bound \\B^{-1}(\mathrm{level}; x + 1, n - x)\\.
Ratios \\(a/n_1)/(b/n_0)\\: Simel et al. (1991), normal on the log scale
with \$\$\widehat{\mathrm{se}}(\log \mathrm{LR}) = \sqrt{1/a - 1/n_1 +
1/b - 1/n_0},\$\$ (for \\\mathrm{LR}^+\\, \\a = n_1 -
x\_{\mathrm{FNR}}\\, \\b = x\_{\mathrm{FPR}}\\; for \\\mathrm{LR}^-\\,
\\a = x\_{\mathrm{FNR}}\\, \\b = n_0 - x\_{\mathrm{FPR}}\\). When \\b =
0\\ (no false positive) \\\mathrm{LR}^+ = \infty\\: `lo` is then \\(1 -
\mathrm{FNR})/\mathrm{up}\\ with `up` the one-sided bound of the FPR,
`hi` is `Inf` and `meth` says `"bound"`; other zero cells give `NA`
limits. With `examiner` and `nboot` above 0, `blo` and `bhi` are
percentile limits (quantiles of type 7) of the rates over `nboot`
resamples of whole examiners with replacement (draws from
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at `seed`, so the command line gives the same numbers), which respect
the dependence of one examiner's responses that the binomial intervals
ignore.

## Algorithm

Counts by truth and conclusion, then the closed forms above (beta
quantiles by [`qbeta()`](https://rdrr.io/r/stats/Beta.html)). The
resampling: the \\K\\ examiners sorted (byte order), \\u\\ =
`cunif(nboot * K, seed)`, and in draw \\b\\ examiner \\\lfloor
u\_{(b-1)K + k} K \rfloor + 1\\ taken for \\k = 1, \dots, K\\, all of
that examiner's responses included; the rates of each draw (`NaN` when a
denominator is 0, left out of the quantiles), and the type-7 quantiles
at \\\alpha/2\\ and \\1 - \alpha/2\\. \\O(n\\\mathrm{nboot})\\.

## Assumptions

Responses independent for the binomial intervals; the study's pairs and
examiners represent casework. No choice of denominator is neutral: one
call reports one `inc`, so run the three side by side to see what the
choice does. A beta-binomial model of examiner heterogeneity is not
fitted.

## References

Kaye, D. H. (2020). Frequentist methods for statistical inference. In
Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
Forensic Statistics*, chapter 2, section 2.4, Tables 2.2 and 2.3.
Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-2](https://doi.org/10.1201/9780367527709-2)

Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same
handbook, chapter 10, section 10.3.3, equation 10.1.
[doi:10.1201/9780367527709-10](https://doi.org/10.1201/9780367527709-10)

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In the same handbook,
chapter 13, section 13.5.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

Simel, D. L., Samsa, G. P. and Matchar, D. B. (1991). Likelihood ratios
with confidence: sample size estimation for diagnostic test studies.
*Journal of Clinical Epidemiology*, 44(8), 763-770.
[doi:10.1016/0895-4356(91)90128-v](https://doi.org/10.1016/0895-4356%2891%2990128-v)

## See also

[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md),
[`lrfpp()`](https://rootcoder007.github.io/crimlab/reference/lrfpp.md).

## Examples

``` r
# the latent print responses of Ulery et al. (2011), value for ID
truth <- rep(c(TRUE, FALSE), c(3663 + 1856 + 450, 6 + 455 + 3622))
call <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
            c(3663, 1856, 450, 6, 455, 3622))
bbxerr(truth, call)$rate
#>   kind   x    n         est          lo          hi          up
#> 1  fpr   6 3628 0.001653804 0.000607151 0.003596133 0.003261539
#> 2  fnr 450 4113 0.109409190 0.100027836 0.119349294 0.117743222
bbxerr(truth, call, inc = "include")$lr
#>   kind          est          lo           hi  meth
#> 1  lr+ 629.19743676 282.8306952 1.399740e+03 simel
#> 2  lr-   0.07550046   0.0690816 8.251575e-02 simel
```
