# Likelihood ratio of measured evidence

Weighs measurements (a tissue density, a pXRF calcium level, a marker of
antemortem ingestion) under two competing hypotheses, each a normal
model of what the measurement would be: the likelihood ratio is the
probability of the evidence under H1 over that under H2. Its verbal band
follows the usual forensic scale on `|log10 LR|`: 0 none, up to 1 weak,
2 moderate, 3 moderately strong, 4 strong, 6 very strong, above
extremely strong support. The ratio measures support, not the
probability that a hypothesis is true.

## Usage

``` r
preslr(x, m1, s1, m2, s2)
```

## Arguments

- x:

  The measurements: finite numbers.

- m1, s1:

  The mean and standard deviation of a measurement under H1: one number
  each or one per measurement (`s1` positive).

- m2, s2:

  The same under H2.

## Value

A list: `ll1`, `ll2` the log-likelihoods, `llr` their difference (the
natural log of the ratio), `lr` the ratio, `l10` its log10, and
`verbal`, the band and the hypothesis it favours.

## Details

The measurements \\x_1, \dots, x_n\\ are taken as independent, so
\$\$\ell_k = \sum_i \Big\\\log \phi\Big(\frac{x_i -
m\_{ki}}{s\_{ki}}\Big) - \log s\_{ki}\Big\\, \qquad \mathrm{LR} =
\exp(\ell_1 - \ell_2),\$\$ with \\\phi\\ the standard normal density.
The bands, on \\a = \|\log\_{10} \mathrm{LR}\|\\, are: no support either
way at \\a = 0\\, weak for \\0 \< a \le 1\\, moderate to 2, moderately
strong to 3, strong to 4, very strong to 6, extremely strong above 6,
for H1 when \\\mathrm{LR} \> 1\\ and for H2 when below. The ratio is
only as good as the two models: their means and spreads must come from
reference data, not from the case, and correlated measurements count the
same evidence twice.

Errors: `x` not finite; `m1` or `m2` not finite; `s1` or `s2` not
positive; a parameter neither one number nor one per measurement.

The bands are the ENFSI (2015) scale as Aitken and Taroni (2020, ch. 1,
sec. 1.11) give it: 0 to 1, 1 to 2, 2 to 3, 3 to 4, 4 to 6 and above 6
on the base-10 logarithm.

**Notation.** \\m\_{ki}\\, \\s\_{ki}\\ the mean and standard deviation
of measurement \\i\\ under hypothesis \\k\\.

**Algorithm.** Closed form; the ratio is formed from the log
likelihoods, so it is finite where both are.

**Assumptions.** Independent normal measurements under each hypothesis,
with parameters known (from reference data).

## References

ENFSI (2015). *ENFSI Guideline for Evaluative Reporting in Forensic
Science*, approved version 3.0, 8 March 2015. European Network of
Forensic Science Institutes.
<https://enfsi.eu/wp-content/uploads/2016/09/m1_guideline.pdf>

Aitken, C. and Taroni, F. (2020). The history of forensic inference and
statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1.
Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-1](https://doi.org/10.1201/9780367527709-1)

## Examples

``` r
preslr(c(1.9, 2.3, 2.1), m1 = 2, s1 = 0.3, m2 = 1, s2 = 0.4)
#> $ll1
#> [1] 0.2439917
#> 
#> $ll2
#> [1] -11.60169
#> 
#> $llr
#> [1] 11.84569
#> 
#> $lr
#> [1] 139481.2
#> 
#> $l10
#> [1] 5.144516
#> 
#> $verbal
#> [1] "very strong support for H1"
#> 
```
