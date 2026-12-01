# Verbal equivalents of likelihood ratios

Puts each likelihood ratio into the band of a published verbal scale and
gives its words: the ENFSI (2015) scale, the scale of Nordgaard et al.
(2012) used by the Swedish National Forensic Centre, or the grades of
Jeffreys. A verbal scale is a convention for reporting a number; it says
nothing the number does not, and a band cannot be read back as a number.

## Usage

``` r
lrverb(lr, scale = c("enfsi", "nordgaard", "jeffreys"))
```

## Arguments

- lr:

  Likelihood ratios: numbers from 0 (`Inf` allowed, `NA` kept).

- scale:

  `"enfsi"` (the default), `"nordgaard"` or `"jeffreys"`.

## Value

A data frame, one row per ratio: `lr`, `log10lr`, `grade` (the band,
signed by direction where the scale is), `words` (the verbal expression)
and `favours` (`"first"`, `"second"` or `"neither"`).

Errors: `lr` not numbers from 0; an unknown `scale`.

## Setting and notation

\\\mathrm{LR} = P(E \mid H_1) / P(E \mid H_2)\\, the ratio of the
probabilities of the findings under the first and the second
proposition; \\a = \|\log\_{10}\mathrm{LR}\|\\. A ratio above 1 supports
the first proposition, below 1 the second.

## Scales

`"enfsi"` (as given by Aitken and Taroni 2020, section 1.11, and as
[`preslr()`](https://rootcoder007.github.io/crimlab/reference/preslr.md)
bands it): no support at \\a = 0\\; weak for \\0 \< a \le 1\\; moderate
for \\1 \< a \le 2\\; moderately strong to 3; strong to 4; very strong
to 6; extremely strong above 6. `grade` is 0 to 6, negative when the
second proposition is supported.

`"nordgaard"` (Table 1.2 of Aitken and Taroni 2020): +4 for
\\\mathrm{LR} \ge 10^6\\, +3 for \\6000 \le \mathrm{LR} \< 10^6\\, +2
for \\100 \le \mathrm{LR} \< 6000\\, +1 for \\6 \le \mathrm{LR} \<
100\\, 0 for \\1/6 \le \mathrm{LR} \< 6\\, \\-1\\ for \\1/100 \<
\mathrm{LR} \< 1/6\\, \\-2\\ for \\1/6000 \< \mathrm{LR} \le 1/100\\,
\\-3\\ for \\10^{-6} \< \mathrm{LR} \le 1/6000\\ and \\-4\\ for
\\\mathrm{LR} \le 10^{-6}\\. The printed table puts \\\mathrm{LR} =
1/100\\ in both \\-1\\ and \\-2\\; it is given \\-2\\ here, the
reciprocal of the band of 100.

`"jeffreys"` (Table 1.1 of Aitken and Taroni 2020, from Jeffreys 1983),
with Jeffreys's \\K\\ the ratio for the second proposition, \\K =
1/\mathrm{LR}\\: grade 0 (second proposition supported) for
\\\mathrm{LR} \le 1\\; grade \\g = 1, \dots, 4\\ for \\10^{(g - 1)/2} \<
\mathrm{LR} \le 10^{g/2}\\ (not worth more than a bare mention,
substantial, strong, very strong); grade 5 (decisive) above 100. The
printed table uses strict inequalities and leaves the bounds unassigned;
each bound goes to the lower grade here. The scale grades support for
the first proposition only.

## Edge cases

A ratio of 0 or `Inf` takes the extreme band; `NA` gives `NA`.

## Algorithm

\\a\\ computed for each ratio and its band looked up in the scale's
table (closed intervals as stated above).

## Assumptions

None: the words are a convention attached to the number.

## References

Aitken, C. and Taroni, F. (2020). The history of forensic inference and
statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1,
section 1.11, Tables 1.1 and 1.2. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-1](https://doi.org/10.1201/9780367527709-1)

ENFSI (2015). *ENFSI Guideline for Evaluative Reporting in Forensic
Science*. European Network of Forensic Science Institutes.

Nordgaard, A., Ansell, R., Drotz, W. and Jaeger, L. (2012). Scale of
conclusions for the value of evidence. *Law, Probability and Risk*,
11(1), 1-24.
[doi:10.1093/lpr/mgr020](https://doi.org/10.1093/lpr/mgr020)

Jeffreys, H. (1983). *Theory of Probability* (3rd ed.). Clarendon Press,
Oxford.

## See also

[`preslr()`](https://rootcoder007.github.io/crimlab/reference/preslr.md),
[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md).

## Examples

``` r
lrverb(c(0.002, 1, 50, 2e4, 1e7))
#>      lr  log10lr grade                     words favours
#> 1 2e-03 -2.69897    -3 moderately strong support  second
#> 2 1e+00  0.00000     0                no support neither
#> 3 5e+01  1.69897     2          moderate support   first
#> 4 2e+04  4.30103     5       very strong support   first
#> 5 1e+07  7.00000     6  extremely strong support   first
lrverb(c(0.002, 1, 50, 2e4, 1e7), "nordgaard")
#>      lr  log10lr grade                             words favours
#> 1 2e-03 -2.69897    -2                           support  second
#> 2 1e+00  0.00000     0 support neither one nor the other neither
#> 3 5e+01  1.69897     1            support to some extent   first
#> 4 2e+04  4.30103     3                    strong support   first
#> 5 1e+07  7.00000     4          extremely strong support   first
```
