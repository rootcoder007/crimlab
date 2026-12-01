# Detection error trade-off (DET) curve and equal error rate

The miss and false-alarm rates of a comparison system at every threshold
of its scores (or log likelihood ratios), the equal error rate of the
ROC convex hull, and precision and recall at each threshold; plots of
the DET curve, of the histograms of the scores by class (the four panels
of Ramos et al. 2020, Figure 7.3, without ROC and calibration, which
[`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md)
and
[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md)
cover) and of precision and recall against the threshold (VanderPlas et
al. 2020, Figure 16.8).

## Usage

``` r
detcrv(same, diff)

# S3 method for class 'detcrv'
plot(
  x,
  type = c("det", "hist", "pr"),
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)
```

## Arguments

- same, diff:

  Scores (or log likelihood ratios) of same-source and different-source
  comparisons: finite numbers, at least one each.

- x:

  A `detcrv` result.

- type:

  `"det"` (the default: miss against false-alarm rate on normal-deviate
  scales, with the EER marked), `"hist"` (histograms of the scores of
  the two classes) or `"pr"` (precision and recall against the
  threshold).

- ...:

  Further graphical arguments.

- main, col, pal:

  The title, colours and palette, as for the package's other plots.

## Value

A list of class `detcrv`: `tab`, a data frame with one row per
threshold: `thr`, `pfa`, `pmiss`, `prec`, `rec`; `eer`; `hull`, a data
frame `pfa`, `pmiss` of the hull vertices; `same`, `diff`.

Errors: non-finite scores; an empty class.

## Setting and notation

Scores \\s_1, \dots, s\_{N_s}\\ of same-source (target) and \\d_1,
\dots, d\_{N_d}\\ of different-source (non-target) comparisons; a larger
score supports the same source. At threshold \\t\\ the system decides
"same source" when the score exceeds \\t\\.

## Estimators

\$\$P\_\mathrm{miss}(t) = \frac{1}{N_s} \sum_i 1(s_i \le t), \qquad
P\_\mathrm{fa}(t) = \frac{1}{N_d} \sum_j 1(d_j \> t),\$\$ for \\t =
-\infty\\ and every distinct score, so the points run from
\\(P\_\mathrm{fa}, P\_\mathrm{miss}) = (1, 0)\\ to \\(0, 1)\\. Recall is
\\1 - P\_\mathrm{miss}\\ and precision \\\mathrm{TP} / (\mathrm{TP} +
\mathrm{FP})\\ with \\\mathrm{TP} = N_s (1 - P\_\mathrm{miss})\\,
\\\mathrm{FP} = N_d P\_\mathrm{fa}\\ (`NA` where nothing is called same
source); precision depends on the ratio \\N_s / N_d\\ of the set, so it
describes casework only where that ratio is the casework one.

The equal error rate is that of the ROC convex hull (ROCCH-EER; Brummer
and du Preez 2006): \$\$\mathrm{EER} = \max\_{w \in \[0, 1\]} \min_t
\\w\\P\_\mathrm{fa}(t) + (1 - w)\\P\_\mathrm{miss}(t)\\,\$\$ the point
where the lower convex hull of the points crosses \\P\_\mathrm{fa} =
P\_\mathrm{miss}\\. It is the largest error a threshold set for the
worst prior can be held to, and is defined for ties and for few scores,
unlike the crossing of the step curves (Martin et al. 1997). The hull
holds the two trivial decisions (always or never same source), so the
EER is at most 1/2.

## Algorithm

Sort the pooled scores once, \\O((N_s + N_d)\log(N_s + N_d))\\; the
lower hull by Andrew's monotone chain over the points in increasing
\\P\_\mathrm{fa}\\; the EER by linear interpolation on the hull edge
where \\P\_\mathrm{miss} - P\_\mathrm{fa}\\ changes sign.

## Assumptions

Comparisons independent and representative of casework; the curve
measures discrimination only: a set of likelihood ratios with a good DET
curve can be badly calibrated (Ramos et al. 2020, sec. 7.4). No interval
is computed.

## References

Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
Validation of forensic automatic likelihood ratio methods. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 7, section 7.4, Figure 7.3. Chapman and Hall/CRC,
Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-7](https://doi.org/10.1201/9780367527709-7)

VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
(2020). An introduction to firearms examination for researchers in
statistics. In the same handbook, chapter 16, section 16.4, Figure 16.8.
[doi:10.1201/9780367527709-16](https://doi.org/10.1201/9780367527709-16)

Martin, A., Doddington, G., Kamm, T., Ordowski, M. and Przybocki, M.
(1997). The DET curve in assessment of detection task performance.
*Proceedings of Eurospeech 1997*, 1895-1898.
[doi:10.21437/eurospeech.1997-504](https://doi.org/10.21437/eurospeech.1997-504)

Brummer, N. and du Preez, J. (2006). Application-independent evaluation
of speaker detection. *Computer Speech and Language*, 20(2-3), 230-275.
[doi:10.1016/j.csl.2005.08.001](https://doi.org/10.1016/j.csl.2005.08.001)

## See also

[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md),
[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md),
[`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md),
[`cmcnt()`](https://rootcoder007.github.io/crimlab/reference/cmcnt.md).

## Examples

``` r
set.seed(1)
r <- detcrv(rnorm(200, 2), rnorm(300))
r$eer
#> [1] 0.1423333
op <- par(no.readonly = TRUE)
plot(r)

plot(r, type = "hist")

plot(r, type = "pr")

par(op)
```
