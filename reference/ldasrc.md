# Search for a less discriminatory alternative among candidate models

Among candidate risk models scored on the same cases, those whose loss
is within `eps` of the best form a near-optimal set; `ldasrc()` reports
the member with the smallest disparity between groups (a less
discriminatory alternative, in the sense of disparate-impact law) and
how far the disparity ranges among models that predict equally well
(model multiplicity; Black, Raghavan and Barocas 2022).

## Usage

``` r
ldasrc(
  pred,
  y,
  grp,
  eps = 0.01,
  loss = c("brier", "err", "cost"),
  disp = c("dfpr", "dtpr", "dp", "di"),
  cut = 0.5,
  base = NULL,
  cost = c(fp = 1, fn = 1),
  nboot = 0,
  seed = NULL,
  level = 0.95,
  narm = FALSE
)
```

## Arguments

- pred:

  The candidate models' predictions: a numeric matrix or data frame, one
  column per model, one row per case (probabilities from 0 to 1, or
  0/1).

- y:

  The outcomes: 0 or 1.

- grp:

  The groups: labels, or a list of label vectors.

- eps:

  The tolerance on the loss defining the near-optimal set. Default
  `0.01`.

- loss:

  `"brier"`, `"err"` or `"cost"`. Default `"brier"`.

- disp:

  `"dfpr"`, `"dtpr"`, `"dp"` or `"di"`. Default `"dfpr"`.

- cut:

  The cut: a case is flagged when its prediction is at least `cut`.
  Default `0.5`.

- base:

  The base group: `NULL` for the first, a label or a position.

- cost:

  The costs of a false positive and a false negative, for
  `loss = "cost"`: two numbers from 0 (named `fp`, `fn`, or in that
  order). Default `c(fp = 1, fn = 1)`.

- nboot, seed, level, narm:

  As in
  [`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md).
  Defaults `nboot = 0`, `level = 0.95`, `narm = FALSE`.

## Value

An object of class `ldasrc`, a list: `tab`, one row per model: `model`,
`loss`, `disp`, `near` (in the near-optimal set), `best`, `alt`; `best`
and `alt`, the two models' names; `range`, the smallest and largest
disparity in the near-optimal set; `gaps`, a matrix of the gaps (models
by non-base groups); `boot` with `nboot`; `base`, `n`, `ndrop`.

## Setting and notation

Cases \\i = 1, \dots, n\\ with outcome \\y_i \in \\0, 1\\\\, group
\\g_i\\ (base group \\b\\), and \\J\\ candidate models with predictions
\\p\_{ij}\\ (column \\j\\ of `pred`; probabilities, or 0/1 decisions),
decisions \\\delta\_{ij} = 1\\p\_{ij} \ge t\\\\, \\t\\ = `cut`. The
predictions should be out of sample (held-out or cross-fitted):
`ldasrc()` takes them as given and does not refit anything.

## Estimator

Loss of model \\j\\: `"brier"` \\L_j = n^{-1}\sum_i (p\_{ij} - y_i)^2\\;
`"err"` \\n^{-1}\sum_i 1\\\delta\_{ij} \ne y_i\\\\; `"cost"`
\\n^{-1}\sum_i (c\_{fp} \delta\_{ij}(1 - y_i) + c\_{fn} (1 -
\delta\_{ij}) y_i)\\. Disparity of model \\j\\ for group \\g\\: with
\\r_g\\ the share flagged (`"dp"`, `"di"`), the true positive rate
(`"dtpr"`) or the false positive rate (`"dfpr"`) of group \\g\\, the gap
\\r_g - r_b\\ or, for `"di"`, the ratio \\r_g / r_b\\; with more than
two groups the model's disparity \\D_j\\ is the gap of largest size (for
`"di"`, the ratio farthest from 1 on the log scale), signed. The
near-optimal set \$\$S\_\varepsilon = \\j : L_j \le \min_k L_k +
\varepsilon\\,\$\$ the best model \\j^\* = \arg\min L_j\\ (the first on
ties) and the alternative \\j^\dagger = \arg\min\_{j \in S\_\varepsilon}
\|D_j\|\\ (\\\|\log D_j\|\\ for `"di"`; ties broken by the smaller loss,
then the first). `range` is the smallest and largest \\D_j\\ over
\\S\_\varepsilon\\.

## Variance

With `nboot` \\\> 0\\, cases are drawn with replacement (paired: the
same cases for every model) and `boot` gives, for the alternative
against the best model, the difference in loss `dloss` \\=
L\_{j^\dagger} - L\_{j^\*}\\ and in disparity `ddisp`, with the
replicates' standard deviation, percentile interval and the normal
p-value of est / se. The models compared are those chosen on the full
data (the selection itself is not redone in each replicate, so the
interval does not account for it).

## Assumptions and what is not done

The search covers only the candidates given: a model outside them may be
better on both counts. Whether an alternative is legally "less
discriminatory" and "equally effective" is a legal question the numbers
inform but do not settle. Losses on the data used to fit the models
favour overfitted ones.

## Edge cases

A rate with an empty denominator (no case with \\y = 0\\ in a group, for
`"dfpr"`) makes the disparity `NaN`; such a model is never the
alternative. Missing values: refused unless `narm = TRUE`. Groups are
sorted as
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
sorts them.

## Relation to other functions

The disparities are the gaps `dp`, `dtpr`, `dfpr` and ratio `di` of
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
(against a fixed base group).

## Algorithm

The loss and disparity of every model in closed form (\\O(n J)\\), the
set and the choices by the rules above; with `nboot`, each replicate one
draw of \\n\\ case indices (from `seed`) applied to both chosen models.

## References

Black, E., Raghavan, M. and Barocas, S. (2022). Model multiplicity:
opportunities, concerns, and solutions. *Proceedings of the 2022 ACM
Conference on Fairness, Accountability, and Transparency*, 850-863.
[doi:10.1145/3531146.3533149](https://doi.org/10.1145/3531146.3533149)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md),
[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md).

## Examples

``` r
y <- c(1, 1, 0, 0, 1, 0, 1, 0)
g <- rep(c("a", "b"), each = 4)
p <- cbind(m1 = c(1, 1, 1, 0, 1, 1, 1, 0), m2 = c(1, 1, 0, 0, 1, 1, 0, 0),
           m3 = c(1, 0, 0, 0, 1, 1, 1, 1))
ldasrc(p, y, g, eps = 0, loss = "err")
#> ldasrc: 3 models, 8 cases; best m1, alternative m1
#>  model  loss disp  near  best   alt
#>     m1 0.250  0.0  TRUE  TRUE  TRUE
#>     m2 0.250  0.5  TRUE FALSE FALSE
#>     m3 0.375  1.0 FALSE FALSE FALSE
```
