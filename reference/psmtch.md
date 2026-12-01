# Propensity-score matching with replacement

Each treated unit is matched to the `k` controls nearest to it on the
logit of the propensity score, with replacement (a control may serve
several treated units), within an optional caliper, and the effect on
the treated is estimated with the standard error of Abadie and Imbens
(2006), which accounts for the controls used more than once.
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(`est = "psm"`) matches greedily without replacement on the score by
default; with `tgt = "att", repl = TRUE, calsc = "logit"` (and the same
`k`) it gives this estimate and standard error, without the `pairs`
table and the weights returned here. Check the balance of the matched
sample with
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
and the weights `w`.

## Usage

``` r
psmtch(d, ps, y = NULL, k = 1, calip = NULL, level = 0.95)
```

## Arguments

- d:

  The treatment: 0 or 1 (or `FALSE`, `TRUE`), one per unit.

- ps:

  The propensity score of each unit, strictly between 0 and 1.

- y:

  `NULL` (the matching only) or the outcome: finite numbers, one per
  unit.

- k:

  The controls matched to each treated unit: a whole number from

  1.  Default `1`.

- calip:

  `NULL` (no caliper) or the caliper in standard deviations of the logit
  of the score: one positive number.

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

## Value

A list: `res`, one row (`est`, `se`, `lo`, `hi`, `n1` the treated
matched, `n0` the controls used, `nun` the treated left unmatched; `est`
to `hi` are `NA` without `y`); `pairs`, a data frame of the matches
(`treated` and `control`, rows of the input, and `dist`, on the logit
scale); `w`, the weight of each unit (1 for a treated unit matched,
\\K_j\\ for a control, 0 otherwise); `keep`, `w > 0`; and `width`, the
caliper on the logit scale (`NA` without `calip`).

## Details

**Setting and notation.** Units \\i = 1, \dots, n\\, the treatment
\\d_i\\, the score \\e_i \in (0, 1)\\ taken as known, \\l_i = \log(e_i /
(1 - e_i))\\, the outcome \\y_i\\; the estimand is the effect on the
treated, \\\tau = E\[Y(1) - Y(0) \mid D = 1\]\\, among the treated that
are matched.

With \\l_i\\ the logit of the score, the distance of a treated unit
\\i\\ from a control \\j\\ is \\\|l_i - l_j\|\\; \\i\\ takes the `k`
nearest controls (ties by the lower row), only those within `calip`
times the standard deviation of \\l\\ over all units when `calip` is
given. Austin (2011) recommends a caliper of 0.2 standard deviations of
the logit (`calip = 0.2`); a treated unit with no control within it is
dropped (Rosenbaum and Rubin 1983; Stuart 2010). With \\J(i)\\ the
\\k_i\\ controls of \\i\\, \\\hat y_i(0)\\ their mean and \\N_1\\ the
treated matched, the effect is \\\hat\tau = \sum_i (y_i - \hat y_i(0)) /
N_1\\.

The variance is the estimator of Abadie and Imbens (2006) for the effect
on the treated in the population, \$\$\hat V = \frac{1}{N_1^2}
\left\[\sum_i (y_i - \hat y_i(0) - \hat\tau)^2 + \sum_j (K_j^2 - K'\_j)
\hat\sigma_j^2\right\],\$\$ with \\K_j = \sum_i 1\\j \in J(i)\\ / k_i\\
the weight of control \\j\\, \\K'\_j = \sum_i 1\\j \in J(i)\\ / k_i^2\\
(with every \\k_i = M\\, \\K_j^2 - K'\_j = K_M(j)(K_M(j) - 1) / M^2\\,
their form), and \\\hat\sigma_j^2 = (y_j - y\_{l})^2 / 2\\ from the
control \\l\\ nearest to \\j\\ (their estimator with one match). The
scores are treated as known (Abadie and Imbens 2016 adjust for estimated
ones; not done here), and their theory does not cover a caliper. The
interval is normal.

**Algorithm.** Exact search, no iteration: for each treated unit the
absolute logit distances to all controls are sorted (stable, so ties go
to the lower row) and the first \\\min(k, \cdot)\\ within the caliper
width \\c\\\mathrm{sd}(l)\\ (the standard deviation over all units,
divisor \\n - 1\\) are kept, so \\k_i \le k\\; controls tied with the
\\k\\-th are dropped, where Abadie and Imbens (2006) keep them all. The
weights `w` are 1 for each treated unit matched and \\K_j\\ for each
control. \\\hat\sigma_j^2\\ uses the nearest other control in \\l\\ (the
lower row on a tie) and enters only where \\K_j^2 - K'\_j \> 0\\. Work
\\O(n_1 n_0 \log n_0)\\.

**Assumptions.** SUTVA, unconfoundedness of \\Y(0)\\ given the score,
\\e_i \< 1\\ for the treated (controls near every treated score), and
correct scores. With a caliper the estimand is the effect on the treated
that have a match, not on all treated (`nun` counts those dropped).

The estimate is that of a causal effect only if the scores hold every
common cause of treatment and outcome; matching compares like with like
on the score, nothing more.

Errors: `d` not 0 or 1; fewer than one treated unit or two controls;
`ps` not strictly between 0 and 1, one per unit; `y` not finite numbers,
one per unit; `k` not a whole number from 1 to the number of controls;
`calip` not one positive number; no treated unit matched; `level`
outside (0, 1).

## References

Rosenbaum, P. R. and Rubin, D. B. (1983). The central role of the
propensity score in observational studies for causal effects.
*Biometrika*, 70(1), 41-55.
[doi:10.1093/biomet/70.1.41](https://doi.org/10.1093/biomet/70.1.41)

Abadie, A. and Imbens, G. W. (2006). Large sample properties of matching
estimators for average treatment effects. *Econometrica*, 74(1),
235-267.
[doi:10.1111/j.1468-0262.2006.00655.x](https://doi.org/10.1111/j.1468-0262.2006.00655.x)

Abadie, A. and Imbens, G. W. (2016). Matching on the estimated
propensity score. *Econometrica*, 84(2), 781-807.
[doi:10.3982/ECTA11293](https://doi.org/10.3982/ECTA11293)

Austin, P. C. (2011). Optimal caliper widths for propensity-score
matching when estimating differences in means and differences in
proportions in observational studies. *Pharmaceutical Statistics*,
10(2), 150-161. [doi:10.1002/pst.433](https://doi.org/10.1002/pst.433)

Stuart, E. A. (2010). Matching methods for causal inference: a review
and a look forward. *Statistical Science*, 25(1), 1-21.
[doi:10.1214/09-STS313](https://doi.org/10.1214/09-STS313)

## See also

[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
for greedy matching without replacement;
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
for the balance of the matched sample;
[`cemtch()`](https://rootcoder007.github.io/crimlab/reference/cemtch.md)
for coarsened exact matching.

## Examples

``` r
set.seed(5)
n <- 300
x <- rnorm(n)
ps <- plogis(-0.8 + 0.7 * x)
d <- rbinom(n, 1, ps)
y <- 2 * d + x + rnorm(n)
m <- psmtch(d, ps, y, k = 2, calip = 0.2)
m$res
#>        est        se       lo       hi  n1  n0 nun
#> 1 1.960958 0.1606723 1.646046 2.275869 109 109   1
head(m$pairs)
#>   treated control        dist
#> 1       1     286 0.006479218
#> 2       1     258 0.007898400
#> 3       2     287 0.010918546
#> 4       2     218 0.024096594
#> 5       4     265 0.003263459
#> 6       4     294 0.007285048
smdbal(data.frame(x = x), d, w = m$w)$tab
#>   var        m1         m0       smd      vr       m1w       m0w         smdw
#> 1   x 0.3683812 -0.1886809 0.5879697 1.02887 0.3958099 0.3987277 -0.003079698
#>         vrw
#> 1 0.9928768
try(psmtch(d, ps, y, k = 0))
#> Error : psmtch: `k` must be one whole number from 1 to the controls, 190.
```
