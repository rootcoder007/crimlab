# Alert complexity and placement volatility, pooled or by fiscal year

The analysis of Ruhela (2026) on any release of Ontario's restrictive
confinement records: from the person-year table
([`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md))
it gives, for the years pooled or for each fiscal year, the share of
person-years with complex alert profiles (`cx = 1`), mean placement
volatility by group, the crude Poisson rate ratio (the ratio of the two
means, infinite when every count without complex alerts is 0), the
one-to-one nearest-neighbour propensity matching without replacement of
each complex person-year to a control on age group, gender and fiscal
year
([`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md),
in 'MatchIt”s default order), the count model on the matched frame with
a random intercept per regional cluster
([`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)),
and the bounds on the average effect on the matched frame with no
assumption and under monotone treatment response and selection
([`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md)).

## Usage

``` r
cxvol(x, by = c("pool", "year"), yterm = TRUE, fam = c("nb", "poisson"), ...)
```

## Arguments

- x:

  A person-year table from
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md),
  or what
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  takes (a data frame of the release or a table key).

- by:

  `"pool"` (the default) for the years together, `"year"` for each year.

- yterm:

  `TRUE` to adjust for the fiscal year in the pooled propensity and
  count models. Default `TRUE`.

- fam:

  The family of
  [`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md):
  `"nb"` (the default) or `"poisson"`.

- ...:

  Passed to
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  when `x` is not a person-year table.

## Value

An object of class `cxvol`, a list: `res`, one row per sample (`sample`,
`n`, `n1`, `share`, `vm`, `vm1`, `vm0`, `crude`, `nm`, `vm1m`, `vm0m`,
`irr`, `lo`, `hi`, `est`, `se`, `p`, `ncl`, `fam`, `mlo`, `mhi`, `bhi`:
the Manski bounds and the upper bound under both monotonicity
assumptions, whose lower bound is 0; `ymax`, the largest count on the
matched frame, the range used by the bounds; `note`, why the rate ratio
has no estimate when it has none, such as a group whose counts on the
matched frame are all 0, else `""`); `fits`, the
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
fits; `by`; `yterm`.

## Details

It asks whether person-years with complex alert profiles see more
regional placement changes than comparable person-years without. In
symbols, with \\\bar v_1\\ and \\\bar v_0\\ the mean changes (`vm`) of
person-years with and without complex alerts, `crude` is \\\bar v_1 /
\bar v_0\\ on the whole sample. On the matched frame (`nm` rows), the
count model is \$\$\log E(v\_{ij} \mid u_j) = \alpha + \beta \\
cx\_{ij} + w\_{ij}'\gamma + u_j,\$\$ \\w\\ the indicators of age group,
gender and (with `yterm`) fiscal year, and \\u_j\\ the normal random
intercept of regional cluster \\j\\ (Poisson or negative binomial,
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md));
`irr` is \\\exp(\hat\beta)\\, with `lo` and `hi` its interval from
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md).
With \\m_1\\ and \\m_0\\ the matched means (`vm1m`, `vm0m`), \\q_1\\ and
\\q_0 = 1 - q_1\\ the matched shares of the two groups (one half each
after one-to-one matching) and \\K\\ the largest matched count (`ymax`),
the no-assumption bounds on the average effect are \$\$\[\\ q_1 m_1 -
q_0 m_0 - q_1 K, \\ q_1 m_1 + q_0 K - q_0 m_0 \\\]\$\$ (`mlo`, `mhi`;
Manski 1990), and under monotone treatment response and monotone
treatment selection together the bounds are \\\[0, m_1 - m_0\]\\ (`bhi`
the upper end; Manski and Pepper 2000). A `bhi` below 0 means the data
contradict the two assumptions together.

Read `irr` as the ratio of expected changes, complex against not, among
matched person-years of the same age group, gender and year: above 1,
more changes with complex alerts. It is an association adjusted for
those covariates, not the effect of alerts on any one person; alerts and
placements share causes (behaviour, needs, institution) that the records
do not hold, which is why the bounds are reported beside it.

A single fiscal year cannot identify a year term: `by = "pool"` with one
year and `yterm = TRUE` is refused; `by = "year"` drops the term in each
year and says so. A sample with no complex person-year, or none without,
is refused, naming it. A covariate with one value in a sample (one
gender in a year, say) is left out of that sample's models; a sample
with one value of every covariate is refused.

## Setting and notation

Person-years \\i\\ in regional clusters \\j\\, with \\cx\_{ij} \in \\0,
1\\\\ (the treatment \\D\\), the count of regional changes \\v\_{ij}\\
(`vm`), and covariates \\w\_{ij}\\; the matched frame of `nm` rows; the
symbols above. The target of the count model is \\\beta\\, the log rate
ratio of complex alerts given the covariates and the cluster.

## Algorithm

For the pooled sample or each year: (1) the group means and the crude
ratio; (2) the propensity of `cx` on the covariates by the logistic
regression of
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
and greedy one-to-one matching without replacement (no caliper), treated
units in decreasing propensity; (3)
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
on the matched frame (Laplace approximation, BFGS); (4) the bounds of
[`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md)
from the matched means, shares and largest count. Each step's own
convergence rules apply.

`proof("cxvol")` names the machine-checked theorems behind this measure.

## References

Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with
Provenance. R package version 1.1.1.
[doi:10.32614/CRAN.package.rmoriebricklayer](https://doi.org/10.32614/CRAN.package.rmoriebricklayer)

Ruhela, V. S. (2026). Alert complexity and placement volatility in
Ontario restrictive confinement data. Major research paper, Centre for
Criminology and Sociolegal Studies, University of Toronto.

Manski, C. F. (1990). Nonparametric bounds on treatment effects.
*American Economic Review*, 80(2), 319-323.

Manski, C. F. and Pepper, J. V. (2000). Monotone instrumental variables:
with an application to the returns to schooling. *Econometrica*, 68(4),
997-1010.
[doi:10.1111/1468-0262.00144](https://doi.org/10.1111/1468-0262.00144)

## See also

[`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
for the person-year table,
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md),
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md),
[`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md),
[`cxdml()`](https://rootcoder007.github.io/crimlab/reference/cxdml.md),
[`cxyoy()`](https://rootcoder007.github.io/crimlab/reference/cxyoy.md)

## Examples

``` r
set.seed(4)
n <- 600
p <- data.frame(year = sample(2025:2026, n, TRUE),
                gender = sample(c("Male", "Female"), n, TRUE, c(9, 1)),
                age = sample(c("18 to 24", "25 to 49", "50+"), n, TRUE),
                rc = sample(c("A", "B", "A + B", "C"), n, TRUE),
                cx = rbinom(n, 1, 0.2))
p$vm <- rpois(n, exp(-2 + 0.3 * p$cx + (p$rc == "A + B")))
cxvol(p, fam = "poisson")
#> cxvol: alert complexity (cx) and placement volatility (vm), years pooled
#>     sample   n     cx    vm1    vm0 crude matched    irr     lo    hi     p
#>  2025-2026 600 0.1917 0.2174 0.2062 1.054     230 0.8477 0.5012 1.434 0.538
#>     bound
#>  -0.06087
#> irr: rate ratio of the matched count model (poisson); bound: upper end of [0, bound] under monotone response and
#> selection (below 0, the data contradict the two assumptions)
```
