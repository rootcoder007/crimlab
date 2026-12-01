# The predicted decision-maker and a decomposition of the gap

A model of the decisions themselves, \\\hat J(x)\\: the predicted
probability of release from the characteristics, fitted to the decisions
only (never the outcomes), averages away the decision-makers'
inconsistency. `jdgdm()` compares four release rules at the
decision-makers' release rate, each scored by
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)'s
imputation: the decision-makers themselves, the predicted decision-maker
(release the highest \\\hat J\\), the predicted decision-maker's groups
of cases ranked by mean predicted risk, and the rule that ranks by
predicted risk; and splits the gap between the first and the last into
three shares (Kleinberg et al. 2018, VI.C.3).

## Usage

``` r
jdgdm(
  y,
  rel,
  risk,
  jhat,
  imp = NULL,
  cells = 100,
  alpha = 1,
  rmax = NULL,
  bins = 100,
  len = NULL,
  dm = NULL,
  strata = NULL,
  q = 5,
  minj = NULL,
  nq = 5,
  w = NULL,
  narm = FALSE
)
```

## Arguments

- y:

  The outcome: 0 or 1, one per case; read where `rel` is `TRUE`.

- rel:

  Released: `TRUE`/`FALSE` (or 1/0), one per case.

- risk:

  The rule's score: numbers, one per case; the lowest is released first.

- jhat:

  The predicted probability of release: numbers, one per case.

- imp:

  `NULL` (`risk`), or the imputed risk: numbers from 0 to 1.

- cells:

  The cells of `jhat`: a whole number from 1. Default `100`.

- alpha:

  The bound's factor of
  [`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md):
  one number from 1. Default `1`.

- rmax:

  `NULL`, or the most lenient release rate in each bin: `bins` numbers
  from 0 to 1.

- bins:

  The bins of imputed risk: a whole number from 1. Default 100.

- len:

  `NULL`, or the leniency group of each case: labels (`NA` for none).

- dm:

  `NULL`, or the decision-maker of each case: labels. Needed to form the
  groups when `len` is `NULL`, and for intervals.

- strata:

  `NULL` (one cell), or the cell of each case within which cases are
  assigned as if at random: labels.

- q:

  The number of leniency groups formed in each cell: a whole number
  from 2. Default `5`.

- minj:

  The fewest decision-makers a cell needs for groups: `NULL` (`q`) or a
  whole number from 2.

- nq:

  The bins of risk of `spread`: a whole number from 1. Default `5`.

- w:

  `NULL` for equal weights, or one non-negative weight per case.

- narm:

  `FALSE` refuses missing values; `TRUE` drops those cases. Default
  `FALSE`.

## Value

A list of class `jdgdm`: `c`, a named vector (`cj`, `cJ`, `cG`, `cd`);
`share` (`incon`, `order`, `struct`); `spread`, a data frame (`bin`,
`n`, `risk` the mean risk, `mean`, `sd`); `rj`, `alpha`, `n`, `ndrop`.

## Setting and notation

Cases \\i\\ with weights \\w_i\\, \\W = \sum_i w_i\\, decisions \\r_i\\,
outcomes \\y_i\\ (seen when \\r_i = 1\\), predicted risk \\m_i\\
(`risk`), imputed risk \\v_i\\ (`imp`) and \\\hat J_i\\ (`jhat`), all
three from models fitted on other cases (cross-fitted, say). The
decision-makers' release rate is \\R_j\\. For a score \\u\\, \\C\[u\]\\
is the outcome rate per case heard of the rule that releases by \\u\\
from the lowest up to \\R_j\\, scored as in
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)
at the factor `alpha` (1: selection on observables).

## Estimator

\$\$\begin{aligned} C_j &= W^{-1} \textstyle\sum_i w_i r_i y_i, & C_J &=
C\[-\hat J\], \\ C_G &= C\[\bar m\_{k(i)}\], & C_d &= C\[m\],
\end{aligned}\$\$ where \\k(i)\\ is the cell of case \\i\\ among `cells`
bins of equal weight of \\\hat J\\ and \\\bar m_k\\ the weighted mean of
\\m\\ in cell \\k\\ (Kleinberg et al.'s \\E\[m(x) \mid \hat J(x)\]\\):
\\C_G\\ keeps the predicted decision-maker's grouping of cases and
orders the groups by risk. The shares are \$\$\mathrm{incon} =
\frac{C_j - C_J}{C_j - C_d}, \quad \mathrm{order} = \frac{C_J -
C_G}{C_j - C_d}, \quad \mathrm{struct} = \frac{C_G - C_d}{C_j -
C_d},\$\$ which sum to 1: the part of the gap removed by acting
consistently, the further part removed by ordering the decision-makers'
own groups by risk, and the rest, which needs a different grouping of
cases. Kleinberg et al. report 25.9%, 10.5% and 63.6%. `spread` gives,
in `nq` bins of equal weight of \\m\\, the weighted mean and standard
deviation \\\sqrt{\sum w (\hat J - \bar J)^2 / \sum w}\\ of \\\hat J\\
(their Figure A.7).

## Variance

None is computed;
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)
gives intervals for each \\C\\ by resampling decision-makers. A share is
a ratio of differences and is unstable when \\C_j - C_d\\ is small.

## Algorithm

Four sorts and the imputation of
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md),
\\O(n \log n)\\.

## Assumptions

Those of
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md);
and \\\hat J\\ only approximates the decision-makers' rule, so the
decomposition is approximate (as the paper says). The shares are
descriptive, not causal.

## Edge cases and conventions

Ties in a score are released as a block, in equal proportion. With \\C_j
= C_d\\ the shares are `NaN`. Missing values are refused unless
`narm = TRUE`.

## References

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md),
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
to fit the two models.

## Examples

``` r
set.seed(7)
n <- 2000
x <- runif(n)
noise <- rnorm(n)
jhat <- plogis(2 - 3 * x)
rel <- runif(n) < plogis(2 - 3 * x + noise)
y <- ifelse(rel, rbinom(n, 1, x / 2), NA)
jdgdm(y, rel, x / 2, jhat)
#> jdgdm: at release rate 0.5895, alpha 1
#>         cj         cJ         cG         cd 
#> 0.12700000 0.08809295 0.08793238 0.08809295 
#>        incon        order       struct 
#>  1.000000000  0.004127106 -0.004127106 
```
