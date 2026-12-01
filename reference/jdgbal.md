# Balance of cases across leniency groups within cells

Comparisons between lenient and strict decision-makers
([`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md))
assume that, within a cell (a court and a day, say), cases reach
decision-makers as if at random. `jdgbal()` checks this as Kleinberg et
al. (2018, IV.B, Figure III) do: in each cell it computes the one-way
analysis-of-variance \\F\\ statistic of an index of baseline risk on the
leniency groups, refers it to the permutation distribution of the group
labels within the cell, and reports the cells' p-values, their histogram
and a Kolmogorov-Smirnov statistic against the uniform distribution they
have when assignment is random.

## Usage

``` r
jdgbal(
  idx,
  len = NULL,
  strata = NULL,
  dm = NULL,
  rel = NULL,
  q = 5,
  minj = NULL,
  nperm = 1000,
  seed = NULL,
  narm = FALSE
)
```

## Arguments

- idx:

  The index of baseline risk: numbers, one per case.

- len:

  `NULL` (the groups are then formed from `dm` and `rel`), or the
  leniency group of each case: labels.

- strata:

  `NULL` (one cell), or the cell of each case: labels.

- dm:

  `NULL`, or the decision-maker of each case: labels (to form the groups
  with `rel`).

- rel:

  `NULL`, or the decisions (released: `TRUE`/`FALSE`), to form the
  groups.

- q:

  The number of leniency groups formed in each cell: a whole number
  from 2. Default `5`.

- minj:

  The fewest decision-makers a cell needs for groups: `NULL` (`q`) or a
  whole number from 2.

- nperm:

  The most arrangements enumerated, and the random permutations
  otherwise: a whole number from 1 to 1e6. Default `1000`.

- seed:

  `NULL` (drawn from R's generator) or a whole number from 0.

- narm:

  `FALSE` refuses missing values; `TRUE` drops those cases. Default
  `FALSE`.

## Value

A list of class `jdgbal`: `cells`, a data frame with a row per cell
tested (`cell`, `n`, `groups`, `f`, `p`, `exact`, `nperm` the
arrangements or permutations used); `ks`, a named vector (`d`, `p`,
`m`); `hist`, the counts of p-values in (0, 0.1\], ..., (0.9, 1\];
`nout` the cases in no group, `ncell` the cells without groups, `nskip`
the cells not tested, `ndrop`, and `seed`.

## Setting and notation

Cases \\i\\ in cells \\c = 1, \dots, K\\; in cell \\c\\, \\n_c\\ cases
with an index \\x_i\\ (`idx`: the prediction of the outcome from
characteristics alone, so that the covariates are weighted by how much
they predict) and a leniency group \\g_i\\ taking \\G_c \ge 2\\ values
with \\n\_{cg}\\ cases each. The null hypothesis of a cell is that the
group labels are exchangeable given the cell's cases (random assignment
within the cell). Cases are not weighted.

## Test statistic

With \\\bar x\_{cg}\\ and \\\bar x_c\\ the group and cell means, \$\$F_c
= \frac{\sum_g n\_{cg} (\bar x\_{cg} - \bar x_c)^2 / (G_c - 1)}{\sum_g
\sum\_{g_i = g} (x_i - \bar x\_{cg})^2 / (n_c - G_c)},\$\$ the \\F\\
statistic of the regression of \\x\\ on the group indicators against the
constant (Kleinberg et al.'s "F-test statistic for the null hypothesis
that the judge leniency indicators are jointly zero"). Its reference
distribution is the permutation distribution: the p-value is \\p_c =
\\\\\pi : F_c(\pi) \ge F_c\\ / A_c\\ over all \\A_c = n_c! / \prod_g
n\_{cg}!\\ distinct arrangements of the labels when \\A_c \le\\ `nperm`
(exact), and otherwise \\p_c = (1 + \\\\b : F_c^{(b)} \ge F_c\\) / (1 +
\mathrm{nperm})\\ over `nperm` random permutations (Kleinberg et al. use
1,000), exact in size as a randomisation test. Values within \\10^{-9}
(1 + F_c)\\ of \\F_c\\ count as ties. The \\F\\ distribution is not
used. Over the cells, \$\$D = \max\_{k} \max\Big(\frac{k}{m} -
p\_{(k)},\\ p\_{(k)} - \frac{k - 1}{m}\Big)\$\$ is the one-sample
Kolmogorov-Smirnov statistic of the \\m\\ p-values against the uniform
on (0, 1), with the asymptotic p-value \\P(K \> \sqrt m D)\\ of
Kolmogorov's distribution (as `ks.test(p, "punif", exact = FALSE)`). It
is only a guide: the permutation p-values are discrete, which the
uniform law ignores, and a uniform histogram is what random assignment
predicts, not a proof of it.

## Algorithm

Random permutation \\b\\ draws `cunif(n, s_b)` for the cases of the
cells tested (in cell order, then row order), \\s_b = \lfloor 2^{52} u_b
\rfloor\\ with \\u_b\\ the \\b\\-th of `cunif(nperm, seed)`, and gives
the labels of each cell, in row order, to its cases in ascending order
of their uniforms, as
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
permutes decisions; the command line and Python give the same p-values.
Exact arrangements are enumerated in lexicographic order. Cost \\O(n
\cdot \mathrm{nperm})\\.

## Assumptions and what is not done

The test has power only against imbalance in the index: cases may differ
in what the index does not capture. Cells are tested separately and not
combined into one p-value beyond the Kolmogorov-Smirnov guide.

## Edge cases and conventions

A cell is tested when it has at least two groups and more cases than
groups and its \\F_c\\ is defined; a cell whose index is constant within
groups and differs between them has \\F_c = \infty\\; one whose index is
constant has none (`f` `NaN`, not tested). Cases with no group (missing
`len`, or cells with fewer than `minj` decision-makers when the groups
are formed here as in
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md))
take no part. Missing `idx`, `strata`, `dm` or `rel` is refused unless
`narm = TRUE`.

## References

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Marsaglia, G., Tsang, W. W. and Wang, J. (2003). Evaluating Kolmogorov's
distribution. *Journal of Statistical Software*, 8(18).
[doi:10.18637/jss.v008.i18](https://doi.org/10.18637/jss.v008.i18)

## See also

[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md),
[`blkprm()`](https://rootcoder007.github.io/crimlab/reference/blkprm.md).

## Examples

``` r
set.seed(1)
n <- 600
cell <- sample(paste0("c", 1:12), n, TRUE)
len <- sample(1:3, n, TRUE)
r <- jdgbal(rnorm(n), len, cell, nperm = 199, seed = 3)
r$hist
#>  [1] 0 2 1 2 2 1 1 0 0 3
r$ks
#>          d          p          m 
#>  0.1850000  0.8060224 12.0000000 
```
