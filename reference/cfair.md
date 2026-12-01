# Counterfactual fairness of a score under a linear causal model

Whether a score would have been different for each person had their
group been different, with every quantity the group affects moved
accordingly: counterfactual fairness (Kusner et al. 2017) under a stated
linear structural causal model with additive noise, and its
path-specific form (Chiappa 2019), in which only the paths through named
variables carry the change.

## Usage

``` r
cfair(
  data,
  dag,
  a,
  f,
  to = NULL,
  paths = NULL,
  link = c("identity", "logit"),
  tol = 0.01,
  nboot = 0,
  seed = NULL,
  level = 0.95,
  narm = FALSE
)

# S3 method for class 'cfair'
print(x, digits = 4, ...)
```

## Arguments

- data:

  A data frame with the group, the modelled variables and their parents.

- dag:

  The model: a named list, one element per modelled variable (numeric
  column), giving the names of its parents (columns of `data`, `a` among
  them where the group is a parent).

- a:

  The name of the group column (labels).

- f:

  The score: a function taking a data frame like `data` and returning
  one number per row, or a named numeric vector of coefficients of
  numeric columns (`"(const)"` the constant).

- to:

  `NULL` (for two groups, each row moves to the other) or the target
  level.

- paths:

  `NULL` (every path), or the names (modelled variables and possibly
  `a`) whose paths carry the change.

- link:

  For coefficients `f`: `"identity"` (the default) or `"logit"`.

- tol:

  The size of a difference counted in `share`. Default `0.01`.

- nboot, seed, level, narm:

  As in
  [`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md).
  Defaults `nboot = 0`, `level = 0.95`, `narm = FALSE`.

- x:

  A result of `cfair()`.

- digits:

  The significant digits of the summary table printed: default `4`.

- ...:

  Not used.

## Value

An object of class `cfair`, a list: `rows`, one row per input row:
`group`, `to`, `fact` and `cf` (the scores), `diff` (`NA` for rows
already at `to`); `sum`, a data frame: `group` (`"all"` first), `n`,
`mean`, `meanabs`, `maxabs`, `share`; `boot` (with `nboot`): `stat`,
`est`, `se`, `lo`, `hi`; `coef`, a list of each modelled variable's
coefficients; `cfdata`, the counterfactual data; `order`, the
topological order; `ndrop`.

## Setting and notation

Rows \\i = 1, \dots, n\\ of `data`; \\A\\ the group (column `a`, \\K \ge
2\\ levels, the first the reference of its indicators \\d(A)\\); \\V_1,
\dots, V_J\\ the modelled variables (the names of `dag`), each numeric,
with parents \\\mathrm{pa}(j)\\ among \\A\\, the other modelled
variables and observed root columns. The structural causal model is
\$\$V_j = \alpha_j + \sum\_{k \in \mathrm{pa}(j)} \beta\_{jk}\\
\mathrm{pa}\_k + U_j, \qquad j = 1, \dots, J,\$\$ with \\A\\ entering
through \\d(A)\\, the graph acyclic, \\A\\ without parents (a root), the
root columns fixed and the \\U_j\\ additive. The score is \\\hat Y =
f(V, A)\\: an R function of the data frame, or coefficients \\c\\ (named
by columns, `"(const)"` the constant) with \\f = c_0 + \sum_v c_v v\\
(`link = "identity"`) or its logistic transform (`"logit"`).

## Estimand

For row \\i\\ and target level \\a'\\ (`to`; for two levels the other
one), the counterfactual \\V_i(a')\\ by abduction, action and prediction
(Pearl 2009, sec. 7.1): \\\hat U\_{ij} = V\_{ij} - \hat V\_{ij}\\, then
in topological order \$\$V\_{ij}(a') = V\_{ij} + \sum\_{k \in
\mathrm{pa}(j)} \hat\beta\_{jk} \big(\mathrm{pa}\_{ik}(a') -
\mathrm{pa}\_{ik}\big),\$\$ the parent \\A\\ moving from \\d(a_i)\\ to
\\d(a')\\. The row's difference is \\\Delta_i = f(V_i, a_i) - f(V_i(a'),
a')\\; the score is counterfactually fair at row \\i\\ when \\\Delta_i =
0\\. Summaries over the rows not already at \\a'\\, overall and by
group: `mean` of \\\Delta_i\\ (the counterfactual parity gap),
`meanabs`, `maxabs`, and `share` with \\\|\Delta_i\| \> \\ `tol`. With
`paths`, a modelled variable outside `paths` keeps its factual value (it
is not recomputed), and \\A\\ reaches \\f\\ directly only when `a` is in
`paths`: the change then travels only along directed paths from \\A\\ to
\\f\\ whose intermediate variables are all in `paths`, the path-specific
counterfactual of Chiappa (2019) for a linear model.

## Estimator and variance

\\\alpha_j, \beta\_{jk}\\ by least squares of each \\V_j\\ on its
parents. No analytic variance: with `nboot` \\\> 0\\, rows are drawn
with replacement, the model refitted and the summaries recomputed;
`boot` gives the replicates' standard deviation and their percentile
interval for the overall `mean` and `meanabs`.

## Algorithm

Kahn's topological sort (a cycle is refused), one QR fit per modelled
variable, one pass in topological order: \\O(n \sum_j
\|\mathrm{pa}(j)\|^2)\\ plus two evaluations of \\f\\.

## Assumptions and what is not done

The answer is a property of the model: the graph, linearity, additive
noise and the absence of hidden common causes of the modelled variables
are assumptions the data do not check. Abduction recovers each
\\U\_{ij}\\ exactly only under additive noise, so a 0/1 or two-valued
modelled variable is refused (a latent-variable model would be needed;
not implemented). Simulation from the fitted model is not implemented. A
group with parents is refused: the book (Barocas, Hardt and Narayanan
2023, ch. 5) discusses why intervening on a social category is itself a
modelling choice. Changing only the group column, as
[`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md)
does, is an attribute flip, not this counterfactual: it misses every
path through the variables the group affects.

## Edge cases

Missing values in the columns used: refused unless `narm = TRUE` (rows
dropped, `ndrop`). Columns of `data` that are not modelled keep their
values. Levels of `a` are sorted as
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
sorts groups.

## References

Kusner, M. J., Loftus, J. R., Russell, C. and Silva, R. (2017).
Counterfactual fairness. *Advances in Neural Information Processing
Systems 30*, 4069-4079.

Chiappa, S. (2019). Path-specific counterfactual fairness. *Proceedings
of the AAAI Conference on Artificial Intelligence*, 33(01), 7801-7808.
[doi:10.1609/aaai.v33i01.33017801](https://doi.org/10.1609/aaai.v33i01.33017801)

Pearl, J. (2009). *Causality: Models, Reasoning, and Inference* (2nd
ed.). Cambridge: Cambridge University Press.
[doi:10.1017/CBO9780511803161](https://doi.org/10.1017/CBO9780511803161)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md),
[`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md),
[`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md).

## Examples

``` r
d <- data.frame(g = rep(0:1, each = 3), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
# the score does not read g, yet it is not counterfactually fair
r <- cfair(d, list(x = "g"), "g", c("(const)" = -2, x = 1),
           link = "logit")
r$rows
#>   group to      fact        cf       diff
#> 1     0  1 0.1824255 0.6224593 -0.4400338
#> 2     0  1 0.2689414 0.7310586 -0.4621172
#> 3     0  1 0.3775407 0.8175745 -0.4400338
#> 4     1  0 0.6224593 0.1824255  0.4400338
#> 5     1  0 0.7310586 0.2689414  0.4621172
#> 6     1  0 0.8175745 0.3775407  0.4400338
r$sum
#>   group n       mean   meanabs    maxabs share
#> 1   all 6  0.0000000 0.4473949 0.4621172     1
#> 2     0 3 -0.4473949 0.4473949 0.4621172     1
#> 3     1 3  0.4473949 0.4473949 0.4621172     1
```
