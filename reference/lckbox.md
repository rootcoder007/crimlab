# A lock-box hold-out by decision-maker and time, and a random split

Kleinberg et al. (2018, II.B, Figure I) kept a "lock-box" of cases that
no analysis touched until the final draft: every case of a random set of
judges, a random set of the other cases, and every case of the last six
months; the rest was split at random into training (40%), imputation
(40%) and test (20%) sets. `lckbox()` gives each case its part by the
same scheme, reproducibly from a seed; the clusters can be any
decision-makers, courts or areas.

## Usage

``` r
lckbox(
  n = NULL,
  clus = NULL,
  time = NULL,
  after = NULL,
  hold = c(clus = 0.1, case = 0.1),
  parts = c(train = 0.4, imp = 0.4, test = 0.2),
  seed = 1
)
```

## Arguments

- n:

  `NULL` (the default: the length of `clus` or `time`), or the number of
  cases: a whole number from 1.

- clus:

  `NULL` (the default) for no clusters, or the cluster of each case:
  labels.

- time:

  `NULL` (the default) for no times, or the time of each case: numbers
  or dates.

- after:

  `NULL` (the default, only without `time`), or one time of the class of
  `time`: cases after it are held.

- hold:

  The shares held: a named vector with `clus` and `case` (either may be
  left out, 0), each from 0 to 1. Default `c(clus = 0.1, case = 0.1)`.

- parts:

  The parts of the rest and their shares: a named vector of positive
  numbers, distinct names other than `"lock"`. Default
  `c(train = 0.4, imp = 0.4, test = 0.2)`.

- seed:

  The seed: a whole number from 0 to 2147483647. Default `1`.

## Value

A list of class `lckbox`: `part`, the part of each case (`"lock"` or a
name of `parts`); `tab`, a data frame (`part`, `n`); `held`, the
clusters held; `seed`.

## Definition

Cases \\i = 1, \dots, n\\, clusters \\c_i\\ (`clus`, \\G\\ distinct
labels), times \\t_i\\. With \\h_c\\ and \\h_k\\ the shares
`hold["clus"]` and `hold["case"]` and \\\[z\] = \lfloor z + 1/2
\rfloor\\:

1.  \\\[h_c G\]\\ clusters are drawn at random without replacement; all
    their cases go to the lock-box;

2.  every case with \\t_i \>\\ `after` goes to the lock-box;

3.  of the \\m\\ cases left, \\\[h_k m\]\\ drawn at random without
    replacement go to the lock-box (the share is of the cases left, not
    of all);

4.  the \\r\\ cases left are dealt in random order into the parts: part
    \\j\\ with share \\\pi_j\\ (the shares scaled to sum to 1) gets
    \\\lfloor \pi_j r \rfloor\\ cases, and the \\r - \sum_j \lfloor
    \pi_j r \rfloor\\ left over go one each to the parts with the
    largest fractional parts \\\pi_j r - \lfloor \pi_j r \rfloor\\ (ties
    to the earlier part), so every size is within one case of \\\pi_j
    r\\.

## Randomness

One draw `u = cunif(G + 2 n, seed)`: the clusters, in sorted label
order, take `u[1:G]` and those with the smallest values are held; case
\\i\\ takes `u[G + i]` for step 3 (the smallest held) and `u[G + n + i]`
for step 4 (dealt in ascending order). The command line and Python give
the same parts for the same seed.

## What is not done

No stratification of the random parts (see
[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md));
the split guards against fitting to the data that judge a model, not
against a model that does not transfer to other times or places.

## Edge cases

A missing cluster label puts a case in no cluster (it can still be held
by time or at random); a missing time is never after `after`. With no
`clus`, no `time` or a zero share, that step is skipped; `time` and
`after` are given together or not at all.

## Algorithm

The four steps of the definition, in order, with the uniforms of the
randomness section; \\O(n \log n)\\ for the sorts.

## Assumptions

None: the split is a design. The lock-box guards the evaluation only if
no one looks at it before the final analysis.

## References

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md),
[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md),
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md).

## Examples

``` r
j <- rep(paste0("j", 1:20), each = 25)
day <- rep(1:25, 20)
r <- lckbox(clus = j, time = day, after = 22, seed = 4)
r$tab
#>    part   n
#> 1  lock 144
#> 2 train 143
#> 3   imp 142
#> 4  test  71
r$held
#> [1] "j7" "j9"
```
