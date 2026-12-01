# Genetic algorithm: a general maximiser and predictor selection

A generational genetic algorithm (Holland 1975; Goldberg 1989), which
Berk (2016, ch. 8, pp. 311-323) describes as a search over a large
discrete space. `gasel()` uses it for its criminal-justice use there:
choosing the predictors of a forecasting model by cross-validated loss,
the whole search in the compiled code. `gaopt()` maximises any function
`f` of a binary or real-coded chromosome, `f` evaluated in R between the
compiled steps.

## Usage

``` r
gaopt(
  f,
  nv,
  type = c("binary", "real"),
  lo = NULL,
  hi = NULL,
  popsize = 50,
  maxgen = 100,
  stall = 20,
  pc = 0.8,
  pm = NULL,
  elite = 2,
  tour = 3,
  xover = c("uniform", "onepoint"),
  sigma = 0.1,
  seed = 1,
  ...
)

gasel(
  x,
  y,
  lrn = c("ols", "logit"),
  fold = 5,
  popsize = 50,
  maxgen = 100,
  stall = 20,
  pc = 0.8,
  pm = NULL,
  elite = 2,
  tour = 3,
  xover = c("uniform", "onepoint"),
  seed = 1
)

# S3 method for class 'gasel'
print(x, ...)

# S3 method for class 'gaopt'
print(x, ...)
```

## Arguments

- f:

  For `gaopt()`: the fitness, a function of one chromosome (a numeric
  vector) returning one number, larger better.

- nv:

  The genes of a chromosome: one whole number from 1.

- type:

  `"binary"` or `"real"`. Default `"binary"`.

- lo, hi:

  For `"real"`: the bounds of each gene, `nv` numbers each, `lo` below
  `hi`; required there. `NULL` (the default) suits `"binary"`, which
  does not read them.

- popsize, maxgen, stall:

  The population size (from 2), the most generations and the generations
  without improvement that stop it. Defaults `popsize = 50`,
  `maxgen = 100`, `stall = 20`.

- pc, pm:

  The crossover and mutation probabilities (`pm` `NULL`: \\1/q\\).
  Default `0.8`.

- elite, tour:

  The members kept unchanged (below `popsize`) and the tournament size.
  Defaults `elite = 2`, `tour = 3`.

- xover:

  `"uniform"` or `"onepoint"`. Default `"uniform"`.

- sigma:

  The sd of a real-coded mutation, as a share of the range. Default
  `0.1`.

- seed:

  The seed: one whole number from 0, with `seed + maxgen` at
  most 2147483647. Default `1`.

- ...:

  For `gaopt()`, further arguments of `f`; otherwise not used.

- x, y:

  For `gasel()`: the predictors (a numeric matrix, no missing values)
  and the response (0/1 for `"logit"`).

- lrn:

  For `gasel()`: `"ols"` or `"logit"`.

- fold:

  For `gasel()`: the folds \\K\\, from 2 to \\n\\.

## Value

`gaopt()`: a list of class `gaopt`: `par`, the best chromosome; `value`,
its fitness; `hist`, the best fitness after each generation; `ngen`;
`pop`, the last population. `gasel()`: a list of class `gasel`: `sel`,
the chosen columns (names when `x` has them); `loss`, their
cross-validated loss; `hist`, the best loss after each generation;
`ngen`; `nfit`, the distinct subsets fitted; `pop`; `fold`, the fold of
each row (from 0). [`print()`](https://rdrr.io/r/base/print.html)
returns its argument invisibly.

## Algorithm

A population of \\N\\ = `popsize` chromosomes \\c \in \\0, 1\\^q\\
(binary) or \\c \in \prod_j \[lo_j, hi_j\]\\ (real-coded) is drawn
uniformly. Each generation: the fitness \\F(c)\\ of every member is
computed (larger is better; `NaN` counts as \\-\infty\\); the `elite`
fittest are copied unchanged (ties: the earlier row); the rest are
children of pairs, each parent the fittest of `tour` members drawn with
replacement (tournament selection; ties: the first drawn), crossed with
probability `pc` (`"uniform"`: each gene swapped with probability 1/2;
`"onepoint"`: the genes from a cut drawn in \\2, \dots, q\\ swapped) and
mutated gene by gene with probability `pm` (default \\1/q\\): a flip, or
for real-coded genes \\c_j + \sigma (hi_j - lo_j) Z\\, \\Z \sim N(0,
1)\\, clipped to the bounds. The run stops after `maxgen` generations or
when the best fitness has not strictly risen for `stall` generations;
the best chromosome met (the first of equals) is returned. Every draw is
from the compiled generator (R's Mersenne-Twister, Inversion and
Rejection, seeded): the first population from `seed`, the step after
generation \\g = 1, 2, \dots\\ from `seed` \\+ g\\; R's own random state
is not used, so a seed gives the same run here and from the command line
and every binding. `gaopt()` calls the step kernel `gastep`, which the
other bindings call the same way.

## Predictor selection (gasel)

Gene \\j\\ switches predictor \\j\\ on. The fitness is minus the
\\K\\-fold cross-validated loss of the learner fitted to an intercept
and the chosen columns: `"ols"`, least squares, loss \\(y - \hat y)^2\\;
`"logit"`, logistic regression by Newton's method (at most 50 steps,
relative tolerance \\10^{-10}\\), loss the deviance \\-2\[y \log \hat
p + (1 - y) \log(1 - \hat p)\]\\, \\\hat p\\ kept in \\\[10^{-10}, 1 -
10^{-10}\]\\; summed over the held-out rows of all folds and divided by
\\n\\. A failed fit (singular, or no convergence, as under separation)
has loss \\+\infty\\. Folds: the row at position \\q\\ of
`sample.int(n)` after `set.seed(seed)` goes to fold \\q \bmod K\\ (as
[`adlas()`](https://rootcoder007.github.io/crimlab/reference/adlas.md)).
Each distinct subset is fitted once.

## Assumptions and what is not done

A genetic algorithm is a heuristic: it is not guaranteed to find the
maximum (tests check that it finds the one brute force finds on small
problems, \\2^6\\ subsets). The loss of the chosen subset is optimistic,
being the minimum over the subsets visited: estimate the error of the
chosen model on test data
([`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md));
inference on it needs
[`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md).
Reinforcement learning, which Berk (2016, ch. 8) discusses only
conceptually, is not implemented.

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 8, pp. 311-323.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Holland, J. H. (1975). *Adaptation in Natural and Artificial Systems*.
University of Michigan Press, Ann Arbor.

Goldberg, D. E. (1989). *Genetic Algorithms in Search, Optimization, and
Machine Learning*. Addison-Wesley, Reading, MA.

## See also

[`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md),
[`adlas()`](https://rootcoder007.github.io/crimlab/reference/adlas.md),
[`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md).

## Examples

``` r
set.seed(8)
x <- matrix(rnorm(360), 60, dimnames = list(NULL, paste0("v", 1:6)))
y <- 1 + x[, 2] - 0.7 * x[, 5] + rnorm(60)
s <- gasel(x, y, popsize = 20, maxgen = 20, seed = 4)
s
#> Genetic selection: 2 predictors (v2, v5), cross-validated loss 1.063 after 20 generations, 55 subsets fitted
g <- gaopt(function(c) -sum((c - 0.3)^2), 2, "real", lo = c(0, 0),
           hi = c(1, 1), maxgen = 30, seed = 1)
g$par
#> [1] 0.2992148 0.2999181
```
