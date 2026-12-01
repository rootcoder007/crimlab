# Roemer's equality of opportunity

Compares the outcomes of people who exert the same degree of effort
relative to their type: types are groups defined by circumstances people
are not held responsible for, effort is measured by the quantile a
person occupies within their type, and inequality of opportunity at a
given effort quantile is the spread of the types' outcomes there (Roemer
1998).

## Usage

``` r
roemer(
  y,
  type,
  effort = NULL,
  probs = seq(0.1, 0.9, 0.1),
  w = NULL,
  nboot = 0,
  seed = NULL,
  level = 0.95,
  narm = FALSE
)
```

## Arguments

- y:

  The outcomes: numbers.

- type:

  The types: labels, or a list of label vectors.

- effort:

  `NULL`, or a measure of effort: numbers.

- probs:

  The effort quantiles: numbers in (0, 1\]. Default
  `seq(0.1, 0.9, 0.1)`.

- w:

  `NULL`, or weights: numbers from 0.

- nboot, seed, level, narm:

  As in
  [`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md).
  Defaults `nboot = 0`, `level = 0.95`, `narm = FALSE`.

## Value

An object of class `roemer`, a list: `q`, a data frame with one row per
quantile: `prob`, one column per type, `range`, `low`; `sum`, named
numbers `iop` and `value`; `boot` (with `nboot`): `stat`, `est`, `se`,
`lo`, `hi`, `p`; `n` (people per type), `ndrop`.

## Setting and notation

People \\i = 1, \dots, n\\ with outcome \\y_i\\, type \\\tau_i\\
(`type`), optional effort \\e_i\\ (`effort`) and weights \\w_i\\. For a
type \\\tau\\ and \\\pi \in (0, 1\]\\ (`probs`), the weighted type-1
quantile of a variable \\v\\ within \\\tau\\ is \\Q\_\tau^v(\pi) =
\min\\v_i : \tau_i = \tau,\\ F\_\tau^v(v_i) \ge \pi\\\\ with
\\F\_\tau^v\\ the weighted distribution function of \\v\\ in \\\tau\\
(no interpolation; \\F \ge \pi\\ is tested as \\F \ge \pi - 10^{-12}\\,
so that a cumulative weight equal to \\\pi\\ up to rounding counts).

## Estimand and estimator

The outcome of type \\\tau\\ at effort quantile \\\pi\\: without
`effort`, Roemer's identification of effort with the rank of the outcome
within type, \\q\_\tau(\pi) = Q\_\tau^y(\pi)\\; with `effort`, the
weighted mean of \\y\\ over the people of \\\tau\\ whose effort equals
\\Q\_\tau^e(\pi)\\. Then \$\$\mathrm{range}(\pi) = \max\_\tau
q\_\tau(\pi) - \min\_\tau q\_\tau(\pi), \quad \mathrm{iop} =
\frac{1}{\|P\|} \sum\_{\pi \in P} \mathrm{range}(\pi), \quad
\mathrm{value} = \frac{1}{\|P\|} \sum\_{\pi \in P} \min\_\tau
q\_\tau(\pi),\$\$ \\P\\ the set `probs`: `iop` is the mean gap between
the best- and worst-placed types at equal effort, `value` Roemer's
objective (the average over effort levels of the worst-off type's
outcome, which an equal-opportunity policy maximises).

## Variance

With `nboot` \\\> 0\\, people are drawn with replacement within each
type (type sizes fixed) and `boot` gives the replicates' standard
deviation and percentile intervals of `iop` and `value`.

## Algorithm

Within each type the values are ordered
([`order()`](https://rdrr.io/r/base/order.html)), their weights
cumulated and divided by the type's total, and \\Q(\pi)\\ is the first
ordered value whose cumulative share reaches \\\pi - 10^{-12}\\; \\O(n
\log n)\\, no iteration. A bootstrap replicate draws, within each type,
as many people as it has uniformly with replacement by R's
[`sample.int()`](https://rdrr.io/r/base/sample.html) (the weights travel
with the people drawn; they do not change the draw), from R's generator
at `seed`, restored afterwards as in
[`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md).

## Assumptions and what is not done

The split into types (circumstances) and effort is a normative choice
the data cannot make; identifying effort with the within-type rank of
the outcome assumes that, within a type, a higher outcome means more
effort. Inequality measures other than the range (Gini, variance of log
outcomes across types) are not computed.

## Edge cases

A type with one person gives that person's outcome at every quantile.
Missing values: refused unless `narm = TRUE`. Types are sorted as
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
sorts groups.

## References

Roemer, J. E. (1998). *Equality of Opportunity*. Cambridge, MA: Harvard
University Press.
[doi:10.4159/9780674042872](https://doi.org/10.4159/9780674042872)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`fdrep()`](https://rootcoder007.github.io/crimlab/reference/fdrep.md),
whose target distribution is also built from within-group quantiles.

## Examples

``` r
y <- c(10, 12, 15, 20, 5, 8, 9, 14)
ty <- rep(c("t1", "t2"), each = 4)
roemer(y, ty, probs = c(0.25, 0.5, 0.75, 1))
#> roemer: 2 types; iop 5.25, value 9
#>  prob t1 t2 range low
#>  0.25 10  5     5   5
#>  0.50 12  8     4   8
#>  0.75 15  9     6   9
#>  1.00 20 14     6  14
```
