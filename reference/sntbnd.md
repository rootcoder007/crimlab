# Bounds on a sentence's effect without assumptions

Each person receives one of two sentences and shows the outcome (say,
reconviction) under that one only. With no assumption about who receives
which, the chance of the outcome under a sentence is known only up to an
interval whose width is the share who received the other sentence, and
the effect of one sentence against the other lies in an interval of
width exactly 1 that always contains 0: observational data alone cannot
even sign it. See `proof("sntbnd")`.

## Usage

``` r
sntbnd(y, z, treat = NULL, w = NULL)
```

## Arguments

- y:

  Outcomes: 0 or 1 for each person.

- z:

  Sentences: a vector with exactly two distinct values, same length:
  character, numbers, logical or a factor (its labels; level order and
  whether it is ordered are ignored), not dates nor a labelled vector of
  codes. When `y`, `z` (and `w`) are all named with unique names, they
  are matched by name.

- treat:

  The value of `z` taken as the treatment, matched exactly. `NULL` is
  allowed only where the treatment is explicit in `z`: `TRUE` for a
  logical `z`, `1` for a `z` of 0 and 1; otherwise it must be given,
  since a treatment chosen by sorting the values would be arbitrary.

- w:

  `NULL` for equal weights, or one non-negative weight per person with a
  positive total.

## Value

A data frame with three rows, the comparison sentence, the treatment and
`effect` (treatment minus comparison): `term`, `share` (the weighted
share sentenced; `NA` for the effect), `lower`, `upper` and `observed`
(the observed rate under each sentence and their difference).

## Setting and notation

With \\P(z = k)\\ the weighted share given sentence \\k\\ and \\p_k\\
the observed rate among them, the outcome rate under sentence \\k\\ for
everyone lies in \$\$\[p_k P(z = k),\\ p_k P(z = k) + 1 - P(z = k)\]\$\$
(Manski and Nagin 1998), and the effect, treatment minus comparison, in
the difference of the two intervals, of width 1.

## Algorithm

Weighted shares and rates per sentence, the two intervals, and the
effect interval \\\[L_1 - U_0, U_1 - L_0\]\\. Closed forms.

## Assumptions

Only that the outcome is binary: the bounds are the worst-case
(no-assumption) bounds of Manski. Narrower bounds need assumptions on
selection into sentences (monotone treatment response or selection, an
instrument), which are not made here.

## References

Manski, C. F. and Nagin, D. S. (1998). Bounding disagreements about
treatment effects: a case study of sentencing and recidivism.
*Sociological Methodology*, 28(1), 99-137.
[doi:10.1111/0081-1750.00043](https://doi.org/10.1111/0081-1750.00043)

## Examples

``` r
set.seed(1)
z <- sample(c("community", "custody"), 500, TRUE, c(0.6, 0.4))
y <- rbinom(500, 1, ifelse(z == "custody", 0.55, 0.35))
sntbnd(y, z, treat = "custody")
#>        term share  lower upper  observed
#> 1 community 0.624  0.208 0.584 0.3333333
#> 2   custody 0.376  0.192 0.816 0.5106383
#> 3    effect    NA -0.392 0.608 0.1773050
```
