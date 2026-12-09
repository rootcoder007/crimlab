# A true base rate behind a noisily recorded one

A recorded outcome is often a proxy: a rearrest for a reoffence, a
recorded crime for one committed. With false-positive noise `a`, the
chance a case without the outcome is recorded with it, and
false-negative noise `b`, the chance a case with it is not, a true base
rate \\p\\ is recorded as \$\$p\_{obs} = p (1 - b) + (1 - p) a.\$\$
Given only the boxes \\\[a\_{lo}, a\_{hi}\]\\ and \\\[b\_{lo},
b\_{hi}\]\\ the noise rates lie in, `nsbnd()` gives the interval of true
rates consistent with each recorded rate, and says for each pair of
groups whether the order of their true rates follows from the records
whatever the noise.

## Usage

``` r
nsbnd(pobs, a, b)
```

## Arguments

- pobs:

  Recorded rates: numbers from 0 to 1, named or not.

- a:

  The box of the false-positive noise rate: one number `a` (the box from
  0 to `a`) or two, its ends; from 0.

- b:

  The box of the false-negative noise rate, in the same way. The upper
  ends of `a` and `b` must add to less than 1.

## Value

A list: `bnd`, a data frame with one row per rate: `rate` (its name, or
its position), `pobs`, `lo`, `hi` and `width`; `pairs`, one row per pair
`i` before `j`: `i`, `j`, `ord` (`"lower"`: `i`'s true rate is below
`j`'s for every admissible noise; `"higher"`; `"undecided"`; `NA` when
either has no interval) and `bd` (`NA` when the rates are equal or no
box keeps them ordered).

## Details

The true rate \\p = (p\_{obs} - a) / (1 - a - b)\\ falls as `a` grows
and rises as `b` grows, so its ends are reached at corners of the boxes:
\$\$\mathrm{lo} = \frac{p\_{obs} - a^\*}{1 - a^\* - b\_{lo}}, \quad
\mathrm{hi} = \frac{p\_{obs} - a\_{lo}}{1 - a\_{lo} - b^\*}, \quad a^\*
= \min(a\_{hi}, p\_{obs}), \quad b^\* = \min(b\_{hi}, 1 - p\_{obs}),\$\$
the lower end at the largest `a` (capped at `pobs`) and smallest `b`,
the upper at the smallest `a` and largest `b` (capped at `1 - pobs`).
Both ends are attained, so no narrower interval follows from the boxes
alone; with known noise rates (each box one point) the interval is the
one true rate. A recorded rate that no admissible noise can produce
(below the smallest `a`, or above 1 minus the smallest `b`) has no
interval (`NaN`).

Two groups' true rates are ordered whatever the noise exactly when their
intervals do not overlap; when they overlap there is admissible noise
under which either is the larger. `bd` is the largest upper end of the
`b` box, `a` held, at which the lower recorded rate's interval stays
below the other's: how much under-recording the order survives. With
\\l\\ the group of the lower recorded rate and \\u\\ the other,
\$\$\mathrm{bd} = \min\Big(1 - a\_{lo} - \frac{p\_{obs,l} -
a\_{lo}}{\mathrm{lo}\_u}, \\ 1 - a\_{hi}\Big),\$\$ given only when it
exceeds \\b\_{lo}\\ (the cap keeps the boxes admissible). The boxes are
the analyst's claim about how the records were made; the bounds are only
as good as that claim. See `proof("nsbnd")`. Notation: groups \\g\\ with
recorded rates \\p\_{obs,g}\\; \\a\\, \\b\\ the same for every group.
Algorithm: closed forms at the box corners, every pair compared once.
Assumptions: the noise is nondifferential (the same boxes for every
group) and does not depend on anything else about the case; the recorded
rates are taken as exact (no sampling error).

Errors: a recorded rate outside 0 to 1 or missing, a box with an end
below 0 or its ends reversed, upper ends of `a` and `b` adding to 1 or
more.

Berk (2019, sec. 6.2) reports the claim that counts of prior arrests are
inflated by over-policing, one source of such recording error, and
treats better data as the first remedy (sec. 6.5).

## References

Fogliato, R., Chouldechova, A. and G'Sell, M. (2020). Fairness
evaluation in presence of biased noisy labels. *Proceedings of the 23rd
International Conference on Artificial Intelligence and Statistics*,
PMLR 108, 2325-2336. The DOI is that of the arXiv version.
[doi:10.48550/arXiv.2003.13808](https://doi.org/10.48550/arXiv.2003.13808)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

## See also

[`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md),
[`rnkres()`](https://rootcoder007.github.io/crimlab/reference/rnkres.md).

## Examples

``` r
# rearrest rates of two groups; up to 10% false positives, 20% missed
nsbnd(c(a = 0.35, b = 0.55), a = 0.10, b = 0.20)
#> $bnd
#>   rate pobs        lo     hi     width
#> 1    a 0.35 0.2777778 0.4375 0.1597222
#> 2    b 0.55 0.5000000 0.6875 0.1875000
#> 
#> $pairs
#>   i j   ord  bd
#> 1 a b lower 0.3
#> 
# with up to 40% missed, the order is no longer identified
nsbnd(c(a = 0.35, b = 0.55), a = 0.05, b = 0.40)$pairs
#>   i j       ord    bd
#> 1 a b undecided 0.335
# known noise rates give the true rate itself
nsbnd(0.4 * 0.8 + 0.6 * 0.1, a = c(0.1, 0.1), b = c(0.2, 0.2))$bnd
#>   rate pobs  lo  hi width
#> 1    1 0.38 0.4 0.4     0
```
