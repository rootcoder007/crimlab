# Enforcement hours allocated in proportion to risk or exposure

Shares a total of enforcement hours (or shifts, or officers) among
sites, roads or districts in proportion to weights the analyst chooses:
expected collisions from
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
their excess over prediction, fatal and injury collisions,
vehicle-kilometres from
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md);
exact shares and whole units by largest remainders, with an optional
floor for every site.

## Usage

``` r
enfal(w, total, min = 0)
```

## Arguments

- w:

  The weight of each site: numbers from 0 (named or not).

- total:

  The hours (or units) to share: one whole number from 0.

- min:

  The floor of each site: whole numbers from 0. Default `0`.

## Value

A data frame with a row per site: `site` (the names of `w`, or numbers),
`w`, `share`, `exact`, `int`.

## Method

Weights \\w_i \ge 0\\, total \\H\\, floors \\f_i\\ (`min`). The exact
allocation is \\q_i = f_i + (H - \sum f)\\ w_i / \sum w\\. Whole units:
each site gets \\f_i + \lfloor (H - \sum f) w_i / \sum w \rfloor\\ and
the units left are given one each to the sites with the largest
remainders, ties to the earlier site (Hamilton's method of largest
remainders). \\H\\ and the floors must be whole for `int`.

## Algorithm

The quotas \\(H - \sum f)\\ w_i / \sum w\\, their whole parts, then the
units left given in order of decreasing remainder (ties by position).
Closed form, one sort.

## Assumptions

choosing weights: The weights are a policy choice, not an estimate. Raw
collision counts carry regression to the mean (a site with a bad year
gets hours it will not need), so expected counts or excesses from
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
are the better weights (Hauer et al. 2002); weights by exposure spread
presence evenly over traffic. Negative excesses are set to 0 by the
caller, not here. The defaults (no floor) are plain choices.

Errors: `w` not numbers from 0 with a positive total; `total` not one
number from 0; `min` not one number or one per site from 0, summing to
more than `total`; `total` or `min` not whole.

## References

Hauer, E., Harwood, D. W., Council, F. M. and Griffith, M. S. (2002).
Estimating safety by the empirical Bayes method: a tutorial.
*Transportation Research Record*, 1784(1), 126-131.
[doi:10.3141/1784-16](https://doi.org/10.3141/1784-16)

## See also

[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md),
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md).

## Examples

``` r
enfal(c(a = 10.2, b = 9.6, c = 6.1, d = 4.5), total = 100, min = 5)
#>   site    w     share    exact int
#> 1    a 10.2 0.3355263 31.84211  32
#> 2    b  9.6 0.3157895 30.26316  30
#> 3    c  6.1 0.2006579 21.05263  21
#> 4    d  4.5 0.1480263 16.84211  17
```
