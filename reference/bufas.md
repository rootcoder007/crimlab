# Treated, comparison and excluded places around sites

The buffer design of place-based evaluations: a place (a block, an
address) within distance `r` of a site (a new facility, a treated
corner) is treated; one within `r` of a comparison point and farther
than `buf` from every site is a comparison; the rest are excluded, so
that spillover from the sites (displacement or a diffusion of benefits,
Bowers and Johnson 2003) does not reach the comparison. `buf` should be
several times `r`.

## Usage

``` r
bufas(x, y = NULL, site, comp, r, buf = 3 * r, lonlat = FALSE)
```

## Arguments

- x, y:

  The points: `x` and `y` numeric vectors of equal length; or `x` a
  matrix or data frame with columns named `x` and `y` (or `X` and `Y`,
  as `sf::st_coordinates()` names them, or `lon` and `lat` with
  `lonlat = TRUE`) and `y` `NULL`; or `x` an sf or sfc object of POINT
  geometries, whose coordinate reference system must agree with
  `lonlat`. An unnamed two-column matrix is read as `x` then `y`; other
  columns are never taken by position. Vectors given separately (`x`,
  `y`, and `w` or `t` where a function takes them) are matched by name
  when every one is named and no name repeats, as elsewhere in the
  package; otherwise by position. No missing or infinite values.

- site, comp:

  The sites and the comparison points, as coordinates in the form of `x`
  (longitude and latitude when `lonlat = TRUE`).

- r:

  The treatment radius: positive, in the unit of the coordinates (metres
  when `lonlat = TRUE`).

- buf:

  The distance from every site a comparison place keeps, from 0. Default
  `3 * r`.

- lonlat:

  `FALSE` (the default) when `x` and `y` are planar coordinates in one
  length unit; `TRUE` when they are longitude and latitude in degrees,
  which are then projected to metres by
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  about their own centre, and centres are returned in degrees. It is
  never guessed.

## Value

A list of class `bufas`: `pts`, a data frame with one row per place:
`grp` (a factor: treated, comparison, excluded), `dsite` and `dcomp`
(the distances to the nearest site and comparison point); `n`, the
counts of the groups; `par`, `r` and `buf`.

## Details

With \\d_s(i)\\ the distance from place \\i\\ to the nearest site and
\\d_c(i)\\ to the nearest comparison point, place \\i\\ is treated when
\\d_s(i) \le r\\, a comparison when \\d_s(i) \> r\\, \\d_c(i) \le r\\
and \\d_s(i) \>\\ `buf`, and excluded otherwise. A place within `r` of
both a site and a comparison point is treated. Distances are straight
lines in the plane of the coordinates (projected to metres when
`lonlat = TRUE`). The assignment is a design, not a finding: whether the
buffer is wide enough is a judgement about how far an effect can travel,
and the counts in `n` show how many places each choice leaves.

Errors: `x`, `y`, `site` or `comp` not coordinates of the forms
[`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md)
accepts, or not finite; `r` not one number above 0; `buf` below 0.

## Setting and notation

Places \\i = 1, \dots, n\\ at \\s_i\\, sites \\t_1, \dots, t_S\\,
comparison points \\c_1, \dots, c_C\\; \\d_s(i) = \min_k \lVert s_i -
t_k \rVert\\ and \\d_c(i) = \min_k \lVert s_i - c_k \rVert\\; \\r\\ the
radius and \\B\\ = `buf`.

## Algorithm

For each place the two nearest distances by a scan of all sites and
comparison points, \\O(n (S + C))\\, then the rule above in order:
treated first, then comparison, else excluded. Ties at a boundary go to
the side that includes it (\\\le r\\; a distance equal to `buf` is
excluded).

## Assumptions

Effects of a site reach no farther than \\r\\ for the treated and spill
over no farther than \\B\\: a comparison place within the true reach of
a site understates the effect (or, with displacement, overstates it).
Straight-line distance stands for exposure; along a street network it
can be much longer.

## References

Bowers, K. J. and Johnson, S. D. (2003). Measuring the geographical
displacement and diffusion of benefit effects of crime prevention
activity. *Journal of Quantitative Criminology*, 19(3), 275-301.
[doi:10.1023/A:1024909009240](https://doi.org/10.1023/A%3A1024909009240)

## See also

[`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md)
for the forms of the coordinates.

## Examples

``` r
set.seed(4)
p <- cbind(x = runif(200, 0, 5000), y = runif(200, 0, 5000))
b <- bufas(p, site = cbind(c(1000, 3500), c(1200, 3000)),
           comp = cbind(c(2500, 4500), c(500, 4000)), r = 330)
b
#> bufas: radius 330, buffer 990
#>    treated comparison   excluded 
#>          5          4        191 
```
