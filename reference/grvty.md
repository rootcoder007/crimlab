# Gravity model of crime trip distribution

Trips between zones (offenders' origin zones to the zones where they
offend) from the trips produced by each origin, the trips attracted by
each destination and an impedance that falls with the cost of travel:
the trip distribution step of the crime travel demand model of CrimeStat
IV, singly or doubly constrained.

## Usage

``` r
grvty(
  o,
  d,
  cost = NULL,
  par = NULL,
  fun = "negexp",
  imp = NULL,
  cons = "both",
  lam = 1,
  tau = 1,
  tol = 1e-10,
  maxit = 1000
)

# S3 method for class 'grvty'
plot(x, ..., main = NULL, pal = NULL)
```

## Arguments

- o:

  The productions: one number from 0 per origin zone.

- d:

  The attractions: one number from 0 per destination zone.

- cost:

  `NULL` or the `length(o)` by `length(d)` matrix of costs (needed
  unless `imp` is given; also used for `mcost`).

- par:

  The decay parameter \\\beta\\: one number from 0. `NULL` (the default)
  is accepted only with `imp`, which makes it unused; without `imp` it
  must be given.

- fun:

  `"negexp"` or `"power"`. Default `"negexp"`.

- imp:

  `NULL`, or the impedance matrix itself (from 0); then `fun` and `par`
  are ignored.

- cons:

  `"both"`, `"origin"` or `"dest"`. Default `"both"`.

- lam, tau:

  The exponents of the productions and attractions in the singly
  constrained models. Defaults `lam = 1`, `tau = 1`.

- tol, maxit:

  The tolerance and the most rounds of the balancing. Defaults
  `tol = 1e-10`, `maxit = 1000`.

- x:

  A `grvty` result.

- ...:

  Passed to the plotting layer.

- main, pal:

  Title and palette as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md).
  `NULL`, the defaults, give the default title and the session palette.

## Value

A list of class `grvty`: `trips` (the origin by destination matrix),
`a`, `b` (the balancing factors; 1 where unused), `orig`, `dest` (the
row and column totals of `trips`), `scale` (the factor applied to `d`, 1
unless `cons = "both"`), `mcost` (the mean cost of a trip, `NA` without
`cost`), `iter`, `conv`, `cons`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html): the drawn
cells, invisibly.

## Setting and notation

Origins \\i = 1, \dots, I\\ with productions \\O_i \ge 0\\; destinations
\\j = 1, \dots, J\\ with attractions \\D_j \ge 0\\; costs \\c\_{ij}\\
(distance, time); impedance \\f\_{ij} = e^{-\beta c\_{ij}}\\
(`fun = "negexp"`), \\c\_{ij}^{-\beta}\\ (`"power"`), with \\\beta\\ =
`par`, or a given matrix `imp`. The model (Levine 2013, eq. 28.12,
28.14-28.16; Wilson 1970) is \\T\_{ij} = a_i O_i^{\lambda} b_j
D_j^{\tau} f\_{ij}\\ with \$\$\text{origin: } a_i = \frac{1}{\sum_j
D_j^{\tau} f\_{ij}},\\ T\_{ij} = O_i a_i D_j^{\tau} f\_{ij};\qquad
\text{dest: } b_j = \frac{1}{\sum_i O_i^{\lambda} f\_{ij}},\\ T\_{ij} =
D_j b_j O_i^{\lambda} f\_{ij};\$\$ and, doubly constrained
(`cons = "both"`), \\T\_{ij} = a_i O_i b_j D^\*\_j f\_{ij}\\ with
\\D^\*\_j = D_j \sum_i O_i / \sum_j D_j\\ (attractions scaled to the
total productions, as CrimeStat balances them) and \$\$a_i =
\frac{1}{\sum_j b_j D^\*\_j f\_{ij}}, \qquad b_j = \frac{1}{\sum_i a_i
O_i f\_{ij}},\$\$ so that \\\sum_j T\_{ij} = O_i\\ and \\\sum_i T\_{ij}
= D^\*\_j\\. In the doubly constrained model the exponents \\\lambda,
\tau\\ are absorbed by the balancing factors and have no effect. It is
the maximum-entropy distribution given the totals and the total travel
cost (Wilson 1970).

## Algorithm

The single constraints are closed forms. The double constraint is the
Furness (iterative proportional fitting) iteration from \\b = 1\\:
\\a\\, then \\b\\, until \\\max_i \|\sum_j T\_{ij} - O_i\| \le\\ `tol`
\\\sum_i O_i\\ (the column totals are exact after each step), at most
`maxit` rounds; `conv` says whether it converged (with a warning in R
when it did not). It converges whenever a table with these totals and
the zero pattern of \\O_i D_j f\_{ij}\\ exists. Each round is \\O(IJ)\\.

## Assumptions and failure cases

The impedance and its parameter are taken as given: they are not
calibrated here (fit \\\beta\\ to observed trip lengths, for example
with
[`jtcal()`](https://rootcoder007.github.io/crimlab/reference/jtcal.md),
or try values and compare `mcost` with the observed mean cost). Trip
generation (the productions and attractions, modelled by regression on
zone attributes, e.g.
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md))
and the mode split
([`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md))
are separate steps not done here. An origin with trips but no reachable
attraction (all \\f\_{ij} D_j = 0\\), or a destination never reached, is
refused. Costs must be positive for the power function.

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 28 (and ch. 25-29 for the whole crime travel demand model).
Ned Levine & Associates, Houston, and the National Institute of Justice,
Washington, DC.

Wilson, A. G. (1970). *Entropy in Urban and Regional Modelling*. Pion,
London.

Ortuzar, J. de D. and Willumsen, L. G. (2011). *Modelling Transport*,
4th ed., ch. 5. Wiley, Chichester.
[doi:10.1002/9781119993308](https://doi.org/10.1002/9781119993308)

## See also

[`jtdecay()`](https://rootcoder007.github.io/crimlab/reference/jtdecay.md),
[`jtcal()`](https://rootcoder007.github.io/crimlab/reference/jtcal.md)

## Examples

``` r
xy <- cbind(c(0, 1, 2, 0), c(0, 0, 1, 2))
cst <- as.matrix(dist(xy))
g <- grvty(o = c(40, 10, 25, 5), d = c(20, 30, 20, 10), cost = cst,
           par = 0.8)
round(g$trips, 2)
#>       [,1]  [,2]  [,3] [,4]
#> [1,] 16.41 15.61  3.83 4.15
#> [2,]  1.39  6.56  1.39 0.65
#> [3,]  1.70  6.96 14.21 2.13
#> [4,]  0.49  0.87  0.57 3.07
plot(g)
```
