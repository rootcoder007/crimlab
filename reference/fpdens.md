# Fokker-Planck evolution of a count density

The density of the Ornstein-Uhlenbeck process fitted as in
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
evolved by the Fokker-Planck equation \\\partial_t p = -\partial_x
(\theta (\mu - x) p) + \frac{1}{2} \sigma^2 \partial_x^2 p\\. The scheme
is explicit and conservative on `ngrid` points \\x_i\\ from 0 to 1.5
times the largest count plus 1 (step \\\Delta\\): the flux between
neighbours is \$\$F\_{i+1/2} = v\_{i+1/2} \frac{p_i + p\_{i+1}}{2} -
\frac{\sigma^2}{2} \frac{p\_{i+1} - p_i}{\Delta}, \qquad v\_{i+1/2} =
\theta \left(\mu - \frac{x_i + x\_{i+1}}{2}\right),\$\$ none flows
through the edges, and \\p_i\\ changes by \\-h (F\_{i+1/2} - F\_{i-1/2})
/ \Delta\\. Each of the `nstep` steps of 0.05 is taken in the fewest
equal sub-steps \\h\\ that keep \\\sigma^2 h / (2 \Delta^2)\\ and \\\max
\|v\| h / \Delta\\ at or below 0.4, within the stability limit of the
explicit scheme (Press et al. 2007, section 20.2). The density is kept
non-negative and integrates to 1 (\\\sum_i p_i \Delta = 1\\). It starts
as a normal curve at the last count with standard deviation \\\sigma +
1\\ and tends to the stationary normal density of mean \\\mu\\ and
variance \\\sigma^2 / (2 \theta)\\ (`statvar`). A grid so fine that the
steps would exceed \\10^{10}\\ point updates is refused.

## Usage

``` r
fpdens(y, ngrid = 64, nstep = 200)
```

## Arguments

- y:

  The counts, in time order, three at least.

- ngrid:

  The grid points, at most 67108864 (2^26). Default 64.

- nstep:

  The steps (default 200).

## Value

A list of class `fpdens`: `theta`, `mu`, `sigma`, `grid`, `density`,
`peak` (the grid point of the highest density) and `statvar`.

## Details

Errors: `y` with fewer than three values or not finite; `ngrid` not a
whole number from 3 to \\2^{26}\\; `nstep` not a whole number from 0.

**Notation.** Grid points \\x_i\\, density values \\p_i\\, \\\theta\\,
\\\mu\\, \\\sigma\\ as in
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md).

**Algorithm.** The explicit conservative scheme above, `nstep` steps of
0.05 in stable sub-steps.

**Assumptions.** Those of
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md);
the zero-flux edges and the grid from 0 truncate the density.

## References

Risken, H. (1989). *The Fokker-Planck Equation*, 2nd ed. Springer.
[doi:10.1007/978-3-642-61544-3](https://doi.org/10.1007/978-3-642-61544-3)

Press, W. H., Teukolsky, S. A., Vetterling, W. T. and Flannery, B. P.
(2007). *Numerical Recipes: The Art of Scientific Computing*, 3rd ed.
Cambridge University Press.

## See also

Other counts over time:
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md),
[`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md),
[`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md),
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)

## Examples

``` r
set.seed(1)
f <- fpdens(rpois(200, 20))
f$peak
#> [1] 19.71429
```
