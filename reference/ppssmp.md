# Probability-proportional-to-size, balanced and spread samples

Draws a sample of fixed size `n` without replacement from a frame of
\\N\\ units (addresses, street segments, grid cells, police beats) with
inclusion probabilities proportional to a measure of size, from a seed,
so that the same seed gives the same rows in R and on the command line.
`"sys"` is systematic sampling in frame order, `"pivot"` the ordered
pivotal method, `"lpm"` the local pivotal method, which spreads the
sample over the space of `x` (coordinates), and `"cube"` the cube
method, which balances the sample on the totals of the columns of `x`.
The weights \\1/\pi_k\\ go to
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
or
[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md).

## Usage

``` r
ppssmp(
  size,
  n,
  method = c("sys", "pivot", "lpm", "cube"),
  x = NULL,
  seed = NULL
)
```

## Arguments

- size:

  The measure of size of each unit of the frame: numbers from 0 (all
  equal for equal probabilities).

- n:

  The sample size: one whole number from 1.

- method:

  `"sys"` (the default), `"pivot"`, `"lpm"` or `"cube"`.

- x:

  `NULL`, or for `"lpm"` the coordinates and for `"cube"` the balancing
  variables: a numeric matrix (or data frame, or vector) with one row
  per unit.

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647.

## Value

An object of class `ppssmp`, a list: `pik`, a data frame with a row per
unit of the frame (`row`, `size`, `pik`); `draw`, a data frame with a
row per drawn unit in frame order (`row`, `pik`, `w` = 1 / `pik`);
`bal`, for `"lpm"` and `"cube"`, a data frame (`var`, `tot` the
population total, `ht` its Horvitz-Thompson estimate from the sample,
`rel` = `ht / tot - 1`) whose first row is the sample size (`pik`
itself), else `NULL`; `x`, as given (a matrix, or `NULL`); `n`, `method`
and `seed`.

## Inclusion probabilities

With sizes \\a_k \ge 0\\, \\\pi_k = n a_k / \sum_j a_j\\; a unit with
\\\pi_k \ge 1\\ is taken with certainty (\\\pi_k = 1\\) and the rest
recomputed as \\\pi_k = (n - n_c) a_k / \sum\_{j \notin C} a_j\\, until
no \\\pi_k\\ exceeds 1 (as `sampling::inclusionprobabilities()`);
\\\sum_k \pi_k = n\\. Units of size 0 are never drawn.

## Designs

Uniforms \\u_1, u_2, \dots\\ come from the package's generator
([`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
from `seed`), \\2N + 1\\ of them, used in order.

- `"sys"`:

  \\C_k = \sum\_{j \le k} \pi_j\\; unit \\k\\ is drawn when an integer
  \\i\\ has \\C\_{k-1} \le u_1 + i \< C_k\\, i.e. \\\lceil C_k - u_1
  \rceil - \lceil C\_{k-1} - u_1 \rceil = 1\\ (Madow 1949). Its joint
  inclusion probabilities depend on the frame order; many are 0, so no
  unbiased variance estimator exists.

- `"pivot"`:

  the ordered pivotal method (Deville and Tillé 1998; Chauvet 2012):
  units with \\0 \< \pi \< 1\\ in frame order; the current unit \\a\\
  meets the next \\b\\ in a duel, with \\s = \pi_a + \pi_b\\ and the
  next uniform \\u\\: if \\s \< 1\\, \\(\pi_a, \pi_b) \to (s, 0)\\ when
  \\u \< \pi_a / s\\, else \\(0, s)\\; if \\s \ge 1\\, \\(1, s - 1)\\
  when \\u \< (1 - \pi_b)/(2 - s)\\, else \\(s - 1, 1)\\. The unit left
  fractional meets the next. Each duel keeps \\E\[\pi\]\\ and the sum,
  so the inclusion probabilities are kept and the size is \\n\\.

- `"lpm"`:

  the local pivotal method 2 (Grafström, Lundström and Schelin 2012):
  while two or more units are undecided, \\a\\ is the undecided unit at
  position \\\lfloor u m \rfloor + 1\\ among the \\m\\ undecided in
  frame order, \\b\\ its nearest undecided neighbour in squared
  Euclidean distance on the rows of `x` (the first in frame order on a
  tie), and they duel as above with the next uniform. Neighbours compete
  for inclusion, so the sample is spread over `x`. `x` is used as given:
  put coordinates on one scale first. \\O(N^2)\\ distance evaluations in
  all.

- `"cube"`:

  the cube method (Deville and Tillé 2004), flight and landing by
  suppression of variables. With \\z_k = (\pi_k, x_k) / \pi_k^{(0)}\\
  (\\p\\ constraints, the first the sample size), each step takes the
  first \\q + 1\\ undecided units \\S\\ in frame order (\\q = p\\, or
  the number undecided less one when that is smaller, the last columns
  of `x` dropped first), a vector \\v \ne 0\\ with \\\sum\_{k \in S} v_k
  z\_{kl} = 0\\ for the \\q\\ constraints kept (the null space by
  Gaussian elimination with partial pivoting; the first free column set
  to 1), \\\lambda_1 = \max\\\lambda: 0 \le \pi + \lambda v \le 1\\\\
  and \\\lambda_2\\ the same for \\-v\\, and moves \\\pi \to \pi +
  \lambda_1 v\\ with probability \\\lambda_2 / (\lambda_1 + \lambda_2)\\
  (when \\u \<\\ that), else \\\pi - \lambda_2 v\\: a martingale, so
  \\E\[I_k\] = \pi_k\\; every step makes at least one unit 0 or 1. The
  Horvitz-Thompson estimates of the totals of `x` equal the true totals
  exactly while all constraints are kept and nearly after landing
  (`bal`).

Values within \\10^{-9}\\ of 0 or 1 are set to 0 or 1 after each move; a
unit still fractional at the end (from rounding) is drawn when the next
uniform is below its value.

## Assumptions

Each design is a probability sample with the \\\pi_k\\ above, so the
Horvitz-Thompson estimator \\\sum\_{k \in s} y_k / \pi_k\\ is unbiased
for the total of any variable. Variance estimation for these designs
needs joint inclusion probabilities, which are not given here;
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
with the weights and no `psu` treats the sample as drawn with
replacement (conservative for these designs; Brus 2022, sections 8.2 and
9.1, discusses local-mean estimators for spread samples, which are not
computed).

Errors: `size` not finite numbers from 0 with at least `n` positive; `n`
not a whole number from 1; `method` not one of the four; `x` missing for
`"lpm"` or `"cube"`, given for `"sys"` or `"pivot"`, or not a finite
numeric matrix with one row per unit; `seed` not a whole number from 0
to 2147483647.

## References

Brus, D. J. (2022). *Spatial Sampling with R*. Chapman and Hall/CRC,
Boca Raton. Chapter 8, Sampling with probabilities proportional to size;
chapter 9, Balanced and well-spread sampling.

Madow, W. G. (1949). On the theory of systematic sampling, II. *The
Annals of Mathematical Statistics*, 20(3), 333-354.
[doi:10.1214/aoms/1177729988](https://doi.org/10.1214/aoms/1177729988)

Deville, J.-C. and Tillé, Y. (1998). Unequal probability sampling
without replacement through a splitting method. *Biometrika*, 85(1),
89-101.
[doi:10.1093/biomet/85.1.89](https://doi.org/10.1093/biomet/85.1.89)

Deville, J.-C. and Tillé, Y. (2004). Efficient balanced sampling: the
cube method. *Biometrika*, 91(4), 893-912.
[doi:10.1093/biomet/91.4.893](https://doi.org/10.1093/biomet/91.4.893)

Grafström, A., Lundström, N. L. P. and Schelin, L. (2012). Spatially
balanced sampling through the pivotal method. *Biometrics*, 68(2),
514-520.
[doi:10.1111/j.1541-0420.2011.01699.x](https://doi.org/10.1111/j.1541-0420.2011.01699.x)

Chauvet, G. (2012). On a characterization of ordered pivotal sampling.
*Bernoulli*, 18(4), 1320-1340.
[doi:10.3150/11-BEJ380](https://doi.org/10.3150/11-BEJ380)

Lohr, S. L. (2010). *Sampling: Design and Analysis*, 2nd ed.
Brooks/Cole, Boston. Chapter 6.

## See also

[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md),
[`clssmp()`](https://rootcoder007.github.io/crimlab/reference/clssmp.md)
(systematic pps of clusters),
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
and
[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md)
for the estimates.

## Examples

``` r
set.seed(1)
fr <- data.frame(e = runif(200), n = runif(200), calls = rpois(200, 20) + 1)
s <- ppssmp(fr$calls, 20, seed = 3)
head(s$draw)
#>   row        pik         w
#> 1   2 0.13641900  7.330357
#> 2  11 0.10718636  9.329545
#> 3  23 0.09257004 10.802632
#> 4  33 0.11693057  8.552083
#> 5  43 0.09744214 10.262500
#> 6  53 0.11693057  8.552083
# spread over the map, and balanced on the calls and the coordinates
ppssmp(fr$calls, 20, "lpm", x = fr[, c("e", "n")], seed = 3)$bal
#>   var      tot       ht         rel
#> 1 pik  20.0000  20.0000  0.00000000
#> 2   e 103.5319 100.0341 -0.03378460
#> 3   n  93.8032 100.5468  0.07189136
ppssmp(fr$calls, 20, "cube", x = fr[, c("calls", "e")], seed = 3)$bal
#>     var       tot         ht         rel
#> 1   pik   20.0000   20.00000  0.00000000
#> 2 calls 4105.0000 4105.00000  0.00000000
#> 3     e  103.5319   93.81147 -0.09388817
try(ppssmp(fr$calls, 20, "lpm", seed = 3))
#> Error : ppssmp: `x` is needed for method "lpm".
```
