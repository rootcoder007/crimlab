# Congruent matching cells of two cartridge-case surfaces

The congruent matching cells (CMC) score of Song (2013) for two breech
face impressions measured on the same pixel grid: the reference surface
is cut into square cells, each cell is registered on the compared
surface by the rotation and translation that maximise its correlation,
and a cell counts as congruent when its correlation is high and its
registration agrees with that of the other cells. The count is a score:
[`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md)
gives its precision and recall against the cut-off over a set of
comparisons of known truth (VanderPlas et al. 2020, sec. 16.4, Figures
16.6 and 16.8).

## Usage

``` r
cmcnt(
  a,
  b,
  cell,
  ang = seq(-30, 30, by = 3),
  maxs = 10,
  tccf = 0.5,
  tang = 6,
  ttr = 5,
  minv = 0.5
)

# S3 method for class 'cmcnt'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- a, b:

  The reference and compared surfaces: numeric matrices of one grid,
  with `NA` for missing pixels.

- cell:

  The cell side in pixels: a whole number from 3.

- ang:

  The rotation angles of `b` to try, in degrees. Default
  `seq(-30, 30, by = 3)`.

- maxs:

  The largest shift in pixels: a whole number from 0. Default `10`.

- tccf, tang, ttr:

  The thresholds \\T\_\rho, T\_\theta, T_x\\: correlation, degrees,
  pixels. Defaults `tccf = 0.5`, `tang = 6`, `ttr = 5`.

- minv:

  The smallest share of valid pixels of a cell: in (0, 1\]. Default
  `0.5`.

- x:

  A `cmcnt` result.

- ...:

  Further graphical arguments, for `plot.cmcnt()`.

- main, col, pal:

  The title, the colour of the CMC cells, and the palette of the
  surface.

## Value

A list of class `cmcnt`: `cells`, a data frame with one row per cell:
`row`, `col` (the cell's position in the tiling), `ccf`, `ang`, `dx`,
`dy`, `cmc`; `n`, the number of CMCs; `ncell`, the cells with a result;
`reg`, the consensus `ang`, `dx`, `dy`; `cell`; `a` (for the plot). Its
plot method draws `a` with the cells outlined, the CMCs filled (the
figure type of Figure 16.6).

Errors: `a` and `b` not numeric matrices of one size; a cell larger than
the surface; thresholds out of range.

## Setting and notation

Surfaces \\A\\ and \\B\\, matrices of heights on one grid (rows \\y\\,
columns \\x\\), pre-processed (form removed, filtered) by the user; `NA`
marks pixels outside the breech face. Cells \\C_k\\ of \\c \times c\\
pixels tile \\A\\. For an angle \\\theta\\ and shifts \\(\Delta x,
\Delta y)\\, \\B\_\theta\\ is \\B\\ rotated by \\\theta\\ about its
centre (bilinear interpolation, `NA` outside) and \$\$\rho_k(\theta,
\Delta x, \Delta y) = \mathrm{cor}\bigl(A\[C_k\], B\_\theta\[C_k +
(\Delta y, \Delta x)\]\bigr),\$\$ the Pearson correlation over the
pixels valid in both (the normalised cross-correlation of the cell).

## Estimator

For each cell, \\(\hat\theta_k, \widehat{\Delta x}\_k, \widehat{\Delta
y}\_k)\\ maximise \\\rho_k\\ over the grid of `ang` and the integer
shifts with \\\|\Delta x\|, \|\Delta y\| \le\\ `maxs`, and
\\\hat\rho_k\\ is the maximum. The consensus registration is the median
of each parameter over the cells with \\\hat\rho_k \ge T\_\rho\\, and
cell \\k\\ is a CMC when \$\$\hat\rho_k \ge T\_\rho,\\ \|\hat\theta_k -
\tilde\theta\| \le T\_\theta,\\ \|\widehat{\Delta x}\_k -
\widetilde{\Delta x}\| \le T_x,\\ \|\widehat{\Delta y}\_k -
\widetilde{\Delta y}\| \le T_x\$\$ (`tccf`, `tang`, `ttr`); the score is
the number of CMCs. Song (2013) states the congruence by thresholds on
these differences; Song et al. (2018) model the count among non-matching
pairs as binomial to give error rates, which is not done here.

## Algorithm

A full grid search: for each angle, \\B\\ is rotated once; each cell is
correlated at every shift. The cost is \\O(\text{cells} \times
\text{angles} \times (2\\\mathrm{maxs} + 1)^2 \times c^2)\\: meant for
modest images and search ranges (an FFT search is the tool for large
ones). A cell with less than `minv` of its pixels valid in \\A\\, or a
position with less than `minv` of the cell valid in both, is skipped, as
is a shift that moves the cell off the grid or a position where either
cell is constant; a cell with no admissible position has `NA` results
and is not a CMC. Ties keep the first maximum in the order angle, then
\\\Delta y\\, then \\\Delta x\\.

## Assumptions

The two surfaces share the pixel size and orientation convention; the
thresholds depend on the instrument and the pre-processing and must be
set from validation data; a large count supports a common source only as
far as the score distributions of known pairs show (Figure 16.7).

## References

VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
(2020). An introduction to firearms examination for researchers in
statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
(eds.), *Handbook of Forensic Statistics*, chapter 16, section 16.4,
Figures 16.6-16.8. Chapman and Hall/CRC, Boca Raton. ISBN
978-1-138-29540-7.
[doi:10.1201/9780367527709-16](https://doi.org/10.1201/9780367527709-16)

Song, J. (2013). Proposed NIST ballistics identification system (NBIS)
based on 3D topography measurements on correlation cells. *AFTE
Journal*, 45(2), 184-194.

Song, J., Vorburger, T. V., Chu, W., Yen, J., Soons, J. A., Ott, D. B.
and Zhang, N. F. (2018). Estimating error rates for firearm evidence
identifications in forensic science. *Forensic Science International*,
284, 15-32.
[doi:10.1016/j.forsciint.2017.12.013](https://doi.org/10.1016/j.forsciint.2017.12.013)

## See also

[`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md),
[`blfeat()`](https://rootcoder007.github.io/crimlab/reference/blfeat.md),
[`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md).

## Examples

``` r
set.seed(1)
a <- matrix(rnorm(40 * 40), 40)
b <- a[c(3:40, 1:2), ] + matrix(rnorm(1600, 0, 0.3), 40)
r <- cmcnt(a, b, cell = 10, ang = 0, maxs = 3)
r$n
#> [1] 12
r$reg
#> ang  dx  dy 
#>   0   0  -2 
op <- par(no.readonly = TRUE)
plot(r)

par(op)
```
