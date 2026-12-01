# Prospective hot-spotting: where the next burglaries are likely

Asks which places are at most risk in the coming days, given where and
when crimes happened recently. Burglary risk is raised near a recent
burglary for a few weeks (the near-repeat pattern), so Bowers, Johnson
and Pease (2004) score each cell of a grid by the recent incidents near
it, each weighted down with its distance and its age: \$\$risk(u) =
\sum_j \frac{1}{1 + d_j / cell} \cdot \frac{1}{1 + (at - t_j) /
tunit}\$\$ over the incidents \\j\\ with times \\t_j\\ in \\\[at - tw,
at)\\ whose distance \\d_j\\ from the centre of cell \\u\\ is at most
`bw` (an incident just outside `win` still raises the cells near the
edge) (in the paper, cells of 50 metres, 400 metres, two months,
distances in cells and ages in weeks). The `top` share of the cells with
the highest risk are the hot cells, and the incidents of the following
`ahead` time units test them: the share of those incidents that fell in
hot cells (the hit rate) and that share over the hot cells' share of the
area, the predictive accuracy index of Chainey, Tompson and Uhlig
(2008): \$\$\mathrm{hit} = \frac{h}{N}, \quad \mathrm{area} =
\frac{c_h}{C}, \quad \mathrm{pai} = \frac{h / N}{c_h / C},\$\$ with
\\N\\ the incidents in \\\[at, at + ahead)\\ inside `win`, \\h\\ those
in hot cells, \\c_h\\ the hot cells and \\C\\ all cells. A PAI of 1 is
what cells picked at random give; higher is better. Cells with no risk
are never hot, so fewer than `top` of the cells can be.

## Usage

``` r
prohs(
  x,
  y = NULL,
  t,
  at,
  win,
  cell,
  bw = NULL,
  tw = 60,
  tunit = 7,
  top = 0.1,
  ahead = 7
)
```

## Arguments

- x, y:

  The points in planar coordinates (project longitude and latitude with
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  first): `x` and `y` numeric vectors of equal length, or `x` a matrix
  or data frame with columns named `x` and `y`. At least two points; no
  missing values.

- t:

  The time of each incident (days, say): finite numbers.

- at:

  The moment of the forecast: incidents before it make the risk,
  incidents from it on test it.

- win:

  The study rectangle `c(xmin, xmax, ymin, ymax)`, cut into square cells
  of side `cell` from its lower left corner.

- cell:

  The side of a cell: one positive number.

- bw:

  `NULL` for 8 cells, or the distance within which an incident raises a
  cell's risk: one positive number.

- tw:

  The time before `at` within which an incident counts: one positive
  number. Default 60.

- tunit:

  The unit of age in the weight (7, the default, for weeks when `t` is
  in days): one positive number.

- top:

  The share of the cells marked hot: above 0 and at most 1. Default 0.1.

- ahead:

  The time after `at` whose incidents test the forecast: one number
  from 0. Default 7.

## Value

An object of class `prohs`, a list: `x`, `y`, the centres of the grid's
columns and rows; `z`, the risk, a matrix with one row per `x` and one
column per `y`; `hot`, a logical matrix of the hot cells (the
`ceiling(top * cells)` of highest risk with any, ties by position);
`eval`, a named vector: `n`, the incidents in `[at, at + ahead)` inside
`win`, `hits`, those in hot cells, `hit`, `area` (the hot share of the
cells) and `pai`; and `par`.

## Details

**Setting and notation.** Incidents \\j\\ at \\s_j\\ and times \\t_j\\;
`win` \\= (x_0, x_1, y_0, y_1)\\; the grid has \\n_x = \lceil (x_1 -
x_0) / \mathrm{cell} \rceil\\ columns and \\n_y\\ rows likewise, cell
\\(a, b)\\ the half-open square \\\[x_0 + a\\ \mathrm{cell}, x_0 + (a +
1)\mathrm{cell}) \times \[y_0 + b\\ \mathrm{cell}, y_0 + (b +
1)\mathrm{cell})\\ with centre \\u\\, so the last column and row may
reach past `win`; \\d_j = \lVert u - s_j \rVert\\ (Euclidean), \\C = n_x
n_y\\. A test incident counts in \\N\\ when its time is in \\\[at, at +
ahead)\\ and it lies in a cell of the grid.

**Algorithm.** Each recent incident adds to the cells within \\\lceil bw
/ cell \rceil + 1\\ cells of its own (those with \\d_j \le bw\\): \\O(n
(bw / cell)^2)\\. The cells are ranked by risk with a stable sort (ties
by position, column-major), the first \\\lceil top \cdot C \rceil\\ with
a positive risk are hot; `hit` is `NaN` when \\N = 0\\, `pai` also when
no cell is hot. Nothing is estimated: no standard error.

**Assumptions.** The near-repeat pattern (risk raised near recent
incidents, decaying with distance and time as the two weights say) holds
in the place and period; the incidents are recorded where and when they
happened.

The map forecasts where recorded incidents are likely; it says nothing
about any person in a hot cell, and patrols sent to hot cells record
more there, which can make the next forecast look better than it is.

Errors: non-finite places or times, `cell`, `bw`, `tw` or `tunit` not
above 0, `top` outside (0, 1\], `ahead` below 0, a grid of more than 1e8
cells.

## References

Bowers, K. J., Johnson, S. D. and Pease, K. (2004). Prospective
hot-spotting: the future of crime mapping? *British Journal of
Criminology*, 44(5), 641-658.
[doi:10.1093/bjc/azh036](https://doi.org/10.1093/bjc/azh036)

Chainey, S., Tompson, L. and Uhlig, S. (2008). The utility of hotspot
mapping for predicting spatial patterns of crime. *Security Journal*,
21(1-2), 4-28.
[doi:10.1057/palgrave.sj.8350066](https://doi.org/10.1057/palgrave.sj.8350066)

## See also

[`knxnr()`](https://rootcoder007.github.io/crimlab/reference/knxnr.md)
for the near-repeat pattern itself.

## Examples

``` r
set.seed(6)
n <- 300
p <- cbind(x = runif(n, 0, 2000), y = runif(n, 0, 2000))
day <- sort(sample(1:120, n, TRUE))
r <- prohs(p, t = day, at = 100, win = c(0, 2000, 0, 2000), cell = 100,
           bw = 400, ahead = 14)
r$eval
#>          n       hits        hit       area        pai 
#> 36.0000000  4.0000000  0.1111111  0.1000000  1.1111111 
image(r$x, r$y, r$z)
```
