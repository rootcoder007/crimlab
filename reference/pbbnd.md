# Bounds implied by rounding and suppression in a published table

A published count stands for every true count that could have produced
it. Rounded to the nearest multiple of `rnd`, a true count lies within
`rnd / 2` of it (randomly rounded, within `rnd - 1`); suppressed below a
limit `k` (a cell written `"<k"`, or a marker such as `"x"` with
`suplim = k`), it lies from 0 to `k - 1`. Given the cells of an earlier
period, `chg` holds every change the two columns allow, and an interval
that spans 0 cannot tell a rise from a fall. See `proof("pbbnd")`.

## Usage

``` r
pbbnd(
  x,
  rnd = NULL,
  kind = "nearest",
  suplim = NULL,
  supmar = c("x", "X", "s", "..", "F", "suppressed", "n/a"),
  prev = NULL,
  pop = NULL,
  prepop = NULL,
  per = 1000
)
```

## Arguments

- x:

  The published cells: numbers from 0, or text holding numbers (with
  thousands separators), `"<k"` and suppression markers.

- rnd:

  `NULL` (the numbers are exact), or the rounding base: one number above
  0.

- kind:

  `"nearest"` or `"random"` rounding. Default `"nearest"`.

- suplim:

  `NULL` (none: a marked cell without a `"<k"` limit is an error), or
  the suppression limit of the cells marked as suppressed without one.

- supmar:

  The text markers of a suppressed cell. Default
  `c("x", "X", "s", "..", "F", "suppressed", "n/a")`.

- prev:

  `NULL` (no change bounds), or the cells of an earlier period, in the
  form of `x`.

- pop, prepop:

  `NULL` (no rates), or the populations now and before: one number or
  one per cell, above 0.

- per:

  The rates are per `per` people: one positive number. Default `1000`.

## Value

An object of class `pbbnd`, a list: `bnd`, a data frame (`value` the
number read, `lower`, `upper`, `status` one of `"exact"`, `"rounded"`,
`"suppressed"` and `"missing"`), and `chg`, with `prev`, a data frame
(`chglo`, `chgup` the change's bounds, `pctlo`, `pctup` the percent
change's, and with populations `ratelo`, `rateup`, `preratelo`,
`prerateup`).

## Details

For a published count \\x\\ rounded to base \\r\\ = `rnd`, the true
count lies in \\\[\max(0, x - r/2), x + r/2\]\\ for `"nearest"` and in
\\\[\max(0, x - (r - 1)), x + (r - 1)\]\\ for `"random"`. A cell
suppressed below \\k\\ lies in \\\[0, k - 1\]\\. With the bounds
\\\[L_1, U_1\]\\ now and \\\[L_0, U_0\]\\ before, the change lies in
\\\[L_1 - U_0, U_1 - L_0\]\\ and the percent change in \\\[100 (L_1 /
U_0 - 1), 100 (U_1 / L_0 - 1)\]\\ (`NA` where the divisor is 0). With a
population \\P\\, a rate's bounds are \\\mathrm{per} \cdot L / P\\ and
\\\mathrm{per} \cdot U / P\\. These are the bounds of every count the
table allows, not a confidence interval: no probability is attached to
the values inside.

Errors: `x` or `prev` not numbers or text cells, a number below 0 or not
finite, or a text cell that is neither a number nor a suppression mark;
`prev` not one cell per cell of `x`; `rnd` not above 0; `kind` not one
of the two; a suppressed cell with neither a `"<k"` limit nor `suplim`;
`pop` or `prepop` not above 0, or not one number or one per cell; `per`
not above 0.

## Setting and notation

Cells \\j\\: \\x_j\\ the published value, \\r\\ the rounding base, \\k\\
the suppression limit; \\\[L_j, U_j\]\\ the bounds of the true count now
and \\\[L\_{0j}, U\_{0j}\]\\ before; \\P, P_0\\ the populations and
`per` the rate base.

## Algorithm

Each cell is classified (a number; a `"<k"` cell; a marker with
`suplim`), its bounds set by the formulas above (an unrounded number
without `rnd` is its own bound), and the change and rate bounds formed
by interval arithmetic. No search or iteration: the bounds are exact for
the stated rounding and suppression rules.

## Assumptions

The rounding rule and base and the suppression limit are those the
publisher used; a table with secondary suppression or with controlled
rounding that keeps totals additive has other (narrower, linked) bounds,
which are not computed. Each cell's bounds are taken alone: published
totals that would narrow them are not used.

## See also

[`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)
for the change of a published series with exact intervals, and
[`bandx()`](https://rootcoder007.github.io/crimlab/reference/bandx.md)
for banded categories.

## Examples

``` r
pbbnd(c("1,240", "35", "<5", "x"), rnd = 5, suplim = 10)
#> pbbnd: what the published cells allow
#>  value  lower  upper     status
#>   1240 1237.5 1242.5    rounded
#>     35   32.5   37.5    rounded
#>     NA    0.0    4.0 suppressed
#>     NA    0.0    9.0 suppressed
pbbnd(c(120, 15), rnd = 5, prev = c(100, 20), pop = 5e4)
#> pbbnd: what the published cells allow
#>  value lower upper  status
#>    120 117.5 122.5 rounded
#>     15  12.5  17.5 rounded
#>  chglo chgup     pctlo    pctup ratelo rateup
#>     15    25  14.63415 25.64103   2.35   2.45
#>    -10     0 -44.44444  0.00000   0.25   0.35
```
