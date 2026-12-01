# Text map of where the missing values are

Draws the missingness of a whole table as a grid, one character per cell
block, a console map that needs no graphics device, so it works over a
terminal connection, in a log, and in a plain-text summary.

## Usage

``` r
missgrid(data, height = 20L, width = 12L)
```

## Arguments

- data:

  A data frame whose missing cells are drawn as a grid.

- height:

  Whole number, default 20: the maximum number of lines (row blocks) in
  the map.

- width:

  Whole number, default 12: column names are cut to this many characters
  in the vertical legend.

## Value

A character vector of the printed lines, invisibly: a title rule, the
vertical column names, one line per block (a right-aligned first row
number, then one shade character per column), a blank line, the legend
and a closing rule. The map is printed with
[`cat()`](https://rdrr.io/r/base/cat.html) as a side effect.

## Details

Rows are binned so the map fits `height` lines; a block is drawn at the
shade its missing proportion falls in. A diagonal band, a block of rows
or a single ragged column is plain on the map and hidden in a column of
percentages.

The \\n\\ rows are split at the cut points
`unique(round(seq(0, n, length.out = b + 1)))` with \\b =
\min(\mathrm{height}, n)\\, giving consecutive blocks of nearly equal
size; each map line is one block, labelled with its first row number,
and each map column is one column of `data`. A cell's shade is \\s =
\lceil 4 m / k \rceil\\ for \\m\\ missing cells among the block's \\k\\
rows (computed in whole numbers): blank (\\s = 0\\) only when \\m = 0\\;
light (1) for a share \\m / k\\ in \\(0, 1/4\]\\, medium (2) in \\(1/4,
1/2\]\\, dark (3) in \\(1/2, 3/4\]\\ and full (4) in \\(3/4, 1\]\\, as
the legend line states. So a single missing cell in a block is always
visible, and a full block need not be all missing. Where the console
cannot show Unicode the shades are `" .-+#"`. Column names are written
vertically above the map, cut to `width` characters. A table with no
rows prints `"(no rows)"`. Errors: `data` not a data frame or without
columns; `height` not a positive whole number.

## See also

[`misspat`](https://rootcoder007.github.io/crimlab/reference/misspat.md),
[`missruns`](https://rootcoder007.github.io/crimlab/reference/missruns.md)

## Examples

``` r
set.seed(1)
df <- data.frame(
  complete = 1:100,
  block = c(rep(NA, 30), 31:100),
  scattered = ifelse(stats::runif(100) < 0.3, NA, 1), # simulated gaps
  mostlygone = c(1:10, rep(NA, 90))
)
missgrid(df)
#> ── Missingness map ───────────────────────────────────────────────
#>          cbsm
#>          olco
#>          moas
#>          pctt
#>          lktl
#>          e ey
#>          t rg
#>          e eo
#>            dn
#>             e
#>        1  █▒ 
#>        6  █░ 
#>       11  █▒█
#>       16  █ █
#>       21  █▓█
#>       26  █░█
#>       31   ░█
#>       36   ░█
#>       41    █
#>       46   ░█
#>       51   ▒█
#>       56   ░█
#>       61   ░█
#>       66   ▒█
#>       71    █
#>       76    █
#>       81    █
#>       86   ██
#>       91   ▒█
#>       96    █
#> 
#>   legend: ' ' none  '░' >0-25%  '▒' >25-50%  '▓' >50-75%  '█' >75-100% missing
#> ──────────────────────────────────────────────────────────────────
#> 

# a coarser map with short labels
missgrid(df, height = 5, width = 4)
#> ── Missingness map ───────────────────────────────────────────────
#>          cbsm
#>          olco
#>          moas
#>          pctt
#>        1  █░▒
#>       21  ▒▒█
#>       41   ░█
#>       61   ░█
#>       81   ▒█
#> 
#>   legend: ' ' none  '░' >0-25%  '▒' >25-50%  '▓' >50-75%  '█' >75-100% missing
#> ──────────────────────────────────────────────────────────────────
#> 

try(missgrid(df, height = 0))
#> Error : missgrid: `height` must be a single positive integer.
```
