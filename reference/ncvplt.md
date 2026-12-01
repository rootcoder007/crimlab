# Plots of NCVS estimates: trends and comparisons of methods

Two plots of the results of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
and
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md):
the estimates over the years with their intervals, the figure of BJS's
bulletins, and the comparison of two methods' relative standard errors
or p-values against the line of equality, the figure of the evaluation
of direct variance estimation.

## Usage

``` r
ncvplt(
  x,
  y = NULL,
  type = c("trend", "cmp"),
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)
```

## Arguments

- x:

  A result of
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
  [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
  or
  [`ncvst()`](https://rootcoder007.github.io/crimlab/reference/ncvst.md)
  (`"trend"`), or of
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
  [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
  [`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
  or
  [`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
  (`"cmp"`, on the horizontal axis).

- y:

  For `type = "cmp"`, the result on the vertical axis.

- type:

  `"trend"` (the default) or `"cmp"`.

- ...:

  Passed to the base-graphics call that draws the frame.

- main:

  `NULL` (a title from the data) or the title.

- col:

  `NULL` or colours, which override the palette.

- pal:

  `NULL` (the session palette) or a palette of
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

Invisibly, a data frame of the data drawn: for `"trend"`, `x` (the year
or pool), `series` (the group), `y` (the estimate, in the unit above),
`lo`, `hi` and `flag` (logical); for `"cmp"`, `x` and `y` (numeric, the
two methods' values row by row).

## Details

`type = "trend"` draws the estimate of each year (or pool) of `x`, a
result of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
or
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
with its interval, one line per group; an estimate whose `flag` is set
carries a "!", the mark of BJS's tables ("Interpret data with caution",
Tapp and Coen 2025), explained in the key. A result of
[`ncvst()`](https://rootcoder007.github.io/crimlab/reference/ncvst.md)
draws its `est`: each area over the periods, flagged by the criteria of
the state-level guide.

`type = "cmp"` puts the percent relative standard errors (`cv`) of `y`
against those of `x`, row by row, with the 45-degree line of equality:
estimates on the line have the same precision by both methods (Williams
et al. 2015, exhibits 2.3A, 2.3B and 2.4A, Taylor against GVF or
replication). When both results have p-values (`p`, from
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
or
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
with `test = TRUE`), the p-values are compared instead (exhibits 2.5A
and 2.6A). The two results must hold the same estimates in the same
order.

Outside R (the command line, Python, Go, Rust, Java, JavaScript)
`ncvplt()` returns the rows drawn, and `plotsvg("ncvplt", args)` draws
them as an SVG document with the package's style, the intervals as
bands.

What is drawn. `"trend"`: horizontal axis the year (or the pool of
years, labelled "Years"); vertical axis the estimate in the unit of the
first of the columns `rate` (per 1,000), `total` (victimizations), `pc`
(percent of victimizations), `prev` (percent victimized) or `incident`
(incidents) that `x` has; one line with points per group (`series`), the
groups offset sideways by 0.06 of a year so their intervals do not
overlap; each interval a vertical segment from `lo` to `hi`, drawn only
where both are finite; the key at the top right when there are groups or
flags. `"cmp"`: one point per row, `x`'s value horizontally and `y`'s
vertically, both percent relative standard errors (from 0 to the
largest) or both p-values (from 0 to 1), with the dashed line \\y = x\\;
no key.

The plot draws with the package's style
([`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md),
[`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)):
groups differ in colour, line type and point shape; the graphics
parameters are restored on exit.

Errors: `x` (or `y`) not a result of these functions with the columns
the plot needs; `y` missing for `type = "cmp"`, or with other rows than
`x`; those of the style options.

## References

Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct Variance
Estimation, Estimate Reliability, and Confidence Intervals for the
National Crime Victimization Survey*. NCJ 249242. Bureau of Justice
Statistics, Washington, DC.

Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*. NCJ
310547. Bureau of Justice Statistics, Washington, DC.

## See also

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md),
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md),
[`ncvst()`](https://rootcoder007.github.io/crimlab/reference/ncvst.md).

## Examples

``` r
set.seed(3)
np <- 600
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(2009:2011 + 0.1, each = np / 3),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 90)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
)
r <- ncvrt(inc, pop, by = "V3018")
ncvplt(r)

# Taylor against replication, as in exhibit 2.3A
ncvplt(r, ncvrt(inc, pop, by = "V3018", var = "brr"), type = "cmp")
```
