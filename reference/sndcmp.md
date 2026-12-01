# Seasonal decomposition: classical and STL

Splits a monthly, quarterly, weekly or daily series into a trend, a
seasonal part and a remainder, and returns the seasonal figure, the
seasonally adjusted series and the strength of the trend and of the
seasonality. `mthd = "classical"` is the decomposition by moving
averages, as
[`stats::decompose()`](https://rdrr.io/r/stats/decompose.html);
`mthd = "stl"` is the seasonal-trend decomposition by loess of
Cleveland, Cleveland, McRae and Terpenning (1990), as
[`stats::stl()`](https://rdrr.io/r/stats/stl.html), with its robust
version for series with outliers.

## Usage

``` r
sndcmp(
  y,
  per = NULL,
  mthd = c("classical", "stl"),
  type = c("add", "mult"),
  ns = "periodic",
  nt = NULL,
  nl = NULL,
  ni = NULL,
  no = NULL,
  robust = FALSE,
  sdeg = 0,
  tdeg = 1,
  ldeg = tdeg,
  sjump = NULL,
  tjump = NULL,
  ljump = NULL,
  start = NULL
)

# S3 method for class 'sndcmp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The series, in period order: numbers, or a `ts` object, whose
  frequency and start then give `per` and `start`.

- per:

  The period \\n_p\\: the number of values in a cycle (12 for months, 4
  for quarters, 7 for days of the week), a whole number from 2; `NULL`
  (the default) takes the frequency of a `ts` `y` and is refused
  otherwise.

- mthd:

  `"classical"` (the default) or `"stl"`.

- type:

  `"add"` (the default) or `"mult"`.

- ns:

  The span \\n_s\\ of the seasonal loess: `"periodic"` (the default) or
  a whole number, odd and at least 7 by the authors' advice.

- nt, nl:

  `NULL` (the defaults above), or the spans \\n_t\\ of the trend and
  \\n_l\\ of the low-pass loess: whole numbers from 1.

- ni, no:

  `NULL` (the defaults above), or the passes of the inner loop (from 1)
  and of the outer, robustness loop (from 0).

- robust:

  `TRUE` for the robust fit: sets the defaults of `ni` and `no`.

- sdeg, tdeg, ldeg:

  The degrees of the three loess fits: 0 or 1 (`ldeg` defaults to
  `tdeg`).

- sjump, tjump, ljump:

  `NULL` (a tenth of the span, rounded up), or the three loess fits are
  computed at every that many points and joined by straight lines: whole
  numbers from 1 (1 fits every point).

- start:

  The season of the first value, from 1 to `per`; `NULL`: that of a `ts`
  `y`, else 1.

- x:

  A `sndcmp` result.

- ...:

  Passed to the base-graphics call that draws each panel.

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

A list of class `sndcmp`: `comp`, a data frame with a row per period
(`t`, `season`, `y`, `trend`, `seasonal`, `remainder` and `adjusted`,
the series less, or over, its seasonal part); `figure`, a data frame of
`season` and `effect` (the seasonal figure; for STL with a seasonal part
that changes, its mean for each season); `strength`, a named vector
(`trend`, `seasonal`); `rw`, the robustness weights of STL (`NULL` for
the classical method); `par`, the named vector of the STL parameters
used (`np`, `ns`, `nt`, `nl`, `ni`, `no`, `sdeg`, `tdeg`, `ldeg`,
`sjump`, `tjump`, `ljump`; `NULL` for the classical method); `mthd`,
`type` and `per`.

## Details

**Notation.** Values \\y_t\\, \\t = 1, \dots, n\\, trend \\T_t\\,
seasonal part \\S_t\\, remainder \\R_t\\. **Assumptions.** The seasonal
pattern repeats with a known period (fixed, for the classical method and
`ns = "periodic"`), the parts combine additively (or multiplicatively),
and the trend is smooth on the scale of the spans; the decomposition is
descriptive, with no standard errors.

**Classical.** With period \\p\\ = `per`, the trend \\T_t\\ is the
centred moving average of length \\p\\ (for even \\p\\, of \\p + 1\\
terms with weights \\1 / (2p)\\ at the two ends and \\1 / p\\ inside),
missing for the first and the last \\\lfloor p / 2 \rfloor\\ values. The
seasonal figure is the mean of the detrended values \\y_t - T_t\\ of
each season, less the mean of the \\p\\ means (for `type = "mult"`, of
\\y_t / T_t\\, over their mean), and \$\$y_t = T_t + S_t + R_t \quad
\textrm{or} \quad y_t = T_t S_t R_t.\$\$

**STL.** With the parameters named as in the paper (\\n_p\\ = `per`,
\\n_s\\ = `ns`, \\n_t\\ = `nt`, \\n_l\\ = `nl`, \\n_i\\ = `ni`, \\n_o\\
= `no`), each pass of the inner loop (their section 2.2) (1) detrends,
\\y - T\\; (2) smooths each cycle-subseries (the values of one season)
by loess with span \\n_s\\ and degree `sdeg`, extended one period at
each end; (3) passes the result through moving averages of lengths
\\n_p\\, \\n_p\\ and 3 and a loess of span \\n_l\\ and degree `ldeg`;
(4) takes the seasonal part as (2) less (3); (5) deseasonalises, \\y -
S\\; and (6) smooths that by loess with span \\n_t\\ and degree `tdeg`
for the trend. Loess at \\x\\ over the \\q\\ nearest points \\x_j\\ fits
a polynomial of degree 0 or 1 with the tricube weights \$\$w_j = \rho_j
\Big(1 - \Big(\frac{\|x_j - x\|}{h}\Big)^3\Big)^3,\$\$ \\h\\ the
distance to the furthest of the \\q\\ points, increased by \\\lfloor
(q - n) / 2 \rfloor\\ when the span \\q\\ exceeds the \\n\\ points. Each
pass of the outer loop sets the robustness weights from the remainder
\\R = y - T - S\\, \$\$\rho_t = B\Big(\frac{\|R_t\|}{6\\
\mathrm{median}\|R\|}\Big), \qquad B(u) = (1 - u^2)^2 \\ (u \< 1),\$\$
and runs the inner loop again with them. The arithmetic follows the
authors' program step by step (the thresholds 0.001 and 0.999 of the
weights, the fits at every `jump`-th point joined by straight lines, the
running sums of the moving averages), so the components equal those of
[`stats::stl()`](https://rdrr.io/r/stats/stl.html) to rounding error. As
there, the defaults are \\n_l\\ the least odd number from \\n_p\\,
\\n_t\\ the least odd number from \\1.5 n_p / (1 - 1.5 / n_s)\\, \\n_i =
2\\ and \\n_o = 0\\, or \\n_i = 1\\ and \\n_o = 15\\ with `robust`,
jumps of a tenth of each span, and spans raised to 3 and to the next odd
number. `ns = "periodic"` makes the seasonal part the same in every
cycle: the cycle-subseries are smoothed with a span of \\10 n + 1\\ and
degree 0 and the seasonal values of each season replaced by their mean.
With `type = "mult"` the logarithm of the series is decomposed and the
parts are returned as factors.

**Strength** (Wang, Smith and Hyndman 2006): with the variances taken
over the periods that have every part, \$\$F_T = \max\Big(0, 1 -
\frac{\mathrm{Var}(R)}{\mathrm{Var}(T + R)}\Big), \qquad F_S =
\max\Big(0, 1 - \frac{\mathrm{Var}(R)}{\mathrm{Var}(S + R)}\Big),\$\$ on
the logarithms of the parts for `type = "mult"`; `NA` when a denominator
is 0 (a constant series).

Missing values: the classical method keeps them: the trend is missing
wherever its window holds one, and the seasonal figure averages the
detrended values that are left (a season with nothing left is an error).
With missing values at the ends only this is what
[`stats::decompose()`](https://rdrr.io/r/stats/decompose.html) gives; it
refuses missing values inside the series. STL refuses them (fill gaps
first, for example with
[`kalfl()`](https://rootcoder007.github.io/crimlab/reference/kalfl.md)).

Errors: `y` not numbers; `per` not a whole number from 2; fewer than two
periods of values (classical) or not more than two (STL); `y` not
positive with `type = "mult"`; a span, a jump or a number of passes that
is not a whole number in its range; a degree other than 0 or 1; `start`
not a season from 1 to `per`.

The plot draws four panels, the series, the trend, the seasonal part and
the remainder, and returns the components drawn.

## References

Cleveland, R. B., Cleveland, W. S., McRae, J. E. and Terpenning, I.
(1990). STL: a seasonal-trend decomposition procedure based on loess.
*Journal of Official Statistics*, 6(1), 3-73.

Kendall, M., Stuart, A. and Ord, J. K. (1983). *The Advanced Theory of
Statistics*, vol. 3, 4th ed., chapter 46. Griffin, London.

Wang, X., Smith, K. and Hyndman, R. (2006). Characteristic-based
clustering for time series data. *Data Mining and Knowledge Discovery*,
13(3), 335-364.
[doi:10.1007/s10618-005-0039-x](https://doi.org/10.1007/s10618-005-0039-x)

## See also

[`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
for a test of seasonality and trend,
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
for a seasonal forecast,
[`kalfl()`](https://rootcoder007.github.io/crimlab/reference/kalfl.md)
to fill gaps before STL.

## Examples

``` r
x <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
d <- sndcmp(x, per = 4)
d$figure
#>   season     effect
#> 1      1 -0.5312500
#> 2      2  3.4687500
#> 3      3 -3.4479167
#> 4      4  0.5104167
d$strength
#>     trend  seasonal 
#> 0.9550205 0.9871101 
# STL of a monthly series, robust to its outliers
s <- sndcmp(log(AirPassengers), mthd = "stl", ns = 13, robust = TRUE)
head(s$comp)
#>   t season        y    trend     seasonal   remainder adjusted
#> 1 1      1 4.718499 4.810856 -0.081504283 -0.01085290 4.800003
#> 2 2      2 4.770685 4.815553 -0.074224714  0.02935651 4.844909
#> 3 3      3 4.882802 4.820250  0.030356110  0.03219621 4.852446
#> 4 4      4 4.859812 4.824946 -0.009303519  0.04416955 4.869116
#> 5 5      5 4.795791 4.830249 -0.019342145 -0.01511632 4.815133
#> 6 6      6 4.905275 4.835552  0.099650291 -0.02992717 4.805624
op <- par(no.readonly = TRUE)
plot(s)

par(op)
```
