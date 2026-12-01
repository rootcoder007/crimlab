# Sliding-window and peak-searching screening along a route

Moves a window along one contiguous route (a road from one mile or
kilometre point to another), computes a screening measure in each window
from the positions of the collisions, and reports the window that
represents the route: the highest one (sliding window), or the highest
one whose measure is precise enough, with windows that grow until one is
(peak searching), the two methods of Highway Safety Manual section
4.2.2.

## Usage

``` r
slwin(
  pos,
  from,
  to,
  win = 0.1,
  step = win,
  w = NULL,
  meth = c("slide", "peak"),
  spf = NULL,
  k = NULL,
  kper = FALSE,
  cv = 0.5,
  stat = NULL
)
```

## Arguments

- pos:

  Positions of the collisions on the route.

- from, to:

  The start and end of the route.

- win:

  The window length (the base length of peak searching). Default 0.1.

- step:

  The increment of the sliding window (default `win`).

- w:

  `NULL` (the default) for a weight of 1 per collision, or a weight per
  collision (a cost).

- meth:

  `"slide"` or `"peak"` (default `"slide"`).

- spf:

  `NULL` (the default) for no predicted count (then `pred`, `eb`,
  `excess` and `cv` are `NA`, and `"peak"` is refused), or the SPF's
  collisions per unit length over the study period.

- k:

  The overdispersion of the SPF: a number from 0, needed with `spf`
  (default `NULL`).

- kper:

  `TRUE` when `k` is per unit length (default `FALSE`).

- cv:

  The limiting coefficient of variation of peak searching (default 0.5).

- stat:

  The ranking measure: `"n"`, `"sum"`, `"mean"` or `"excess"`; by
  default `"excess"` with `spf`, else `"mean"` with `w`, else `"n"`.

## Value

A list of class `slwin`: `tab`, one row per window (`len`, `lo`, `hi`,
`n`, `sum`, `mean`, `pred`, `eb`, `excess`, `cv`, `ok`, the last `TRUE`
for windows eligible to represent the route); `best`, the row of the
window chosen (`NA` when no window qualifies); `value`, its measure;
`meth`, `stat`, `from`, `to`.

## Windows

Route \\\[a, b\]\\, window length \\L\\, increment \\s\\. Windows start
at \\a, a + s, a + 2s, \dots\\ while their end is before \\b\\; the last
window is \\\[b - L, b\]\\ (the HSM shortens the last increment so that
the last window ends at the end of the route). A route no longer than
\\L\\ is one window. A collision at position \\x\\ is in window \\\[l,
h\]\\ when \\l \le x \le h\\, so one on a boundary counts in both
windows. Peak searching (`meth = "peak"`) uses windows of length \\L,
2L, 3L, \dots\\ placed with increment \\L\\ (the HSM's 0.1-mile windows,
then 0.2-mile windows stepping 0.1, ...), the last length being the
route's; the first length at which some window's coefficient of
variation is at most `cv` decides, and the window chosen is the one with
the largest measure among those.

## Measures

In each window: \\n\\ collisions, \\S = \sum w_j\\ of their weights
(`w`, e.g. relative severity index costs, HSM table 4-17), \\\bar w =
S/n\\ (HSM eq. 4-47, the average RSI cost). With a safety performance
function giving `spf` collisions per unit length over the study period
and overdispersion `k`, the predicted \\P = \\ `spf`\\\times \ell\\ for
a window of length \\\ell\\, the empirical Bayes expected count and its
variance \$\$v = \frac{1}{1 + kP},\quad E = vP + (1 - v)n,\quad
\mathrm{Var}(E) = (1 - v)E,\$\$ (HSM eq. 4-26, C-8, C-9), the excess
\\E - P\\ and its coefficient of variation \\\mathrm{CV} =
\sqrt{\mathrm{Var}(E)}/(E - P)\\ (eq. 4-1; `NA` when the excess is not
positive; the variance of \\P\\ is ignored, as in the HSM's measure).
When \\k\\ of the SPF is per unit length (\\k = k_0/\ell\\, as in HSM
eq. 10-7), give `kper = TRUE`. `stat` names the measure that ranks the
windows.

## Assumptions and limits

One route of one site type; the SPF rate is the same along the route (a
route with changing traffic should be split); collisions are located
without error. Only positions in \\\[a, b\]\\ are allowed. Windows on
several routes, and windows bridging routes of different types, are not
formed: call once per route.

Reproduces the windows of Highway Safety Manual (2010) Table 4-18 (mile
points 1.2 to 2.0, 0.3-mile windows, 0.1-mile increments), the window
positions of the peak-searching example of section 4.2.2 (0.47 miles:
last windows 0.37-0.47 and 0.27-0.47), and the RSI arithmetic of window
1d of section 4.4.2 (1,635,700 / 11 = 148,700).

## References

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 4,
section 4.2.2 (sliding window and peak searching, pp. 4-15 to 4-18,
equation 4-1) and section 4.4.2 sample problems (pp. 4-80 to 4-83,
equations 4-47 and 4-48). AASHTO, Washington, DC. ISBN
978-1-56051-477-0.

## See also

[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md),
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
[`pexcs()`](https://rootcoder007.github.io/crimlab/reference/pexcs.md).

## Examples

``` r
set.seed(1)
x <- c(runif(20, 1.2, 2), runif(8, 1.45, 1.55))
slwin(x, 1.2, 2, win = 0.3, step = 0.1)
#> slwin: sliding window from 1.2 to 2 
#>  len  lo  hi  n sum mean pred eb excess cv   ok
#>  0.3 1.2 1.5 12  12    1   NA NA     NA NA TRUE
#>  0.3 1.3 1.6 16  16    1   NA NA     NA NA TRUE
#>  0.3 1.4 1.7 14  14    1   NA NA     NA NA TRUE
#>  0.3 1.5 1.8 10  10    1   NA NA     NA NA TRUE
#>  0.3 1.6 1.9  7   7    1   NA NA     NA NA TRUE
#>  0.3 1.7 2.0 10  10    1   NA NA     NA NA TRUE
#> route represented by window 1.3-1.6: n = 16
slwin(x, 1.2, 2, win = 0.1, meth = "peak", spf = 12, k = 0.2, cv = 0.5)
#> slwin: peak searching from 1.2 to 2 
#>  len  lo  hi  n sum mean pred    eb   excess     cv    ok
#>  0.1 1.2 1.3  1   1    1  1.2 1.161 -0.03871     NA FALSE
#>  0.1 1.3 1.4  3   3    1  1.2 1.548  0.34839 1.5713 FALSE
#>  0.1 1.4 1.5  8   8    1  1.2 2.516  1.31613 0.5302 FALSE
#>  0.1 1.5 1.6  5   5    1  1.2 1.935  0.73548 0.8322 FALSE
#>  0.1 1.6 1.7  1   1    1  1.2 1.161 -0.03871     NA FALSE
#>  0.1 1.7 1.8  4   4    1  1.2 1.742  0.54194 1.0714 FALSE
#>  0.1 1.8 1.9  2   2    1  1.2 1.355  0.15484 3.3072 FALSE
#>  0.1 1.9 2.0  4   4    1  1.2 1.742  0.54194 1.0714 FALSE
#>  0.2 1.2 1.4  4   4    1  2.4 2.919  0.51892 1.8750 FALSE
#>  0.2 1.3 1.5 11  11    1  2.4 5.189  2.78919 0.4651  TRUE
#>  0.2 1.4 1.6 13  13    1  2.4 5.838  3.43784 0.4002  TRUE
#>  0.2 1.5 1.7  6   6    1  2.4 3.568  1.16757 0.9213 FALSE
#>  0.2 1.6 1.8  5   5    1  2.4 3.243  0.84324 1.2163 FALSE
#>  0.2 1.7 1.9  6   6    1  2.4 3.568  1.16757 0.9213 FALSE
#>  0.2 1.8 2.0  6   6    1  2.4 3.568  1.16757 0.9213 FALSE
#> route represented by window 1.4-1.6: excess = 3.438
```
