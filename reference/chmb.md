# The Chumbley score for two tool-mark profiles

Compares two striated tool-mark profiles by the deterministic Chumbley
score (Chumbley et al. 2010; Hadler and Morris 2018): each profile is
trimmed and detrended by its lowess smooth, the pair of windows of
`wopt` points with the largest correlation fixes the shift, and windows
of `wval` points at that shift are compared with windows at other shifts
by a standardised Wilcoxon rank-sum statistic. The validation windows
are stepped by `wval` from the best pair as the authors' own
implementation steps them (toolmaRk 0.0.2, `chumbley_non_random()`,
whose values this function reproduces): with windows numbered from 1 to
\\n_r\\ by their start, a step backward is taken while the next start is
at least 1, a step forward while it is below \\n_r\\, so the window
flush with the end of a profile is never used while the one flush with
its start is. Hadler and Morris (2018, p. 851) fix only steps of `wval`
from the best pair with no pixel shared between windows; which boundary
windows are used is not stated there. The asymmetry is that of the
reference software and is kept.

## Usage

``` r
chmb(a, b, wopt, wval, coarse = 0.25)
```

## Arguments

- a, b:

  The two profiles: finite numbers (heights along the mark).

- wopt, wval:

  The window lengths of the optimisation and validation steps: whole
  numbers from 2 with `wval <= wopt`.

- coarse:

  The lowess span of the detrending: positive (default 0.25).

## Value

A named numeric vector: `nsame`, `ndiff` (window pairs used), `u` (the
statistic) and `p` (its upper normal tail; `NaN` when either set is
empty).

## Details

VanderPlas et al. (2020, ch. 16, sec. 16.3) list the Chumbley score
among the methods that measure the similarity of two marks from 2D and
3D images.

**Detrending.** Each profile of length \\n\\ is trimmed to the positions
\\\mathrm{round}(0.01 n)\\ (at least 1) to \\\mathrm{round}(0.99 n)\\
(R's rounding, halves to even), and its residuals from
[`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md)
against \\1, \dots, m\\ (span `coarse`, 3 robustness steps, `delta`
\\0.01(m - 1)\\) are kept: \\y^{(1)}\\ and \\y^{(2)}\\.

**Optimisation.** With \\\rho(i, j; w)\\ the Pearson correlation of
\\y^{(1)}\_{i..i+w-1}\\ and \\y^{(2)}\_{j..j+w-1}\\, the pair \\(i^\*,
j^\*) = \arg\max\_{i,j} \rho(i, j; w\_{opt})\\ is found over all windows
(the smallest \\i\\, then \\j\\, among equal values); windows whose
spread is at the rounding level of the profile are left out.

**Validation.** Windows of \\w\_{val}\\ points are taken in steps of
\\w\_{val}\\ from the best pair: at the same shift \\j - i = j^\* -
i^\*\\ (forward from the end of the best windows and backward from their
start), giving the correlations \\s_1, \dots, s\_{n_s}\\, and along the
anti-diagonal through the best pair (one profile moving forward, the
other back), giving \\d_1, \dots, d\_{n_d}\\. With \\N = n_s + n_d\\,
\\R_k\\ the mid-ranks of all \\N\\ correlations and \\W\\ the sum of the
ranks of the \\s\\'s, \$\$u = \frac{W - n_s (N + 1)/2}{\sqrt{\frac{n_s
n_d}{N(N - 1)}\sum_k R_k^2 - \frac{n_s n_d (N + 1)^2}{4(N - 1)}}},
\qquad p = 1 - \Phi(u),\$\$ the Wilcoxon rank-sum statistic standardised
with its tie-corrected variance, referred to the standard normal (an
approximation: the correlations of overlapping profiles are not
independent, and \\n_s\\, \\n_d\\ are often small). Large \\u\\ means
the same-shift windows agree better than the others, as for marks made
by one tool. \\u\\ and \\p\\ are `NaN` when either set is empty.
Profiles shorter than `wopt` after trimming are refused.

**Notation.** Profiles \\a\\ (length \\n_1\\) and \\b\\ (\\n_2\\) as
above; windows are numbered from 1 by their first position.

**Algorithm.** All \\c_1 c_2\\ window pairs of the optimisation step are
scanned one lag at a time with running cross products (recomputed
exactly every 128 steps), \\O(c_1 c_2)\\. In the validation step a
window at the same shift is taken while its start is below the number of
windows of each profile, so a window that ends exactly at the end of a
profile is not used. Midranks give the ties.

**Assumptions.** The two marks are of comparable resolution and scale
and differ by a shift only (no stretch or rotation); the normal
reference treats the window correlations as independent, which they are
not.

## References

Chumbley, L. S., Morris, M. D., Kreiser, M. J. et al. (2010). Validation
of tool mark comparisons obtained using a quantitative, comparative,
statistical algorithm. *Journal of Forensic Sciences*, 55(4), 953-961.
[doi:10.1111/j.1556-4029.2010.01424.x](https://doi.org/10.1111/j.1556-4029.2010.01424.x)

Hadler, J. R. and Morris, M. D. (2018). An improved version of a tool
mark comparison algorithm. *Journal of Forensic Sciences*, 63(3),
849-855.
[doi:10.1111/1556-4029.13640](https://doi.org/10.1111/1556-4029.13640)

VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
(2020). An introduction to firearms examination for researchers in
statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
(eds.), *Handbook of Forensic Statistics*, chapter 16. Chapman and
Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-16](https://doi.org/10.1201/9780367527709-16)

## Examples

``` r
set.seed(1)
m <- cumsum(rnorm(700))
a <- m[1:600] + rnorm(600, sd = 0.2)
b <- m[51:650] + rnorm(600, sd = 0.2)
chmb(a, b, wopt = 120, wval = 30)
#>        nsame        ndiff            u            p 
#> 13.000000000  4.000000000  2.943920289  0.001620417 
```
