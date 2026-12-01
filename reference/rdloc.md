# Regression discontinuity by local polynomials

Estimates the jump at a cutoff in a running variable: the outcome's
(sharp design) or its ratio to the jump in the treatment (fuzzy design),
by local-linear fits on either side with kernel weights, with the
bandwidth of Imbens and Kalyanaraman (2012) or one given, conventional
and robust intervals, clustered errors and placebo cutoffs. Carrillo,
Lopez-Luzuriaga and Malik (2018, equation 6, p. 8) use the sharp design
in space: crime counts by distance to a restriction border, a line on
each side, within a window.

## Usage

``` r
rdloc(
  data,
  y,
  run,
  cut = 0,
  trt = NULL,
  bw = c("ik", "user"),
  h = NULL,
  kern = c("tri", "uni", "epa"),
  ci = c("robust", "conventional"),
  se = c("hc1", "cluster"),
  clus = NULL,
  ssc = c("G", "none"),
  plac = NULL,
  level = 0.95
)

# S3 method for class 'rdloc'
print(x, ...)

# S3 method for class 'rdloc'
summary(object, ...)

# S3 method for class 'rdloc'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- data:

  A data frame.

- y:

  The name of the outcome column.

- run:

  The name of the running-variable column.

- cut:

  The cutoff (treated from `cut` on). Default 0.

- trt:

  `NULL` (sharp) or the name of the treatment column (fuzzy).

- bw:

  `"ik"` (the default) or `"user"`.

- h:

  The bandwidth, for `bw = "user"`.

- kern:

  `"tri"` (the default), `"uni"` or `"epa"`.

- ci:

  `"robust"` (the default) or `"conventional"`: the interval named
  first.

- se:

  `"hc1"` (the default) or `"cluster"`.

- clus:

  The name of the cluster column, for `se = "cluster"`.

- ssc:

  `"G"` (the default) or `"none"`.

- plac:

  `NULL` or false cutoffs, none equal to `cut`.

- level:

  The confidence level. Default `0.95`.

- x:

  An object of class `rdloc`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html); for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  the base-graphics call.

- object:

  An object of class `rdloc`.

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

An object of class `rdloc`, a list: `coef`, two rows (`method`, `est`,
`se`, `stat`, `p`, `lo`, `hi`), the one of `ci` first; `h`; `n`, `nl`,
`nr`, the rows within the bandwidth (all, left, right); `ncl`; `ik`, the
steps of the bandwidth (`h1`, `f`, `vl`, `vr`, `m3`, `h2l`, `h2r`,
`m2l`, `m2r`, `ck`; `NULL` for `"user"`); `placebo` (`cut`, `est`, `se`,
`p`, `n`; `NULL` without `plac`); `cut`, `kern`, `fuzzy`, `se`, `level`.
[`summary()`](https://rdrr.io/r/base/summary.html) returns `coef`.

The attribute `"plt"` of the result holds what
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws: `bins`,
the outcome's means in 20 equal bins of the running variable on each
side (`x` the midpoint, `y`, `n`, `side`), and `fit`, the ends of the
local-linear line of each side over the rows within the bandwidth, with
the kernel's weights (`x`, `y`, `side`).

## Details

Use it when a rule assigns a treatment by a threshold in a measured
score (a risk score, a distance, a date) and the question is whether the
outcome jumps there. The estimate is local: it holds for units near the
cutoff, and it is credible only when units cannot place themselves on
one side of it (see
[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md)).

The fit. With \\r_i\\ the running variable less `cut`, \\D_i = 1(r_i \ge
0)\\ and \\h\\ the bandwidth, \$\$(\hat\alpha, \hat\tau, \hat\beta,
\hat\gamma) = \arg\min \sum_i K(r_i / h) \\ (y_i - \alpha - \tau D_i -
\beta r_i - \gamma D_i r_i)^2,\$\$ and the jump \\\hat\tau\\ is the
difference of the two local-linear intercepts. Fuzzy (`trt` given):
two-stage least squares of `y` on the treatment, instrumented by `D`,
with `1, r, D r` and the same weights, which is the ratio of the jumps
in `y` and in the treatment. Kernels (`kern`, each on \\\[-1, 1\]\\):
`"tri"` (the default, \\K(u) = 1 - \|u\|\\, the edge kernel Imbens and
Kalyanaraman recommend, p. 941), `"uni"` (a constant: a plain window, as
Carrillo et al.), `"epa"` (\\K(u) = \frac{3}{4}(1 - u^2)\\).

The bandwidth (`bw`): `"ik"` (the default), the algorithm of Imbens and
Kalyanaraman (2012, section 4.2, steps 1-3, equations 11-17, p. 941-943)
for the outcome: a pilot \\h_1 = 1.84 S_X N^{-1/5}\\ (\\S_X\\ the
standard deviation of the running variable, \\N\\ the rows) for the
density \\f\\ and the variances \\\sigma\_-^2\\, \\\sigma\_+^2\\ at the
cutoff, a cubic with a jump for the third derivative, local quadratics
within \\h\_{2,\pm}\\ for the second derivatives \\m\_\pm''\\, the
regularisation terms \\r\_\pm = 2160 \sigma\_\pm^2 / (N\_{2,\pm}
h\_{2,\pm}^4)\\ (\\N\_{2,\pm}\\ the rows within \\h\_{2,\pm}\\), and
\$\$h = C_K \left(\frac{\sigma\_-^2 + \sigma\_+^2}{f \\ ((m\_+'' -
m\_-'')^2 + r\_+ + r\_-)}\right)^{1/5} N^{-1/5}\$\$ with \\C_K = (C_2 /
(4 C_1))^{1/5}\\ from the kernel's moments (their Lemma 3.1; 3.4375 for
the triangle, 2.70 for the uniform on `[-1, 1]`, which is their 5.40 for
the uniform on `[-1/2, 1/2]`). For a fuzzy design it is the outcome's
bandwidth, the simplification the paper offers (p. 946); its fuzzy
formula (equation 24) is not built, as the paper does not say at which
bandwidth its preliminary `tau` is estimated. `"user"`: the bandwidth
`h`. The selector of Calonico, Cattaneo and Titiunik (2014, section 4)
is not built.

Intervals (`ci`): both are returned in `coef`, the one named first.
`"robust"` (the default): Calonico, Cattaneo and Titiunik (2014) bias-
correct the local-linear estimate with a local-quadratic one at a pilot
bandwidth `b` and widen the variance accordingly; with `b = h` the
bias-corrected estimate is the local-quadratic estimate and its robust
variance is that estimate's variance (their Remark 7, p. 2305), which is
what is computed: the row `"robust"` gives the local-quadratic estimate,
its standard error and interval (`b != h` is not built).
`"conventional"`: the local-linear estimate with its own standard error,
which ignores the smoothing bias. Standard errors (`se`) from the rows'
scores of the weighted least-squares fit on the \\m\\ rows in the
window, \\k = 2(p + 1)\\ coefficients (intercept, jump and \\p\\ powers
on each side): `"hc1"`, heteroskedasticity-robust, or `"cluster"` by
`clus`. `ssc = "G"` multiplies the sandwich by \\\frac{G}{G - 1}
\frac{m - 1}{m - k}\\, \\G\\ the clusters in the window (for `"hc1"` \\G
= m\\, so the factor is \\m / (m - k)\\), the factor of
`sandwich::vcovCL(type = "HC1")` on that regression (Zeileis, Koll and
Graham 2020) and of Stata's `regress, vce(robust)` and `vce(cluster)`;
`"none"` gives the plain sandwich (HC0, CR0). `rdrobust` applies its HC1
factor on each side separately, \\m_s / (m_s - p - 1)\\, so its standard
errors differ slightly. The normal gives the intervals.

Placebo cutoffs (`plac`): at each false cutoff the same sharp fit of `y`
(the same `h` and kernel, conventional errors) on the rows of that side
of the true cutoff only, so that the true jump cannot enter; jumps found
there speak against the design. For the density of the running variable
at the cutoff see
[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md).

Notation and assumptions: rows \\i = 1, \dots, n\\ with outcome \\y_i\\,
running variable \\r_i\\ (less `cut`) and, fuzzy, treatment \\t_i\\; the
estimand is \\\tau = \lim\_{r \downarrow 0} E\[y \mid r\] - \lim\_{r
\uparrow 0} E\[y \mid r\]\\ (sharp) or its ratio to the jump in \\E\[t
\mid r\]\\ (fuzzy). It is the effect at the cutoff when the conditional
means of the potential outcomes are continuous in \\r\\ there (no
manipulation, no other rule changing at `cut`); the fuzzy ratio further
needs monotone take-up and exclusion. With \\X\\ the weighted design,
\\W = \mathrm{diag}\\K(r_i / h)\\\\ and \\\hat e_i\\ the residuals, the
`"hc1"` variance is \\c\\ \[(X^\top W X)^{-1} X^\top W
\mathrm{diag}(\hat e_i^2) W X (X^\top W X)^{-1}\]\_{\tau\tau}\\ with \\c
= \frac{G}{G - 1} \frac{m - 1}{m - k} = \frac{m}{m - k}\\ under
`ssc = "G"` (\\G = m\\, the rows of positive weight) and 1 under
`"none"`. Algorithm: weighted least squares in closed form; the IK
bandwidth is the closed-form sequence of steps above, nothing is
iterated.

Regression discontinuity as a test of the impact of a decision is row 4
of Barocas, Hardt and Narayanan (2023, Table 7.1).

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
binned means and the local-linear line of each side, whose gap at the
cutoff is the conventional estimate of a sharp design (for a fuzzy one,
the jump in the outcome, the numerator of the ratio), and with `plac`
the jump at each placebo cutoff with its normal interval; it returns a
list of what it drew (`bins`, `fit`, `placebo`).

## References

Imbens, G. and Kalyanaraman, K. (2012). Optimal bandwidth choice for the
regression discontinuity estimator. *Review of Economic Studies*, 79(3),
933-959.
[doi:10.1093/restud/rdr043](https://doi.org/10.1093/restud/rdr043)

Zeileis, A., Koll, S. and Graham, N. (2020). Various versatile
variances: an object-oriented implementation of clustered covariances in
R. *Journal of Statistical Software*, 95(1), 1-36.
[doi:10.18637/jss.v095.i01](https://doi.org/10.18637/jss.v095.i01)

Calonico, S., Cattaneo, M. D. and Titiunik, R. (2014). Robust
nonparametric confidence intervals for regression-discontinuity designs.
*Econometrica*, 82(6), 2295-2326.
[doi:10.3982/ECTA11757](https://doi.org/10.3982/ECTA11757)

Carrillo, P. E., Lopez-Luzuriaga, A. and Malik, A. S. (2018). Pollution
or crime: the effect of driving restrictions on criminal activity.
*Journal of Public Economics*, 164, 50-69.
[doi:10.1016/j.jpubeco.2018.05.007](https://doi.org/10.1016/j.jpubeco.2018.05.007)

Lee, D. S. and Lemieux, T. (2010). Regression discontinuity designs in
economics. *Journal of Economic Literature*, 48(2), 281-355.
[doi:10.1257/jel.48.2.281](https://doi.org/10.1257/jel.48.2.281)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`rddens()`](https://rootcoder007.github.io/crimlab/reference/rddens.md),
[`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)

## Examples

``` r
set.seed(5)
d <- data.frame(r = runif(2000, -1, 1))
d$y <- 1 + 0.8 * d$r + 0.5 * (d$r >= 0) + rnorm(2000, 0, 0.3)
f <- rdloc(d, "y", "r")
f
#> rdloc: sharp regression discontinuity at 0, tri kernel, bandwidth 0.9542 (Imbens-Kalyanaraman); 964 + 947 rows within it
#>        method    est      se  stat         p     lo     hi
#>        robust 0.4699 0.04643 10.12 4.503e-24 0.3789 0.5609
#>  conventional 0.4777 0.03132 15.25 1.594e-52 0.4163 0.5391
plot(f)

# a given bandwidth, the uniform kernel and two placebo cutoffs
summary(rdloc(d, "y", "r", bw = "user", h = 0.3, kern = "uni",
              plac = c(-0.5, 0.5)))
#>         method       est         se     stat            p        lo        hi
#> 1       robust 0.5041150 0.07658803 6.582165 4.636466e-11 0.3540053 0.6542248
#> 2 conventional 0.4957812 0.05139418 9.646642 5.079158e-22 0.3950505 0.5965120
# fuzzy: treatment taken up more often above the cutoff
d$t <- as.numeric(runif(2000) < 0.2 + 0.6 * (d$r >= 0))
d$y2 <- 1 + 0.8 * d$r + 0.7 * d$t + rnorm(2000, 0, 0.3)
rdloc(d, "y2", "r", trt = "t")$coef
#>         method       est         se      stat            p        lo        hi
#> 1       robust 0.7215609 0.07371029  9.789147 1.253490e-22 0.5770914 0.8660304
#> 2 conventional 0.7069529 0.04956088 14.264332 3.650694e-46 0.6098153 0.8040904
```
