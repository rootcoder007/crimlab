# Ratio and regression estimators, one- and two-phase

Estimates the total and the mean of a survey variable `y` with the help
of an auxiliary variable `x` whose population total `tx` is known (the
recorded offences of every division, the calls of every beat, last
year's census count): the ratio estimator, which scales the estimated
ratio \\\hat B = \hat t_y / \hat t_x\\ by `tx`, and the regression
estimator, which corrects the estimated total along the fitted line.
With `x1`, the auxiliary total is itself estimated from a larger
first-phase simple random sample (two-phase, or double, sampling).
Standard errors are by linearisation in the design of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md):
strata, first-stage units, weights and finite population corrections.

## Usage

``` r
svyrat(
  y,
  x,
  tx = NULL,
  w = NULL,
  strata = NULL,
  psu = NULL,
  fpc = NULL,
  type = c("ratio", "reg"),
  N = NULL,
  x1 = NULL,
  level = 0.95,
  lonely = c("fail", "certainty", "adjust"),
  narm = FALSE
)
```

## Arguments

- y:

  The survey variable: finite numbers, one per respondent.

- x:

  The auxiliary variable, one per respondent.

- tx:

  The population total of `x`: needed with one phase, refused with `x1`
  (default `NULL`).

- w:

  `NULL` (the default: weight 1 each) or the sampling weights: positive
  numbers.

- strata:

  `NULL` (the default: one stratum) or the stratum of each respondent:
  labels.

- psu:

  `NULL` (each respondent its own) or the first-stage unit of each
  respondent: labels.

- fpc:

  `NULL` (the default: first-stage units drawn with replacement, \\f_h =
  0\\) or the number of first-stage units in the population of each
  respondent's stratum (constant within strata).

- type:

  `"ratio"` (the default) or `"reg"`.

- N:

  `NULL` (the default: the mean is `NA` and \\\hat N\\ takes the place
  of \\N\\ in the regression estimator), or the population size: for the
  mean, for the regression estimator's intercept term, and needed with
  `x1`.

- x1:

  `NULL` (the default: one phase), or the `x` values of the whole
  first-phase sample (two-phase ratio estimation).

- level:

  The confidence level of the intervals. Default `0.95`.

- lonely:

  What a stratum with one first-stage unit does to the variance:
  `"fail"` (refused), `"certainty"` or `"adjust"` (default `"fail"`).

- narm:

  `TRUE` to drop respondents with a missing value (default `FALSE`).

## Value

An object of class `svyrat`, a list: `est`, a data frame with rows
`"ratio"` or `"slope"`, `"total"` and `"mean"` (the mean `NA` without
`N`) and columns `par`, `est`, `se`, `lo`, `hi`; `coef`, the line drawn
(`b0`, `b1`: 0 and the ratio, or the regression coefficients); `xbar`,
`ybar` (weighted sample means), `xu` (the population or first-phase mean
of `x`, `NA` without `N`), `df`, `n`, `type`, `phase` (1 or 2), `level`,
and `data` (`x`, `y`).

## Notation

Respondents \\i = 1, \dots, n\\ with weights \\w_i\\ (1 without `w`),
values \\y_i\\ and \\x_i\\; \\\hat t_y = \sum_i w_i y_i\\, \\\hat t_x =
\sum_i w_i x_i\\, \\\hat N = \sum_i w_i\\; \\t_x\\ (`tx`) the known
population total of \\x\\ and \\N\\ (`N`) the population size when
given. Estimands: the population total \\t_y = \sum\_{U} y\\, the mean
\\t_y / N\\, and the ratio \\B = t_y / t_x\\ or the population
least-squares slope.

## Ratio estimator

\$\$\hat B = \frac{\hat t_y}{\hat t_x}, \qquad \hat t\_{yr} = \hat B
t_x, \qquad \hat{\bar y}\_r = \hat t\_{yr} / N,\$\$ with residuals \\e_i
= y_i - \hat B x_i\\. The variance is the design variance (below) of the
total of the influence values \\u_i = w_i e_i t_x / \hat t_x\\ for
\\\hat t\_{yr}\\ and \\u_i = w_i e_i / \hat t_x\\ for \\\hat B\\. In a
simple random sample this is Lohr's (2010) eq. 4.11, \\\widehat V(\hat
t\_{yr}) = (1 - n/N) (t_x / \bar x)^2 s_e^2 / n\\, the factor \\t_x /
\hat t_x\\ included (eq. 4.9).

## Regression estimator

With \\\bar x_w = \hat t_x / \hat N\\, \\\bar y_w = \hat t_y / \hat N\\,
\$\$\hat B_1 = \frac{\sum_i w_i (x_i - \bar x_w)(y_i - \bar y_w)}{\sum_i
w_i (x_i - \bar x_w)^2}, \quad \hat B_0 = \bar y_w - \hat B_1 \bar x_w,
\quad \hat t\_{y,reg} = \hat t_y + \hat B_0 (N - \hat N) + \hat B_1
(t_x - \hat t_x),\$\$ \\N\\ replaced by \\\hat N\\ when not given (then
the middle term is 0). The residuals are \\e_i = y_i - \hat B_0 - \hat
B_1 x_i\\ and the influence values \\u_i = w_i e_i\\ for the total and
\\u_i = w_i (x_i - \bar x_w) e_i / \sum_j w_j (x_j - \bar x_w)^2\\ for
the slope. In a simple random sample this is Lohr's eq. 4.15 and 4.19
times \\N\\: \\\hat{\bar y}\_{reg} = \bar y + \hat B_1 (\bar x_U - \bar
x)\\, with \\(1 - n/N) s_e^2 / n\\, \\s_e^2 = \sum e_i^2 / (n - 1)\\
(the g-weights of the calibration form are not applied: this is the
residual form of eq. 4.19, which `survey::svyglm()` with
[`predict()`](https://rdrr.io/r/stats/predict.html) does not give
exactly).

## Design variance

As in
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md):
\\U\_{hj}\\ the sum of the \\u_i\\ of first-stage unit \\j\\ of stratum
\\h\\, \\n_h\\ the first-stage units sampled there and \\f_h = n_h /
N_h\\ (\\N_h\\ from `fpc`; 0 without it), \$\$\widehat V = \sum_h (1 -
f_h) \frac{n_h}{n_h - 1} \sum_j (U\_{hj} - \bar U_h)^2,\$\$ a stratum of
one first-stage unit handled by `lonely` as in
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md);
\\d\\ = first-stage units less strata degrees of freedom. Without `psu`
every respondent is its own first-stage unit.

## Two-phase ratio estimator

With `x1`, the \\x\\ values of a first-phase simple random sample of
\\n^{(1)}\\ units from \\N\\, and `y`, `x` those of a simple random
subsample of \\n^{(2)}\\ of them (Lohr 2010, section 12.3.1, eq. 12.9
and 12.11): \$\$\hat t^{(2)}\_{yr} = \hat t^{(1)}\_x \frac{\bar
y^{(2)}}{\bar x^{(2)}}, \quad \widehat V = N^2 \left(1 -
\frac{n^{(1)}}{N}\right) \frac{s_y^2}{n^{(1)}} + N^2 \left(1 -
\frac{n^{(2)}}{n^{(1)}}\right) \frac{s_e^2}{n^{(2)}},\$\$ \\\hat
t^{(1)}\_x = N \bar x^{(1)}\\, \\s_y^2\\ and \\s_e^2\\ on \\n^{(2)} -
1\\ from the subsample, \\e_i = y_i - \hat B x_i\\; \\d = n^{(2)} - 1\\.
Only simple random sampling at both phases is done, and only the ratio
form: the standard error of \\\hat B\\ itself is not given (`NA`).

Intervals are \\\hat\theta \pm t\_{1 - \alpha/2, d} \sqrt{\widehat V}\\.
Lohr (2010) uses 1.96; with many degrees of freedom the two agree.

## Assumptions

Both estimators are consistent but biased in small samples (the bias of
the ratio estimator is of order \\1/n\\, Lohr eq. 4.6); the
linearisation variance needs a sample large enough that \\\hat t_x\\ is
close to \\t_x\\ (Lohr suggests \\CV(\bar x) \le 0.1\\). Neither needs a
model to be true for consistency, but they gain precision only when
\\y\\ is nearly proportional to \\x\\ (ratio) or linear in it
(regression). Separate ratio estimators by stratum are not computed (the
combined one is).

Reproduces Lohr (2010) Example 4.9 (photo and field counts of dead
trees, N = 100, mean photo count 11.3: regression estimate 11.99 with SE
0.408, total 1199 with SE 40.8).

Errors: `y` or `x` not finite numbers of one length, at least two;
missing values without `narm`; `w` not positive; `tx` missing (one
phase) or not one finite number; `N` not one number at least the sample;
`x` summing to 0 (ratio) or constant (regression); `x1` with `w`,
`strata`, `psu`, `fpc`, `tx` or `type = "reg"`, without `N`, or shorter
than `y`; the design errors of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md).

## References

Lohr, S. L. (2010). *Sampling: Design and Analysis*, 2nd ed.
Brooks/Cole, Boston. Chapter 4 (sections 4.1, 4.3, pp. 118-142) and
chapter 12 (section 12.3, pp. 477-481).

Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley, New York.
Chapters 6 and 7, section 12.6. ISBN 978-0-471-16240-7.

Brus, D. J. (2022). *Spatial Sampling with R*. Chapman and Hall/CRC,
Boca Raton. Chapter 10 (model-assisted estimation) and 11 (two-phase
sampling).

## See also

[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
for the ratio of two estimated totals without a known total;
[`ppssmp()`](https://rootcoder007.github.io/crimlab/reference/ppssmp.md)
and
[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md)
for drawing the sample.

## Examples

``` r
# Lohr Example 4.9: photo (x) and field (y) counts on 25 of 100 plots
x <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10,
       9, 6, 11, 7, 9, 11, 10, 10)
y <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12,
       9, 12, 13, 11, 10, 9, 8)
r <- svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
            type = "reg", N = 100)
r$est
#>     par          est         se          lo           hi
#> 1 slope    0.6132743  0.1259284    0.353371    0.8731777
#> 2 total 1198.9292035 40.7983114 1114.725627 1283.1327797
#> 3  mean   11.9892920  0.4079831   11.147256   12.8313278
svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), N = 100)$est
#>     par         est          se           lo          hi
#> 1 ratio    1.090566  0.04532288    0.9970242    1.184108
#> 2 total 1232.339623 51.21485411 1126.6373589 1338.041886
#> 3  mean   12.323396  0.51214854   11.2663736   13.380419
# two-phase: x on 60 plots, y on 25 of them
set.seed(1)
x1 <- c(x, rpois(35, 11))
svyrat(y, x, x1 = x1, N = 100)$est
#>     par         est         se         lo         hi
#> 1 ratio    1.090566         NA         NA         NA
#> 2 total 1226.886792 49.0015943 1125.75247 1328.02111
#> 3  mean   12.268868  0.4900159   11.25752   13.28021
op <- par(no.readonly = TRUE)
plot(r)

par(op)
```
