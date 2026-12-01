# Plots of the police operations and traffic results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for the
results of
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md),
[`erlcmp()`](https://rootcoder007.github.io/crimlab/reference/erlcmp.md),
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md),
[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md),
[`howprf()`](https://rootcoder007.github.io/crimlab/reference/howprf.md),
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md),
[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md),
[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md),
[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
and
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
drawn with the package's plotting layer (the same series, titles, axis
labels and reference lines as `plotsvg()` draws for the other
languages). Each returns, invisibly, the data it drew.

## Usage

``` r
# S3 method for class 'erlq'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'erlstf'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'erlcmp'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'rotcov'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'shmin'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'howprf'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'hwfc'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'fcroll'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'trfgr'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'crtrt'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'ebsafe'
plot(x, ..., main = NULL, pal = NULL)
```

## Arguments

- x:

  A result of one of the functions named above.

- ...:

  Passed to the plotting layer's frame
  ([`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)).
  For `plot.howprf()`, `cells = TRUE` or `FALSE` always shows or never
  shows the means in the cells; by default (`NA`) they are shown when
  they fit, and otherwise a line under the title gives the range the
  shading spans.

- main:

  `NULL` (the default title) or a title: one string.

- pal:

  `NULL` (the session palette) or a palette name of
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

The data drawn, invisibly.

## What each draws

- erlq:

  The probability of waiting (Erlang C) against the number of servers,
  one curve per distinct load among the periods (at most six), from
  \\\lfloor a \rfloor + 1\\ servers to \\\lceil a + 4\sqrt{a} \rceil +
  5\\.

- erlstf:

  The arrival rate and the capacity \\c_i\mu\\ of the staffing as steps
  over the periods; with `tv = TRUE` a second panel, the probability of
  delay over the cycle against the target (the two figure types of
  Green, Kolesar and Soares 2001).

- erlcmp:

  The probability of delay over the cycle under each rule against the
  target, and the largest probability of delay of each rule as bars.

- rotcov:

  The officers on duty by hour of the week (the mean over the weeks of
  the horizon) as steps, the requirement dashed.

- shmin:

  The cover and the demand by hour as steps.

- howprf:

  The mean events by hour of the week as a heat map, days down, hours
  across.

- hwfc:

  The series, the one-step fitted values, and the forecasts with their
  interval shaded.

- fcroll:

  The mean absolute error by horizon, one line per method.

- trfgr:

  The volumes by year of each station (at most six) with the fitted
  log-linear trend.

- crtrt:

  Each site's rate against its exposure, the critical rate of its
  population as a curve over the exposure, flagged sites filled.

- ebsafe:

  By site, the collisions expected after without treatment and those
  observed (with `after`), or the empirical Bayes estimate, the observed
  and the predicted counts.

## See also

`plotsvg()` for the same plots as SVG in every language.

## Examples

``` r
op <- par(no.readonly = TRUE)
plot(erlq(c(20, 40, 80), mu = 15, c = c(3, 5, 8)))

plot(shmin(c(3, 2, 2, 4, 6, 8, 8, 7, 6, 5, 5, 4), len = 4))

par(op)
```
