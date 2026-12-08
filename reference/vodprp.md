# Veil of darkness from stop records

Prepares stop records for the veil-of-darkness test of Grogger and
Ridgeway (2006) and runs it: computes sunrise, sunset and civil twilight
for the date and place of each stop, finds the inter-twilight window
(the clock times that are light on some dates and dark on others),
classes each stop in it as daylight or dark, leaving out the ambiguous
twilight, and compares the groups' shares of stops in daylight and in
darkness: the raw odds ratio, which is what
[`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md)
gives for the counts, and the ratio adjusted for clock time by a
logistic regression with a natural cubic spline. It does not guess time
zones or daylight saving: `tz` states them.

## Usage

``` r
vodprp(
  date,
  time,
  grp,
  lat,
  lon,
  tz = 0,
  ref = NULL,
  win = c("evening", "morning"),
  zen = 96,
  drop = TRUE,
  k = 5,
  dow = FALSE,
  by = NULL,
  x = NULL,
  clus = NULL,
  level = 0.95
)
```

## Arguments

- date:

  The date of each stop: a `Date`, or text that
  [`as.Date()`](https://rdrr.io/r/base/as.Date.html) reads
  (`"2018-06-21"`).

- time:

  The local clock time of each stop: hours from 0 to below 24, or text
  as `"HH:MM"` or `"HH:MM:SS"`.

- grp:

  The group of each driver: labels.

- lat, lon:

  The latitude (north positive, -90 to 90) and longitude (east positive,
  -180 to 180) in degrees: one place, or one per stop.

- tz:

  The time zone of the clock times: the offset from UTC in hours (-6 for
  Central Standard Time, -5 during daylight saving), one or one per
  stop; or, in R, one Olson name such as `"America/Chicago"`, from which
  the offset of each stop is taken with its daylight saving (the command
  line and Python take offsets only). Default 0.

- ref:

  `NULL` (the first group in sorted order) or the label of the reference
  group.

- win:

  `"evening"` (the default) or `"morning"`.

- zen:

  The zenith distance of the sun that ends twilight, in degrees: above
  90.833 and at most 108; 96 is civil twilight (default 96).

- drop:

  `TRUE` (the default) leaves out the stops in twilight; `FALSE` counts
  them as daylight.

- k:

  The knots of the spline in clock time: 3 to 7 (default 5).

- dow:

  `TRUE` adds the day of the week to the regression (default `FALSE`).

- by:

  `NULL` (default; no strata), or a stratum of each stop (a precinct):
  labels.

- x:

  `NULL` (default; none), or further covariates: a numeric vector,
  matrix or data frame with a row per stop and no missing value.

- clus:

  `NULL` (the model's standard errors), or the cluster of each stop for
  cluster-robust ones: labels.

- level:

  The confidence level of the intervals. Default `0.95`.

## Value

A list of class `vodprp`: `win`, a named vector (`lo` and `hi`, the
window in clock hours; `n` the stops; `kept` those classed; `light`,
`dark`; `twil`, in twilight; `outside` the window; `miss`; `nodusk`, the
stops on a date without the twilight event; `midn`); `tab`, a data frame
of `day` and `night` counts with the groups as row names, the input
[`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md)
takes; `or`, a data frame with a row per group (`group`, `ref`, `raw`,
`rlo`, `rhi`, `adj`, `lo`, `hi`, `b`, `se`, `p` and `n`, the stops in
the fit); `stops`, a data frame with a row per stop (`rise`, `set`,
`dawn`, `dusk` in local clock hours and `light`: `"day"`, `"night"`,
`"twilight"`, `"outside"` or `NA`); `knots`; `level`. Without a stop in
daylight or darkness in the window `tab`, `or` and `knots` are `NULL`:
the solar times of `stops` are still given.

## Details

**Notation.** Stops \\i\\ with date, clock time, group \\g\\ and place
(latitude, longitude); \\D_g\\, \\N_g\\ the stops of group \\g\\ in
daylight and darkness within the window; the other symbols as above.

## Solar times

For a date with Julian day \\J\\ at 0 h UTC and an instant \\m\\ minutes
after it, \\T = (J + m / 1440 - 2451545) / 36525\\ Julian centuries from
J2000.0, the position of the sun is that of the NOAA solar calculator,
after Meeus (1998, chapters 25 and 28), angles in degrees:
\$\$\begin{aligned} L_0 &= 280.46646 + T (36000.76983 + 0.0003032 T)
\pmod{360},\\ M &= 357.52911 + T (35999.05029 - 0.0001537 T),\\ e &=
0.016708634 - T (0.000042037 + 0.0000001267 T),\\ C &= (1.914602 - T
(0.004817 + 0.000014 T)) \sin M \\ &\qquad + (0.019993 - 0.000101 T)
\sin 2M + 0.000289 \sin 3M,\\ \Omega &= 125.04 - 1934.136 T,\\ \lambda
&= L_0 + C - 0.00569 - 0.00478 \sin \Omega,\\ \varepsilon &= 23 + \\26 +
(21.448 - T (46.815 + T (0.00059 - 0.001813 T))) / 60\\ / 60 \\
&\qquad + 0.00256 \cos \Omega,\\ \delta &= \arcsin(\sin \varepsilon \sin
\lambda),\\ y &= \tan^2(\varepsilon / 2),\\ E &= 4\\ \frac{180}{\pi} \\y
\sin 2L_0 - 2 e \sin M + 4 e y \sin M \cos 2L_0 \\ &\qquad - \tfrac12
y^2 \sin 4L_0 - \tfrac54 e^2 \sin 2M\\, \end{aligned}\$\$ \\\delta\\ the
declination and \\E\\ the equation of time in minutes. At latitude
\\\varphi\\ and longitude \\\ell\\ (east positive) the sun is at zenith
distance \\z\\ at the hour angle \$\$H = \arccos\Big(\frac{\cos
z}{\cos\varphi \cos\delta} - \tan\varphi \tan\delta\Big),\$\$ and the
morning and evening events are at \\m = 720 - 4 (\ell \pm H) - E\\
minutes UTC (\\+\\ in the morning). Sunrise and sunset use \\z =
90.833\\ degrees (the upper limb on the horizon with 34 minutes of arc
of refraction), the start and end of twilight \\z\\ = `zen` (96 for
civil twilight, the sun 6 degrees below the horizon). Each event is
computed three times, from \\T\\ at solar noon and then at the event
found, and the local clock time is \\m / 60 +\\ `tz`. The times are
within a minute of published tables for latitudes up to about 72 degrees
and dates from 1800 to 2100 (the accuracy NOAA states for these
equations); observed times vary with the atmosphere by more than that.
When the argument of the arc cosine is below \\-1\\ the sun stays above
that altitude all day, and above 1 below it: the event does not exist
and is `NA`.

## Window and classification

For `win = "evening"`, with \\d_i\\ the end of twilight (dusk) and
\\s_i\\ the sunset on the date and at the place of stop \\i\\, in local
clock hours, and \\c_i\\ the clock time of the stop, the window is
\\\[\min_i d_i, \max_i d_i\]\\ over the stops with a date (Grogger and
Ridgeway 2006, section 4: the inter-twilight period), cut at 24. A stop
in the window is dark when \\c_i \ge d_i\\, in daylight when \\c_i \le
s_i\\, and in twilight between the two: left out with `drop = TRUE`,
counted as daylight otherwise. For `"morning"` the window is that of the
dawns, and a stop is dark when \\c_i\\ is at or before dawn and in
daylight at or after sunrise. On a date when the sun does not go as low
as `zen` (high latitudes in summer) there is no dusk: the date sets no
bound of the window and none of its stops is dark, those after sunset
being twilight; when the sun stays below `zen` every stop of the date is
dark, and when it does not set every stop is in daylight. The clock
times of a shift to or from daylight saving time widen the window by an
hour, which is the variation Ridgeway (2009) studies on its own; that
separate comparison of the weeks around the shift is not made here.

## Test

With \\D_g\\ and \\N_g\\ the stops of group \\g\\ in daylight and in
darkness within the window and \\r\\ the reference group,
\$\$\mathrm{raw}\_g = \frac{D_g / D_r}{N_g / N_r}, \qquad se(\log
\mathrm{raw}\_g) = \sqrt{\frac{1}{D_g} + \frac{1}{D_r} + \frac{1}{N_g} +
\frac{1}{N_r}},\$\$ with Woolf's (1955) interval \\\mathrm{raw}\_g
\exp(\pm z\\ se)\\ (`NA` with an empty cell); `raw` is the `ratio` of
`vodtst(tab)`. The adjusted test is, for each group \\g\\ other than
\\r\\, the logistic regression on the stops of \\g\\ and \\r\\ in the
window, \$\$\mathrm{logit}\\ P(G_i = g \mid G_i \in \\g, r\\) = \alpha +
\beta\\ \mathrm{dark}\_i + \sum\_{j=1}^{k-1} \theta_j B_j(c_i) + x_i'
\gamma,\$\$ \\B_1(c) = c\\ and \\B_2, \dots, B\_{k-1}\\ the restricted
cubic spline terms of
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
(Harrell 2015, section 2.4.5) with `k` knots \\t_1 \< \dots \< t_k\\ at
the quantiles 0.1, 0.5, 0.9 (\\k = 3\\), 0.05, 0.35, 0.65, 0.95 (4),
0.05, 0.275, 0.5, 0.725, 0.95 (5), 0.05, 0.23, 0.41, 0.59, 0.77, 0.95
(6) or 0.025, 0.1833, 0.3417, 0.5, 0.6583, 0.8167, 0.975 (7) (type 7 of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)) of the
clock times of all stops kept, \$\$B\_{j+1}(c) = \frac{(c - t_j)\_+^3 -
(c - t\_{k-1})\_+^3 \frac{t_k - t_j}{t_k - t\_{k-1}} + (c - t_k)\_+^3
\frac{t\_{k-1} - t_j}{t_k - t\_{k-1}}}{(t_k - t_1)^2}, \quad j = 1,
\dots, k - 2,\$\$ \\u\_+ = \max(u, 0)\\: a basis of the natural cubic
splines with these knots (cubic between them, linear beyond the outer
two), the same space as
`splines::ns(c, knots = t[2:(k - 1)], Boundary.knots = t[c(1, k)])`, so
that \\\hat\beta\\ equals that of
[`glm()`](https://rdrr.io/r/stats/glm.html) with that term. When the
knots are not distinct (few distinct clock times) no adjusted ratio is
given, with a warning. \\x_i\\ holds the optional terms: indicators of
the day of the week (`dow`), of the strata `by` and the columns of `x`,
each less its first level. Under the assumption below \\\beta\\ is the
log of the factor by which darkness changes the odds that a stopped
driver is of group \\g\\; `b` and `se` report it, and `adj` \\=
\exp(-\hat\beta)\\ is the daylight-over-darkness odds ratio on the scale
of `raw` and of
[`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md),
above 1 when the group is stopped more when it can be seen, with the
interval \\\exp(-\hat\beta \pm z\\ se)\\ and the two-sided Wald p-value
from \\z = \hat\beta / se\\ against the standard normal (asymptotic).
Pierson et al. (2020) report \\\hat\beta\\ itself.

The fit is maximum likelihood by iteratively reweighted least squares (a
QR decomposition at each step) from coefficients of 0, until the
deviance changes by less than \\10^{-10}\\ relative to itself plus 0.1,
at most 50 iterations; a fit that does not converge or ends with fitted
odds beyond \\e^{15}\\ (separation, as when a group is seen only in
darkness) gives `NA` for the group and a warning. The variance is the
inverse information \\(X'WX)^{-1}\\, \\W = \mathrm{diag}(p_i (1 -
p_i))\\, or with `clus` the cluster-robust \$\$\frac{Q}{Q - 1}
(X'WX)^{-1} \Big(\sum\_{q=1}^Q u_q u_q'\Big) (X'WX)^{-1}, \qquad u_q =
\sum\_{i \in q} x_i (y_i - p_i),\$\$ over the \\Q\\ clusters (dates or
officers, say; Liang and Zeger 1986), `sandwich::vcovCL(type = "HC0")`.

## Assumptions

The ratio measures the effect of visibility only if, at a given clock
time, the mix of drivers at risk of being stopped is the same in
daylight as in darkness, and darkness changes whether the driver's group
can be seen and nothing else that bears on stops: the spline in clock
time, the day of the week and the strata are there to make that more
credible, across seasons it remains an assumption, and street lighting
or groups told apart by their cars weaken the contrast. A ratio above 1
is a screen of a pattern of stops, not a finding about any officer or
stop.

## Edge cases

A stop with a missing date, time or group is left out and counted in
`miss`; `midn` is the share of the times given that are exactly 0:00, a
frequent placeholder. A wrong `tz` moves every stop across the boundary,
so check the window printed against a local table. The groups are in
sorted order and the reference is the first unless `ref` names another.
An evening event after local midnight is taken at 24:00 (a morning one
before midnight at 0:00).

## References

Grogger, J. and Ridgeway, G. (2006). Testing for racial profiling in
traffic stops from behind a veil of darkness. *Journal of the American
Statistical Association*, 101(475), 878-887.
[doi:10.1198/016214506000000168](https://doi.org/10.1198/016214506000000168)

Ridgeway, G. (2009). *Cincinnati Police Department Traffic Stops:
Applying RAND's Framework to Analyze Racial Disparities*. RAND
Corporation, Santa Monica, CA.
[doi:10.7249/mg914](https://doi.org/10.7249/mg914)

Pierson, E., Simoiu, C., Overgoor, J., Corbett-Davies, S., Jenson, D.,
Shoemaker, A., Ramachandran, V., Barghouty, P., Phillips, C., Shroff, R.
and Goel, S. (2020). A large-scale analysis of racial disparities in
police stops across the United States. *Nature Human Behaviour*, 4(7),
736-745.
[doi:10.1038/s41562-020-0858-1](https://doi.org/10.1038/s41562-020-0858-1)

Meeus, J. (1998). *Astronomical Algorithms*, 2nd ed. Willmann-Bell,
Richmond, VA.

Woolf, B. (1955). On estimating the relation between blood group and
disease. *Annals of Human Genetics*, 19(4), 251-253.
[doi:10.1111/j.1469-1809.1955.tb01348.x](https://doi.org/10.1111/j.1469-1809.1955.tb01348.x)

Harrell, F. E. (2015). *Regression Modeling Strategies*, 2nd ed.
Springer, New York.
[doi:10.1007/978-3-319-19425-7](https://doi.org/10.1007/978-3-319-19425-7)

Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13-22.
[doi:10.1093/biomet/73.1.13](https://doi.org/10.1093/biomet/73.1.13)

## See also

[`vodtst()`](https://rootcoder007.github.io/crimlab/reference/vodtst.md)
for the test on counts,
[`thrtst()`](https://rootcoder007.github.io/crimlab/reference/thrtst.md)
and
[`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md)
for tests on searches,
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
for the spline.

## Examples

``` r
# stops in Nashville over a year, between 4 and 10 pm
set.seed(1)
n <- 3000
d <- as.Date("2018-01-01") + sample(0:364, n, TRUE)
h <- runif(n, 16, 22)
g <- sample(c("white", "black"), n, TRUE, c(0.6, 0.4))
cdt <- d >= as.Date("2018-03-11") & d < as.Date("2018-11-04")
v <- vodprp(d, h, g, lat = 36.1627, lon = -86.7816,
            tz = ifelse(cdt, -5, -6), ref = "white")
v
#> vodprp: window 17:01 to 20:39 local time; 1614 of 3000 stops kept (777 daylight, 837 dark), 203 in twilight, 1183 outside, 0 missing
#> daylight over darkness odds ratio against the reference (adj: by clock time):
#>  group   ref    raw   rlo   rhi    adj     lo    hi      p
#>  black FALSE 0.9272 0.759 1.133 0.9207 0.7252 1.169 0.4978
#>  white  TRUE 1.0000    NA    NA     NA     NA    NA     NA
vodtst(v$tab, ref = "white")
#>   group   ref     shday   shnight     ratio sign
#> 1 black FALSE 0.3822394 0.4002389 0.9272015   -1
#> 2 white  TRUE 0.6177606 0.5997611 1.0000000    1
# sunrise and sunset alone: the solar times of a date
vodprp("2018-06-21", 12, "a", 36.1627, -86.7816, tz = -5)$stops
#>       rise     set     dawn     dusk   light
#> 1 5.504383 20.1279 4.998089 20.63418 outside
```
