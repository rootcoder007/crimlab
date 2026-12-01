# Design-based estimates from a complex survey

Means, totals, proportions, ratios and variances from a stratified,
clustered, weighted sample (a victimisation survey, say), with standard
errors by linearisation that respect the design, by domain and with the
differences between domains; and a description of the design.

## Usage

``` r
svymx(
  y,
  w = NULL,
  strata = NULL,
  psu = NULL,
  fpc = NULL,
  stat = "mean",
  den = NULL,
  by = NULL,
  ref = NULL,
  level = 0.95,
  lonely = c("fail", "certainty", "adjust")
)
```

## Arguments

- y:

  The analysis variable: finite numbers, one per respondent (0 or 1 for
  `"prop"`).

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

- stat:

  `"mean"`, `"total"`, `"prop"`, `"ratio"` or `"var"` (default
  `"mean"`).

- den:

  For `"ratio"`, the denominator variable.

- by:

  `NULL` (the default: one domain, the whole sample) or the domain of
  each respondent: labels.

- ref:

  The reference domain of the comparisons: a label or a position; the
  first by default.

- level:

  The confidence level of the intervals. Default `0.95`.

- lonely:

  What a stratum with one first-stage unit does to the variance:
  `"fail"` (refused), `"certainty"` or `"adjust"` (default `"fail"`).

## Value

An object of class `svymx`, a list: `est`, one row per domain (`dom`,
`est`, `se`, `lo`, `hi`, `cv` the coefficient of variation in percent,
`n` the respondents, `df`); `cmp`, each domain against the reference
(`dom`, `diff`, `se`, `stat`, `p`; `NULL` without `by`); `des`, one row
(`n`, `strata`, `psu`, `sumw`, `df`, `effn`, `deffw`); `stat`; and
`level`.

## Details

Each estimate \\\hat\theta\\ is a smooth function of weighted totals
over the respondents \\i\\ of a domain \\D\\, with \\w_i\\ the weight (1
without `w`), \\y_i\\ the analysis variable and \\x_i\\ the denominator
`den`: \$\$\hat T = \sum\_{i \in D} w_i y_i, \qquad \hat\mu =
\frac{\sum\_{i \in D} w_i y_i}{\sum\_{i \in D} w_i}, \qquad \hat R =
\frac{\sum\_{i \in D} w_i y_i}{\sum\_{i \in D} w_i x_i}\$\$ for
`"total"`, `"mean"` (and `"prop"`, the mean of a 0-1 variable) and
`"ratio"`. Its variance is that of the total of its influence values
\\u_i\\, 0 outside the domain and, inside it, \$\$u_i = w_i y_i, \qquad
u_i = \frac{w_i (y_i - \hat\mu)}{\sum_D w_i}, \qquad u_i = \frac{w_i
(y_i - \hat R x_i)}{\sum_D w_i x_i}\$\$ for a total, a mean and a ratio.
With \\U\_{hj}\\ the sum of the \\u_i\\ of first-stage unit \\j\\ of
stratum \\h\\, \\\bar U_h\\ their mean over the \\n_h\\ first-stage
units sampled in the stratum, and \\f_h = n_h / N_h\\ (\\N_h\\ from
`fpc`; 0 without it, first-stage units drawn with replacement),
\$\$\widehat{V}(\hat\theta) = \sum_h (1 - f_h) \frac{n_h}{n_h - 1}
\sum\_{j = 1}^{n_h} (U\_{hj} - \bar U_h)^2.\$\$ A stratum with one
first-stage unit (\\n_h = 1\\) has no estimate of its variance:
`lonely = "fail"` (the default) refuses it; `"certainty"` gives it none,
the unit taken as sampled with certainty; `"adjust"` gives it \\(1 -
f_h) (U\_{h1} - \bar U)^2\\, \\\bar U\\ the mean of the totals of all
the first-stage units, which is conservative. These are the
`survey.lonely.psu` options `"fail"`, `"certainty"` and `"adjust"` of
the 'survey' package, whose results they reproduce; `"average"` is not
offered. The degrees of freedom stay first-stage units less strata. They
are the same for
[`rscchi()`](https://rootcoder007.github.io/crimlab/reference/rscchi.md).
These are the estimators of the 'survey' package (Lumley 2004; Wolter
2007, ch. 6) with its default treatment of domains: every first-stage
unit stays in the variance, so the domain's own size is random, as it
is. `"var"` is the population variance \$\$\hat\sigma^2 = \frac{\sum_D
w_i z_i}{\sum_D w_i}, \qquad z_i = (y_i - \hat\mu)^2 \frac{k}{k -
1},\$\$ with \\k\\ the number of respondents in the domain, as
`survey::svyvar()` gives it; its influence values are those of a mean of
\\z_i\\. The interval is \\\hat\theta \pm t\_{1 - \alpha / 2, d}
\sqrt{\widehat V}\\ with \\1 - \alpha\\ the `level` and \\d\\ the
design's degrees of freedom, first-stage units less strata; `cv` is
\\100 \sqrt{\widehat V} / \|\hat\theta\|\\. A comparison of domain \\g\\
with the reference \\r\\ takes the influence values \\u\_{gi} -
u\_{ri}\\ for the variance of \\\hat\theta_g - \hat\theta_r\\ (the two
domains share first-stage units, so the covariance counts), and `stat`
is the difference over its standard error, with a two-sided \\p\\ from
Student's \\t\\ on \\d\\. A first-stage unit label is read within its
stratum.

Without `w`, `strata` and `psu` the sample is simple random: the
variance of a mean is \\s^2 / n\\ with \\s^2\\ on \\n - 1\\ (Bessel's
correction, for a sample from a large population); with `fpc` the
population size \\N\\, \\(1 - n / N) s^2 / n\\ (a sample without
replacement from a finite population), 0 when \\n = N\\ (a census
describes its population exactly).

`des` describes the design: units, strata, first-stage units, the sum of
the weights (the estimated population), the degrees of freedom, and
Kish's (1965) effective sample size and design effect of the weights,
over all \\n\\ respondents: \$\$n\_{\mathrm{eff}} = \frac{(\sum_i
w_i)^2}{\sum_i w_i^2}, \qquad \mathrm{deff}\_w = \frac{n \sum_i
w_i^2}{(\sum_i w_i)^2}.\$\$ `deffw` is the loss from unequal weights
alone; the full design effect of an estimate also depends on the
clustering and the variable.

The estimates describe the population the design represents, not any
respondent. A large `cv` marks an unstable estimate; small domains and
few first-stage units (small \\d\\) widen the interval.

Errors: `y` with fewer than two values or not finite; `stat = "prop"`
with `y` other than 0 and 1; `stat = "ratio"` without `den`, or `den`
with another `stat`; `w` not positive; a stratum with one first-stage
unit under `lonely = "fail"`; `fpc` not constant within a stratum, or
below the first-stage units sampled in it; `den` summing to 0 in a
domain; `"var"` in a domain of one respondent; `level` outside 0 to 1.

A `clpre` list from
[`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
may be given as `y`: its elements fill the arguments.

**Notation.** Respondents \\i\\, strata \\h\\, first-stage units \\(h,
j)\\, weights \\w_i\\, domains \\D\\; the other symbols as above.

**Algorithm.** Closed form: the estimate, the influence values, their
first-stage unit totals and the stratified variance in one pass per
domain; no iteration.

**Assumptions.** First-stage units sampled independently within strata
(with replacement, or without with `fpc`); the linearisation is a
first-order (large-sample) approximation, and the t reference with
first-stage units less strata degrees of freedom is a convention, poor
with few first-stage units.

## References

Lumley, T. (2004). Analysis of complex survey samples. *Journal of
Statistical Software*, 9(8), 1-19.
[doi:10.18637/jss.v009.i08](https://doi.org/10.18637/jss.v009.i08)

Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
Springer.
[doi:10.1007/978-0-387-35099-8](https://doi.org/10.1007/978-0-387-35099-8)

Kish, L. (1965). *Survey Sampling*. Wiley, New York. ISBN
978-0-471-48900-9.

## See also

[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
for the interval of a proportion from a survey,
[`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
to collect the design arguments once.

## Examples

``` r
set.seed(1)
d <- data.frame(region = rep(c("north", "south"), each = 60),
                block = rep(1:12, each = 10),
                victim = rbinom(120, 1, rep(c(0.2, 0.35), each = 60)),
                w = runif(120, 50, 150))
svymx(d$victim, d$w, d$region, d$block, stat = "prop")
#> svymx: prop, 120 respondents, 2 strata, 12 first-stage units
#>  dom       est         se        lo        hi      cv   n df
#>  all 0.2518814 0.02405017 0.1982943 0.3054685 9.54821 120 10
svymx(d$victim, d$w, d$region, d$block, stat = "prop", by = d$region)$cmp
#>     dom      diff         se     stat            p
#> 1 south 0.2234697 0.04419731 5.056184 0.0004947409
```
