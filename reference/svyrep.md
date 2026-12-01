# Survey estimates and variances from replicate weights

Means, totals, proportions, ratios and quantiles from a survey whose
file carries replicate weights (bootstrap, mean bootstrap, balanced
repeated replication, Fay's method, jackknife) in place of strata and
first-stage units, by domain and with the differences and ratios between
domains; or from strata and first-stage units, by the stratified
jackknife. It does not make bootstrap or balanced replicates,
post-stratify, or test more than two domains at once.

## Usage

``` r
svyrep(
  y,
  w,
  rep = NULL,
  stat = c("mean", "total", "prop", "ratio", "quantile"),
  den = NULL,
  by = NULL,
  ref = NULL,
  type = c("boot", "brr", "fay", "jk1", "jkn", "other"),
  mean = 1,
  fay = 0,
  scale = NULL,
  rscales = NULL,
  strata = NULL,
  psu = NULL,
  id = NULL,
  key = NULL,
  ctr = c("est", "mean"),
  q = 0.5,
  ci = c("t", "logit"),
  df = NULL,
  level = 0.95,
  narm = FALSE,
  cvlo = 16.6,
  cvhi = 33.3,
  nmin = 10,
  dmin = 50
)
```

## Arguments

- y:

  The analysis variable: numbers, one per respondent (0 or 1 for
  `"prop"`).

- w:

  The sampling weights: finite numbers from 0.

- rep:

  `NULL` (the default: the jackknife built from `strata` and `psu`) or
  the replicate weights: a numeric matrix or data frame, one row per
  respondent and one column per replicate, holding whole weights (not
  factors of `w`).

- stat:

  `"mean"`, `"total"`, `"prop"`, `"ratio"` or `"quantile"` (default
  `"mean"`).

- den:

  For `"ratio"`, the denominator variable.

- by:

  `NULL` (the default: one domain, the whole sample) or the domain of
  each respondent: labels.

- ref:

  The reference domain of the comparisons: a label or a position; the
  first by default.

- type:

  How `rep` was made: `"boot"` (bootstrap or mean bootstrap), `"brr"`,
  `"fay"`, `"jk1"`, `"jkn"` or `"other"` (default `"boot"`).

- mean:

  For `"boot"`, the number of bootstrap samples averaged into each
  replicate weight: one number from 1 (default 1).

- fay:

  For `"fay"`, Fay's coefficient: one number from 0, below 1 (default
  0).

- scale:

  For `"other"`, the factor \\c\\: one positive number.

- rscales:

  For `"jkn"` and `"other"`, the factor \\s_r\\ of each replicate:
  numbers from 0, one per column of `rep`.

- strata, psu:

  Without `rep`: the stratum and the first-stage unit of each respondent
  (labels; `NULL` for one stratum, or each respondent a unit), from
  which the stratified jackknife is built.

- id:

  `NULL` (the default: the rows of `rep` are in the order of `y`) or the
  identifier of each respondent (labels, none missing or repeated), by
  which the rows of the data frame `rep` are matched.

- key:

  With `id`: the name of the identifier column of `rep`; its first
  column by default.

- ctr:

  The centre of the squares: `"est"`, the estimate, or `"mean"`, the
  mean of the replicate estimates (default `"est"`).

- q:

  For `"quantile"`, the share: one number strictly between 0 and 1
  (default 0.5).

- ci:

  The interval: `"t"`, or `"logit"` (for `"prop"` only). Default `"t"`.

- df:

  `NULL` (the default: the degrees of freedom of the design, as stated
  above) or the degrees of freedom: one number from 1.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

- narm:

  `TRUE` to drop the rows with a missing `y`, `den` or `by` (default
  `FALSE`).

- cvlo, cvhi, nmin, dmin:

  The thresholds of `qual`, as in
  [`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md):
  the coefficients of variation (percent) up to which an estimate is
  acceptable and marginal, and the fewest unweighted observations in `n`
  and in `d` (defaults 16.6, 33.3, 10 and 50).

## Value

An object of class `svyrep`, a list: `est`, one row per domain (`dom`,
`est`, `se`, `lo`, `hi`, `cv` the coefficient of variation in percent,
`n` and `d` the unweighted counts behind the numerator and the
denominator, `df`, `nrep` the replicates used, `qual` the grade of
[`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md));
`cmp`, each domain against the reference (`dom`, `diff`, `se`, `stat`,
`p`, and `ratio`, `rlo`, `rhi`; `NULL` without `by`); `des`, one row
(`type`, `nrep` the replicates given or built, `ctr`, `mean`, `fay`,
`scale` the factor \\c\\ at all replicates); `stat`; `level`; `nna`, the
rows dropped as missing; and `note`, text on the factor used (empty
unless `type = "boot"` with `mean = 1`).

## Setting and notation

A sample \\s\\ of \\n\\ respondents \\i\\ is drawn from a finite
population \\U\\ by a design that the file describes only through its
weights. \\y_i\\ (`y`) and \\x_i\\ (`den`) are fixed values; the sample
is random. \\w_i\\ (`w`) is the full-sample weight and \\w_i^{(r)}\\,
\\r = 1, \dots, R\\, the replicate weights (the columns of `rep`): whole
weights, each made by the agency by redoing the weighting on a resample
of the first-stage units. \\D\\ is a domain (a level of `by`; the whole
population without it), \\s_D = s \cap D\\. The estimands are the
population quantities \$\$T = \sum\_{i \in U \cap D} y_i, \quad \mu =
\frac{T}{N_D}, \quad R = \frac{\sum\_{U \cap D} y_i}{\sum\_{U \cap D}
x_i},\$\$ \\N_D\\ the size of the domain, and the quantile \\Q_q\\, the
smallest \\t\\ with \\F_D(t) \ge q\\, \\F_D\\ the distribution function
of \\y\\ in the domain; a proportion is the mean of a variable of 0 and
1.

## Estimator

With a weight vector \\v\\ (the full-sample weights, or one replicate),
\$\$\hat T(v) = \sum\_{i \in s_D} v_i y_i, \quad \hat\mu(v) =
\frac{\sum\_{s_D} v_i y_i}{\sum\_{s_D} v_i}, \quad \hat R(v) =
\frac{\sum\_{s_D} v_i y_i}{\sum\_{s_D} v_i x_i},\$\$ and \\\hat Q_q(v)\\
is the smallest \\y_i\\, \\i \in s_D\\ with \\v_i \> 0\\, such that
\\\hat F(y_i; v) \ge q\\, where \$\$\hat F(t; v) = \frac{\sum\_{i \in
s_D} v_i 1(y_i \le t)}{\sum\_{i \in s_D} v_i}\$\$ (the inverse of the
weighted distribution function, without interpolation; the comparison
with \\q\\ allows a relative \\10^{-12}\\ so that an exact tie does not
turn on rounding). The estimate is \\\hat\theta = \hat\theta(w)\\ and
the replicate estimates are \\\hat\theta_r = \hat\theta(w^{(r)})\\: the
same statistic, its denominator included, with each replicate. For a
domain the rows outside it are left out in every replicate, so its size
varies over the replicates, as it should; an adjustment for item
non-response made within each replicate weight is carried into the
variance in the same way.

Without `rep`, `strata` and `psu` (either, or both) give the stratified
delete-one jackknife: with \\n_h\\ first-stage units in stratum \\h\\,
replicate \\(h, j)\\ has the weights \\w_i^{(hj)} = 0\\ for \\i\\ in
unit \\j\\ of stratum \\h\\, \\w_i^{(hj)} = w_i\\ n_h / (n_h - 1)\\ for
\\i\\ in another unit of stratum \\h\\, and \\w_i^{(hj)} = w_i\\
otherwise, with the factor \\s\_{(hj)} = (n_h - 1) / n_h\\ (Wolter 2007,
ch. 4). A first-stage unit label is read within its stratum.

## Variance and intervals

With \\R\\ replicates, \$\$\widehat V(\hat\theta) = c \sum\_{r = 1}^{R}
s_r (\hat\theta_r - \bar\theta)^2,\$\$ \\\bar\theta = \hat\theta\\
(`ctr = "est"`) or the mean of the \\\hat\theta_r\\ (`ctr = "mean"`),
and by `type`:

|           |                       |                       |
|-----------|-----------------------|-----------------------|
| `type`    | \\c\\                 | \\s_r\\               |
| `"boot"`  | \\C / R\\             | 1                     |
| `"brr"`   | \\1 / R\\             | 1                     |
| `"fay"`   | \\1 / (R (1 - k)^2)\\ | 1                     |
| `"jk1"`   | \\(R - 1) / R\\       | 1                     |
| `"jkn"`   | 1                     | `rscales`             |
| `"other"` | `scale`               | `rscales` (1 without) |

\\C\\ is `mean`, the number of bootstrap samples averaged into each
replicate weight: 1 for an ordinary bootstrap (Rao and Wu 1988; Rao, Wu
and Yue 1992) and the number the survey's guide gives for a mean
bootstrap (Yeo, Mantel and Liu 1999), whose replicates vary \\C\\ times
less. \\k\\ is `fay`, Fay's coefficient (Judkins 1990); a mean bootstrap
of \\C\\ samples has the factor of Fay's method at \\k = 1 - 1 /
\sqrt{C}\\. A mean bootstrap read as an ordinary one (`mean` left at 1)
gives a standard error too small by \\\sqrt{C}\\: `des` reports the
factors used, and `note` says so whenever `type = "boot"` ran with
`mean = 1`. For the jackknife built here from strata and units,
\$\$\widehat V = \sum_h \frac{n_h - 1}{n_h} \sum\_{j = 1}^{n_h}
(\hat\theta\_{(hj)} - \hat\theta)^2,\$\$ which for a total is the
linearisation variance of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
exactly.

A replicate in which a domain has no weight (or a ratio no denominator)
has no \\\hat\theta_r\\: it is left out of the sum, and \\R\\ in \\c\\
is then the number \\R'\\ of replicates used for that domain (`nrep`).

The interval is \\\hat\theta \pm t\_{1 - \alpha / 2, d} \sqrt{\widehat
V}\\, \\1 - \alpha\\ the `level` and \\t\_{p, d}\\ Student's quantile on
\\d\\ = `df` degrees of freedom: by default \\R' - 1\\, or first-stage
units less strata for the jackknife built here. A set of jackknife or
balanced replicates carries fewer degrees of freedom than \\R - 1\\ when
strata are collapsed into it: give `df` from the survey's guide. For a
proportion `ci = "logit"` gives
\$\$\operatorname{expit}\\\Big(\operatorname{logit} \hat p \pm t\_{1 -
\alpha / 2, d} \frac{\sqrt{\widehat V}}{\hat p (1 - \hat p)}\Big),\$\$
the `"logit"` interval of
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md),
which stays inside 0 to 1 (`NA` at an estimate of 0 or 1 with a positive
standard error). `cv` is \\100 \sqrt{\widehat V} / \|\hat\theta\|\\
(`NA` at an estimate of 0).

## Comparisons of domains

For a domain \\g\\ and the reference \\a\\, \\\hat\delta =
\hat\theta_g - \hat\theta_a\\ and \\\hat\rho = \hat\theta_g /
\hat\theta_a\\ have the variance above with \\\hat\theta\_{gr} -
\hat\theta\_{ar}\\ and \\\hat\theta\_{gr} / \hat\theta\_{ar}\\ as their
replicate values (over the replicates in which both exist), so the
covariance of the two domains counts. `stat` is \\\hat\delta /
\mathrm{se}(\hat\delta)\\ and `p` its two-sided probability under
Student's \\t\\ on \\d\\, for the null hypothesis \\\theta_g =
\theta_a\\: an approximation. The interval of the ratio is made on the
log scale, \\\exp(\log \hat\rho \pm t\_{1 - \alpha / 2, d}\\
\mathrm{se}(\hat\rho) / \hat\rho)\\ (`NA` unless \\\hat\rho \> 0\\).

## Release grade

`qual` is the grade of
[`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md)
at the thresholds `cvlo`, `cvhi`, `nmin` and `dmin`, from `cv` and the
unweighted counts `n` and `d`: for a proportion the respondents with the
characteristic and those in the domain; for a ratio those with a
numerator and with a denominator other than 0; for a mean, a total or a
quantile the respondents of the domain (`d` is `NA` and `dmin` is not
applied). `"unacceptable"`: \\n \<\\ `nmin`, \\d \<\\ `dmin`, or `cv`
above `cvhi`; `"marginal"`: `cv` above `cvlo`; `"acceptable"` otherwise.
Agencies' release rules are set on these counts (a denominator under 30,
say: `dmin = 30`).

## Algorithm and memory

Closed form. The replicate estimates of every domain come from two
matrix products of `rep` with the \\n \times G\\ matrices of \\y_i 1(i
\in D_g)\\ and \\x_i 1(i \in D_g)\\ (\\G\\ domains): \\O(n R G)\\
operations, without a copy of `rep` per domain or per replicate. `rep`
is held once as a matrix of doubles, 8 bytes per respondent and
replicate (290 MB for 36,180 respondents and 1,000 replicates); a data
frame, or a table matched by `id`, is copied into that matrix once.
`"quantile"` sorts each domain once per replicate, \\O(R\\ n \log n)\\.
The jackknife built here holds one column per first-stage unit.

The replicate weights may sit in their own table: with `id`, the
identifier of each respondent, `rep` is a data frame holding a column of
identifiers (`key`; its first column by default) and is put in the order
of `id`; its other rows are not used.

## Assumptions

The variance is that of the design only if `rep` was made for it and
`type`, `mean`, `fay` and the scales are those of the file's guide:
nothing in the data can check them. Replication variances are consistent
for smooth functions of totals (means, ratios). A quantile is not
smooth: the delete-one jackknife (`"jk1"`, `"jkn"`) is not consistent
for it; it is computed as asked, and should not be relied on. The \\t\\
interval treats \\\hat\theta\\ as normal and \\d\\ \widehat V / V\\ as
chi-square on \\d\\, an approximation. The estimates describe the
population the weights represent, not any respondent.

## Edge cases

Replicate weights may be negative (some bootstraps make them), except
with `"quantile"`; `w` need not be their mean; rows of weight 0 count in
`n` and `d` and change nothing else. Domains are sorted by their labels
as text, byte by byte; a factor is read by its labels. Missing values:
`w`, `rep`, `strata` and `psu` must be complete; with `narm = TRUE` the
rows with a missing `y`, `den` or `by` are dropped (in every replicate,
as a domain is) and counted in `nna`; otherwise they are refused. Codes
that stand for no answer (-8, 98, 99, say) are numbers here: set them to
`NA` first.

Errors: `y` not numeric, or with no complete row; `w` not finite numbers
from 0, or of another length; `rep` not a numeric matrix or data frame
with one row per value and two columns at least, or with a replicate
that is 0 throughout; neither `rep` nor `strata` or `psu`; a stratum
with one first-stage unit; `stat = "prop"` with `y` other than 0 and 1;
`"ratio"` without `den`, or `den` with another `stat`; `"jkn"` without
`rscales`, `"other"` without `scale`, or either with another `type`;
`rscales` not one number from 0 per replicate; `mean` below 1; `fay`
outside 0 to 1; `q` outside 0 to 1; negative weights with `"quantile"`;
a domain with no weight; `ref` not a domain; `df` below 1; `level`
outside 0 to 1; `id` missing, repeated or without a row in `rep`,
identifiers of `rep` missing or repeated, `key` not a column of `rep` or
given without `id`; the thresholds as
[`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md)
refuses them.

## Relation to other software

The 'survey' package's
`svrepdesign(repweights =, weights =, combined.weights = TRUE)` gives
the same standard errors with: `mse = TRUE` for `ctr = "est"` and
`mse = FALSE` for `ctr = "mean"`; `type = "BRR"` for `"brr"`; `"Fay"`
with `rho` = `fay`; `"JK1"` with `scale = (R - 1) / R`; `"JKn"` with
`scale = 1` and `rscales`; `type = "bootstrap"` with `scale = C / R` for
`"boot"` (its own default for a bootstrap is the centred sum over \\R -
1\\: here `type = "other"`, `scale = 1 / (R - 1)`, `ctr = "mean"`); its
`as.svrepdesign(type = "JKn")` is the jackknife built here. `"quantile"`
is its `svyquantile(interval.type = "quantile")` with the default
`qrule`.

## References

Rao, J. N. K. and Wu, C. F. J. (1988). Resampling inference with complex
survey data. *Journal of the American Statistical Association*, 83(401),
231-241.
[doi:10.1080/01621459.1988.10478591](https://doi.org/10.1080/01621459.1988.10478591)

Rao, J. N. K., Wu, C. F. J. and Yue, K. (1992). Some recent work on
resampling methods for complex surveys. *Survey Methodology*, 18(2),
209-217.

Yeo, D., Mantel, H. and Liu, T.-P. (1999). Bootstrap variance estimation
for the National Population Health Survey. *Proceedings of the Survey
Research Methods Section*, American Statistical Association, 778-783.

Judkins, D. R. (1990). Fay's method for variance estimation. *Journal of
Official Statistics*, 6(3), 223-239.

Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
Springer.
[doi:10.1007/978-0-387-35099-8](https://doi.org/10.1007/978-0-387-35099-8)

## See also

[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
for strata and first-stage units by linearisation,
[`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md)
and
[`svystd()`](https://rootcoder007.github.io/crimlab/reference/svystd.md),
which take the same replicate weights,
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
and
[`svyqual()`](https://rootcoder007.github.io/crimlab/reference/svyqual.md).

## Examples

``` r
set.seed(1)
n <- 200
d <- data.frame(id = 1:n, use = rbinom(n, 1, 0.3), w = runif(n, 50, 150),
                sex = rep(c("f", "m"), n / 2))
# 40 bootstrap replicates: rescaled resampling of the respondents
bw <- vapply(1:40, function(r) {
  d$w * tabulate(sample(n, n - 1, TRUE), n) * n / (n - 1)
}, numeric(n))
svyrep(d$use, d$w, bw, stat = "prop", ci = "logit")
#> svyrep: prop, 40 replicates (boot, mean = 1)
#>  dom       est         se        lo        hi       cv  n   d df nrep
#>  all 0.3067476 0.03557094 0.2398125 0.3829538 11.59616 62 200 39   40
#>        qual
#>  acceptable
#> note: `mean = 1`: the replicates were read as an ordinary bootstrap; mean bootstrap weights, each the mean of C samples, need `mean = C`, or the standard errors are too small by sqrt(C)
# the rates of two domains, their difference and their ratio
svyrep(d$use, d$w, bw, stat = "prop", by = d$sex)$cmp
#>   dom        diff         se       stat         p    ratio       rlo      rhi
#> 1   m -0.05043959 0.06630564 -0.7607134 0.4514033 0.847972 0.5498448 1.307745
# mean bootstrap weights (each the mean of 12 samples) need mean = 12;
# here in a table of their own, matched by an identifier
mb <- data.frame(id = rev(d$id), (bw[n:1, ] - d$w[n:1]) / sqrt(12) +
                   d$w[n:1])
svyrep(d$use, d$w, mb, stat = "prop", mean = 12, id = d$id)$est
#>   dom       est         se        lo        hi       cv  n   d df nrep
#> 1 all 0.3067476 0.03523944 0.2354691 0.3780261 11.48809 62 200 39   40
#>         qual
#> 1 acceptable
# an agency's release rule: at least 30 in the denominator
svyrep(d$use, d$w, bw, stat = "prop", by = d$sex, dmin = 30)$est
#>   dom       est         se        lo        hi       cv  n   d df nrep
#> 1   f 0.3317783 0.05107505 0.2284693 0.4350874 15.39433 34 100 39   40
#> 2   m 0.2813387 0.04599505 0.1883050 0.3743725 16.34864 28 100 39   40
#>         qual
#> 1 acceptable
#> 2 acceptable
# no replicates: the jackknife from strata and first-stage units
st <- rep(1:4, each = 50)
ps <- rep(1:20, each = 10)
svyrep(d$use, d$w, strata = st, psu = ps)$est
#>   dom       est         se        lo        hi       cv   n  d df nrep
#> 1 all 0.3067476 0.03295474 0.2368867 0.3766086 10.74328 200 NA 16   20
#>         qual
#> 1 acceptable
try(svyrep(d$use, d$w))
#> Error : svyrep: give `rep`, the replicate weights, or `strata` or `psu`, from which the jackknife is built.
```
