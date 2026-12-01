# Before-after evaluation with a comparison group

The safety effectiveness of a treatment (a camera, a campaign, a
redesign) from before and after collisions at treated sites, with the
change at untreated comparison sites standing for what would have
happened without it: the comparison-group method of the Highway Safety
Manual (section 9.4.2, appendix 9A.2), an odds ratio per treated site
pooled on the log scale with inverse-variance weights.

## Usage

``` r
cgba(trt, cmp, yrs, level = 0.95)

# S3 method for class 'cgba'
plot(x, ...)
```

## Arguments

- trt:

  The treated sites: a data frame with columns `xb`, `xa` (observed
  before and after) and `pb`, `pa` (predicted before and after, summed
  over each period).

- cmp:

  The comparison sites: a data frame with the same columns.

- yrs:

  The lengths of the periods in years: `c(tb, ta, cb, ca)`, treated
  before and after, comparison before and after.

- level:

  The level of the interval of OR. Default `0.95`.

- x:

  A result of `cgba()`.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

A list of class `cgba`: `tab`, one row per treated site (`xb`, `xa`,
`cb`, `ca`, `r`, `exa`, `or`, `lor`, `s2`, `w`); `or`, `lor`, `eff`,
`se`, `z`, `lo`, `hi` (interval of OR), `sw` (sum of weights), `used`
(sites pooled), `level`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html): each pooled
site's log odds ratio with its interval \\R_i \pm z\_{1-\alpha/2} s_i\\
at the fit's `level`, the pooled \\R\\ dashed; invisibly, the data drawn
(`site`, `lor`, `lo`, `hi`).

## Notation and estimator

Treated sites \\i = 1..n\\ with observed \\X\_{iB}, X\_{iA}\\ and
SPF-predicted \\P\_{iB}, P\_{iA}\\ collisions summed over the before and
after periods; comparison sites \\j = 1..m\\ with \\X\_{jB}, X\_{jA},
P\_{jB}, P\_{jA}\\; period lengths in years \\Y\_{BT}, Y\_{AT}, Y\_{BC},
Y\_{AC}\\ (`yrs`). For each pair (HSM eq. 9A.2-1 to 9A.2-8) \$\$a\_{ijB}
= \frac{P\_{iB}}{P\_{jB}}\frac{Y\_{BT}}{Y\_{BC}},\quad a\_{ijA} =
\frac{P\_{iA}}{P\_{jA}}\frac{Y\_{AT}}{Y\_{AC}},\quad C\_{iB} = \sum_j
X\_{jB} a\_{ijB},\quad C\_{iA} = \sum_j X\_{jA} a\_{ijA},\$\$ the
comparison ratio \\r_i = C\_{iA}/C\_{iB}\\, the expected after
collisions without treatment \\\hat X\_{iA} = X\_{iB} r_i\\, and (eq.
9A.2-9 to 9A.2-17) \$\$\mathrm{OR}\_i = X\_{iA}/\hat X\_{iA},\quad R_i =
\ln \mathrm{OR}\_i, \quad s_i^2 = \frac{1}{X\_{iB}} +
\frac{1}{X\_{iA}} + \frac{1}{C\_{iB}} + \frac{1}{C\_{iA}},\quad w_i =
1/s_i^2,\$\$ \$\$R = \frac{\sum_i w_i R_i}{\sum_i w_i},\quad \mathrm{OR}
= e^R,\quad \mathrm{SE} = 100\\\frac{\mathrm{OR}}{\sqrt{\sum_i
w_i}},\$\$ and the safety effectiveness \\100(1 - \mathrm{OR})\\ per
cent (the manual's eq. 9A.2-16 prints \\1 - R\\; its sample problem
computes \\1 - \mathrm{OR}\\, as here). SE is the delta-method standard
error of \\100\\e^R\\. `z` is effectiveness / SE; the manual calls
\\\|z\| \ge 1.7\\ significant at about 90 per cent and \\\ge 2\\ at
about 95 per cent. The interval of OR is \\\exp(R \pm z\_{1-\alpha/2} /
\sqrt{\sum w_i})\\ (normal on the log scale; not in the manual).

## Algorithm

Closed forms: for each treated site the sums over the comparison sites,
then the pooling; of the order of \\n m\\ operations.

## Assumptions and failure

The comparison sites share the treated sites' trends in traffic, weather
and reporting (the comparison ratio carries them), and the treated sites
were not chosen for high before counts (no correction for regression to
the mean: use
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
for that). Collisions are Poisson (the variance terms are \\1/X\\). A
treated site with no collisions in one of the periods has no log odds
ratio: it is left out of the pooling with a warning and `NA` in its row
(the manual's sample problem drops three such sites); every comparison
sum \\C\_{iB}, C\_{iA}\\ must be positive.

Reproduces Highway Safety Manual (2010) section 9.11 (13 passing-lane
sites, 15 comparison sites: OR = 1.391, safety effectiveness -39.1 per
cent, sum of weights 17.78, not significant).

## References

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 9,
section 9.4.2 and sample problem 9.11 (pp. 9-23 to 9-31), appendix 9A.2
(equations 9A.2-1 to 9A.2-17, pp. 9-38 to 9-41). AASHTO, Washington, DC.
ISBN 978-1-56051-477-0.

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Chapter 7 (before-after studies).

## See also

[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
(empirical Bayes before-after),
[`shfpr()`](https://rootcoder007.github.io/crimlab/reference/shfpr.md),
[`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md).

## Examples

``` r
trt <- data.frame(xb = c(16, 6, 17, 9), xa = c(2, 2, 9, 5),
                  pb = c(13.2, 13.1, 8.3, 5.8), pa = c(5.3, 5.2, 3.3, 2.1))
cmp <- data.frame(xb = c(27, 5, 21, 26, 12), xa = c(4, 5, 2, 11, 4),
                  pb = c(19, 21, 13, 13, 8), pa = c(8, 9, 5, 5, 3))
cgba(trt, cmp, yrs = c(5, 2, 7, 3))
#> cgba: comparison-group before-after, 4 of 4 treated sites pooled
#>  xb xa    cb     ca      r   exa     or     lor     s2     w
#>  16  2 63.87 17.627 0.2760 4.416 0.4529 -0.7920 0.6349 1.575
#>   6  2 63.39 17.295 0.2728 1.637 1.2218  0.2003 0.7403 1.351
#>  17  9 40.16 10.976 0.2733 4.646 1.9373  0.6613 0.2859 3.497
#>   9  5 28.07  6.984 0.2489 2.240 2.2324  0.8031 0.4899 2.041
#> odds ratio 1.421 (0.7246 to 2.788); safety effectiveness -42.1% (SE 48.8, z -0.862)
```
