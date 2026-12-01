# Empirical Bayes safety: expected collisions and before-after effects

The expected number of collisions at each site, the observed count
pulled toward what a safety performance function predicts for sites of
its kind (the empirical Bayes estimate that corrects regression to the
mean), with its variance, the final-year estimate and the excess over
the prediction used to rank sites; and with a before and an after
period, the index of effectiveness of a treatment (a camera, an
enforcement campaign, a redesign) over the treated sites.

## Usage

``` r
ebsafe(obs, pred, k, site = NULL, year = NULL, after = NULL, level = 0.95)
```

## Arguments

- obs:

  The observed collisions of each row (a site and year).

- pred:

  The collisions the SPF predicts for each row.

- k:

  The overdispersion parameter of the SPF: one number from 0, or one per
  row (constant within a site).

- site:

  `NULL` (each row a site), or the site of each row: labels.

- year:

  `NULL` (rows in time order within a site), or the year of each row.

- after:

  `NULL`, or `TRUE` for the rows of the after period. With `NULL`, the
  default, every row is in one period and no before-after evaluation is
  made.

- level:

  The level of the interval of \\\theta\\. Default `0.95`.

## Value

A list of class `ebsafe`: `tab`, a data frame with a row per site
(`site`, `pred`, `obs`, `w`, `eb`, `var`, `last`, `vlast`, `excess`, of
the before period when `after` is given, and then `pa`, `xa`, `lam`,
`vlam`); with `after` also `theta`, `sd`, `lo`, `hi`, `chg`, `lam`,
`vlam`, `pi`; `level`.

## Expected collisions

Site \\i\\, years \\t = 1, \dots, Y\\, observed \\X\_{it}\\, predicted
\\P\_{it}\\ (from a safety performance function, SPF, with
overdispersion parameter \\k\\ of its negative binomial model: \\
\mathrm{Var} = \mu + k\mu^2\\). With \\P_i = \sum_t P\_{it}\\ and \\X_i
= \sum_t X\_{it}\\, \$\$w_i = \frac{1}{1 + k P_i}, \qquad N_i = w_i
P_i + (1 - w_i) X_i, \qquad \mathrm{Var}(N_i) = (1 - w_i) N_i,\$\$ the
mean and variance of the gamma posterior of the site's mean over the
period (HSM equations C-8, C-9 and 4-26; Lord, Qin and Geedipally 2021,
section 7.4.1, equations 7.20 to 7.22). The final-year estimate follows
the HSM's yearly form (equations 4-25 to 4-32): \\C_t =
P\_{it}/P\_{i1}\\, \\N\_{i1} = w_i P\_{i1} + (1 - w_i) X_i / \sum_t
C_t\\, \\N\_{iY} = N\_{i1} C_Y\\, with \\\mathrm{Var}(N\_{iY}) = N\_{iY}
(1 - w_i) C_Y / \sum_t C_t\\; note \\N\_{i1}\sum_t C_t = N_i\\. The
excess \\N_i - P_i\\ ranks sites by how far they are above sites like
them.

## Before-after evaluation

Rows marked `after` belong to the after period. For each treated site
the EB estimate of the before period \\N\_{iB}\\ is carried to the after
period by the ratio of predictions \\r_i = P\_{iA} / P\_{iB}\\:
\\\lambda_i = r_i N\_{iB}\\, \\\mathrm{Var}( \lambda_i) = r_i^2 (1 -
w_i) N\_{iB} = \lambda_i r_i (1 - w_i)\\, the collisions expected after
had nothing been done; \\\pi = \sum_i X\_{iA}\\ is what was observed.
With \\\lambda = \sum_i \lambda_i\\ and \\V = \sum_i
\mathrm{Var}(\lambda_i)\\, \$\$\hat\theta = \frac{\pi / \lambda}{1 +
V/\lambda^2}, \qquad \mathrm{Var}(\hat\theta) = \frac{(\pi/\lambda)^2
(1/\pi + V/\lambda^2)}{(1 + V/\lambda^2)^2},\$\$ the index of
effectiveness (an odds ratio; below 1: fewer collisions than expected)
and its variance with \\\mathrm{Var}(\pi)\\ estimated by \\\pi\\
(Poisson), as the Highway Safety Manual's EB before/after procedure
computes them (chapter 9 and appendix 9A: equations 9A.1-1 to 9A.1-13;
the variance carries the unadjusted ratio \\\pi/\lambda\\, its \\OR'\\).
`sd` is its square root, the interval \\\hat\theta \pm z\\\mathrm{SD}\\
(normal approximation), and `chg` is \\100(1 - \hat\theta)\\ per cent
fewer collisions (the manual's "safety effectiveness"). The manual's
sample problem (section 9.10, 13 passing-lane sites: \\\hat\theta =
0.695\\, SE 0.138, 30.5 per cent) is reproduced in the tests.

## Algorithm

For each site, over its before rows sorted by year: the sums \\P_i\\ and
\\X_i\\, the weight \\w_i\\, the estimate \\N_i\\ and its variance, and
the final-year estimate; with `after`, the after sums, \\r_i\\,
\\\lambda_i\\ and its variance. Then the sums over the sites,
\\\hat\theta\\ and its variance. Closed forms.

## Assumptions

The SPF is calibrated to sites like these (same type, region, years) and
its \\k\\ is right; the predictions carry the effect of traffic changes
between periods; the treated sites were not chosen for a reason the SPF
does not see beyond their counts (which EB handles); collisions are
independent across sites. No comparison group is used (a trend in
reporting would be credited to the treatment).

Errors: `obs` or `pred` not numbers from 0 (`pred` positive) of one
length; `k` not numbers from 0, one or one per row and constant within a
site; `site` not one label per row; `year` not numbers, or repeated
within a site and period; `after` not logical; a treated site without
before or after rows; no after collisions observed (\\\pi = 0\\);
`level` outside (0, 1).

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Cambridge, MA. ISBN 978-0-12-816818-9
(chapter 7, section 7.4.1).

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, chapter 4 (network
screening), section 4.4.2.11, and chapter 9 (safety effectiveness
evaluation). AASHTO, Washington, DC. Chapter 4, equations 4-25 to 4-32;
Part C introduction, equations C-8 and C-9; Part C appendix, equations
A-4 and A-5; chapter 9, section 9.10 and appendix 9A (equations 9A.1-1
to 9A.1-13).

## See also

[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
for screening by rates,
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md),
[`enfal()`](https://rootcoder007.github.io/crimlab/reference/enfal.md).

## Examples

``` r
d <- data.frame(site = rep(c("a", "b", "c"), each = 6),
                year = rep(2018:2023, 3),
                obs = c(9, 11, 10, 4, 3, 5, 2, 3, 1, 2, 2, 3,
                        6, 5, 7, 4, 4, 3),
                pred = c(rep(5, 6), rep(2, 6), rep(5, 6)))
ebsafe(d$obs, d$pred, k = 0.3, site = d$site, year = d$year,
       after = d$year >= 2021)
#> ebsafe: empirical Bayes estimates of 3 sites
#>  site pred obs      w    eb    var  last  vlast excess pa xa   lam   vlam
#>     a   15  30 0.1818 27.27 22.314 9.091 2.4793 12.273 15 12 27.27 22.314
#>     b    6   6 0.3571  6.00  3.857 2.000 0.4286  0.000  6  7  6.00  3.857
#>     c   15  18 0.1818 17.45 14.281 5.818 1.5868  2.455 15 11 17.45 14.281
#> index of effectiveness 0.5822 (0.3295 to 0.835), 41.8% change
```
