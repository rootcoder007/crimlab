# Predictive method: SPF times crash modification factors and calibration

The predicted average crash frequency of road sites from a safety
performance function (SPF) for base conditions, the crash modification
factors (CMFs) of the site's departures from those conditions and a
local calibration factor, as in Part C of the Highway Safety Manual;
with observed collisions also the site-specific empirical Bayes expected
frequency and the calibration factor of a calibration sample.

## Usage

``` r
spfprd(nspf, cmf = NULL, cal = 1, obs = NULL, k = NULL, proj = FALSE)
```

## Arguments

- nspf:

  The SPF prediction of each site: positive numbers.

- cmf:

  `NULL` (all 1), the combined CMF of each site, or a matrix of CMFs
  with a row per site (with one site: a vector of its CMFs).

- cal:

  The calibration factor: positive (default 1).

- obs:

  `NULL` (the default: no EB estimate and no `chat`), or the observed
  collisions of each site.

- k:

  `NULL` (the default: no EB estimate), or the overdispersion (one, or
  one per site) for the EB estimate.

- proj:

  `TRUE` for the project-level EB method: `obs` is then the project's
  observed total (one number) and `k` is needed (default `FALSE`).

## Value

A list of class `spfprd`: `tab` with one row per site (`nspf`, `cmf`,
`npred`, and with `obs`: `obs`, and with `k`: `w`, `nexp`, `var`; with
`proj`: `k`, `nw0`, `nw1`); `cal`; `chat` (with `obs`); with `proj`,
`proj`: one row of `npred`, `obs`, `nw0`, `nw1`, `w0`, `n0`, `w1`, `n1`,
`nexp`.

## Notation and estimator

Sites \\i\\: \\N\_{\mathrm{spf},i}\\ (`nspf`, base-condition prediction
for the period), CMFs \\\mathrm{CMF}\_{1i}, \dots, \mathrm{CMF}\_{yi}\\
(`cmf`: one value per site, a vector of factors common to all sites when
there is one site, or a matrix with a row per site), calibration factor
\\C\\ (`cal`). HSM eq. C-1 / 10-1: \$\$N\_{\mathrm{pred},i} =
N\_{\mathrm{spf},i} \Big(\prod\_{l} \mathrm{CMF}\_{li}\Big) C.\$\$ With
observed collisions \\X_i\\ of the same period and the SPF's
overdispersion \\k_i\\ (eq. A-4, A-5): \$\$w_i = \frac{1}{1 + k_i
N\_{\mathrm{pred},i}},\quad N\_{\mathrm{exp},i} = w_i
N\_{\mathrm{pred},i} + (1 - w_i) X_i,\quad \mathrm{Var} = (1 - w_i)
N\_{\mathrm{exp},i},\$\$ the variance being that of the gamma posterior
(HSM eq. C-9 form, as in
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)).
The calibration factor of the sites as a calibration sample is (eq. A-1,
computed with \\C = 1\\) \$\$\hat C = \sum_i X_i \Big/ \sum_i
N\_{\mathrm{spf},i}\prod_l \mathrm{CMF}\_{li}.\$\$

## Assumptions and limits

The SPF, its \\k\\ and the CMFs fit the site type; CMFs act
multiplicatively and independently (the HSM's assumption); the observed
and predicted counts cover the same years. The SPF itself is not
evaluated here (its coefficients are data of the manual: compute `nspf`
from them, or fit one with
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md));
\\k\\ per unit length must be divided by the length before the call. No
variance is given for the project-level estimate (the HSM gives none).

## Project-level EB

With `proj = TRUE`, `obs` is the observed total of the project (its
sites' crashes not assigned to sites) and the HSM Part C appendix A.2.5
combination is computed (eq. A-8 to A-14), with \\N_p = \sum_i
N\_{\mathrm{pred},i}\\: \$\$N\_{w0} = \sum_i
k_iN\_{\mathrm{pred},i}^2,\quad N\_{w1} = \sum_i
\sqrt{k_iN\_{\mathrm{pred},i}},\quad w_0 = \frac{1}{1 + N\_{w0}/N_p},
\quad w_1 = \frac{1}{1 + N\_{w1}/N_p},\$\$ \$\$N_0 = w_0N_p + (1 -
w_0)X,\quad N_1 = w_1N_p + (1 - w_1)X,\quad N\_{\mathrm{exp}} = (N_0 +
N_1)/2,\$\$ \\w_0\\ treating the sites' crash frequencies as
independent, \\w_1\\ as perfectly correlated, and the estimate the mean
of the two. A severity share of \\N\_{\mathrm{exp}}\\ is
\\N\_{\mathrm{exp}}\\ times that severity's share of \\N_p\\ (worksheet
SP6B): multiply `proj$nexp` by it.

Reproduces Highway Safety Manual (2010) section 10.12.1 sample problem 1
(rural two-lane tangent, 1.5 mi, 10,000 veh/day: \\N\_{\mathrm{spf}}\\
4.008, CMFs 1.17, 1.09, 1.01, 1.07, \\C = 1.10\\: 6.1 crashes a year).
Reproduces sample problem 6 of chapter 10 (project-level EB, worksheet
SP6A, pp. 10-63 to 10-65: \\N_p\\ 9.466, 15 observed, \\w_0\\ 0.463,
\\N_0\\ 12.438, \\w_1\\ 0.739, \\N_1\\ 10.910, 11.674).

## References

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, volume 2, Part C
introduction (equation C-1), chapter 10 (equation 10-1, sample problem
10.12.1, pp. 10-35 to 10-38; sample problem 6, pp. 10-63 to 10-65) and
Part C appendix A (equations A-1, A-4, A-5, A-8 to A-14). AASHTO,
Washington, DC. ISBN 978-1-56051-477-0.

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.

## See also

[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
[`cgba()`](https://rootcoder007.github.io/crimlab/reference/cgba.md),
[`curepl()`](https://rootcoder007.github.io/crimlab/reference/curepl.md).

## Examples

``` r
n0 <- 10000 * 1.5 * 365 * 1e-6 * exp(-0.312)
spfprd(n0, cmf = c(1.17, 1.09, 1.01, 1.07), cal = 1.10)
#> spfprd: predicted crashes of 1 sites, C = 1.1 
#>   nspf   cmf npred
#>  4.008 1.378 6.076
spfprd(c(2.1, 3.4, 0.8), cmf = c(1, 1.2, 0.9), obs = c(4, 2, 1), k = 0.24)
#> spfprd: predicted crashes of 3 sites, C = 1 
#>  nspf cmf npred obs      w   nexp    var
#>   2.1 1.0  2.10   4 0.6649 2.7367 0.9171
#>   3.4 1.2  4.08   2 0.5053 3.0509 1.5094
#>   0.8 0.9  0.72   1 0.8527 0.7613 0.1122
#> calibration factor of these sites: 1.014 
```
