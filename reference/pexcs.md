# Probability that a crash type is over-represented, and its excess

Network screening by proportions (Highway Safety Manual, sections
4.4.2.9 and 4.4.2.10): for each site, the probability that the long-term
proportion of a target crash type (angle, rear-end, night, fatal and
injury, ...) is above the proportion of its reference population, from a
beta-binomial model whose beta prior is fitted to the sites by moments;
and the excess proportion of the sites whose probability passes a limit.
Useful to direct enforcement at sites where one kind of collision is
unusually common.

## Usage

``` r
pexcs(x, n, grp = NULL, pstar = NULL, lim = 0.9, site = NULL)
```

## Arguments

- x:

  Target crashes of each site: whole numbers from 0.

- n:

  All crashes of each site: whole numbers, at least `x`.

- grp:

  `NULL` (one population), or the reference population of each site:
  labels.

- pstar:

  `NULL` (the threshold proportion of each population, eq. 4-19), or one
  number in (0, 1), or one per population named by its label.

- lim:

  The limiting probability of the excess proportion. Default 0.9.

- site:

  `NULL`, or the names of the sites.

## Value

A list of class `pexcs`: `tab`, a data frame with one row per site
(`site`, `grp`, `x`, `n`, `p`, `pstar`, `alpha`, `beta`, `prob`,
`excess`, `rank`); `pop`, one row per population (`grp`, `pstar`, `m`,
`s2`, `pbar`, `alpha`, `beta`); `lim`.

## Notation and estimator

Sites \\i\\ of one reference population, target crashes \\x_i\\ out of
\\n_i\\ crashes, observed proportion \\p_i = x_i / n_i\\ (HSM equation
4-18). Only sites with \\x_i \ge 2\\ enter the estimates below and
receive a probability (the HSM's rule, eq. 4-20, 4-21; such a site also
has \\n_i \ge 2\\); `m` is their number. The threshold proportion (eq.
4-19) is, unless given in `pstar`, \$\$p^\* = \sum_i x_i \big/ \sum_i
n_i\$\$ over all sites of the population. With the sites \\x_i \ge 2\\,
\$\$s^2 = \frac{1}{m-1}\left\[\sum_i \frac{x_i^2 - x_i}{n_i^2 - n_i} -
\frac{1}{m}\Big(\sum_i p_i\Big)^2\right\], \qquad \bar p =
\frac{1}{m}\sum_i p_i,\$\$ (eq. 4-20, 4-21; \\(x^2-x)/(n^2-n)\\ is the
unbiased estimate of \\\pi_i^2\\ under binomial sampling, so \\s^2\\
estimates the between-site variance of the true proportions \\\pi_i\\),
and the beta prior by moments (eq. 4-22, 4-23) \$\$\alpha = \frac{\bar
p^2 - \bar p^3 - s^2 \bar p}{s^2}, \qquad \beta = \frac{\alpha}{\bar
p} - \alpha.\$\$ The posterior of \\\pi_i\\ is \\\mathrm{Beta}(\alpha +
x_i, \beta + n_i - x_i)\\ and the reported probability (eq. 4-24) is
\$\$P(\pi_i \> p^\* \mid x_i, n_i) = 1 - I\_{p^\*}(\alpha + x_i, \beta +
n_i - x_i),\$\$ \\I\\ the regularised incomplete beta function. The
excess proportion (eq. 4-25) is \\p_i - p^\*\\ for sites whose
probability is at least `lim`, `NA` for the others. Sites are ranked by
`prob` and, among those passing `lim`, by `excess`.

## Algorithm, assumptions and failure

Closed form; the beta distribution function is that of R
([`stats::pbeta`](https://rdrr.io/r/stats/Beta.html), the C++ of the
other languages uses the same algorithm, TOMS 708). Assumptions: within
a population the true proportions are exchangeable draws from one beta
law, and given \\\pi_i\\ the target crashes are binomial; volume is not
used. A population whose estimated between-site variance is not
positive, or whose \\\alpha\\ or \\\beta\\ is not positive (sites more
alike than binomial sampling allows), is refused in words: no beta prior
exists. Fewer than two sites with \\x_i \ge 2\\ are refused. A site with
fewer than two target crashes gets `NA` (as in the HSM).

Reproduces Highway Safety Manual (2010) section 4.4.2.9 sample problem
(angle crashes at the 20 intersections of Table 4-5: \\p^\*\\ 0.22 and
0.34, \\s^2\\ = 0.037 for the two-way stop-controlled sites, probability
0.13 at intersection 7, and the ranking table) and the excess
proportions of section 4.4.2.10 (0.38, 0.27, 0.12, 0.10 at a limit of
0.6). The manual's table of step 4 prints \\s^2\\ 0.034, \\\alpha\\
0.91, \\\beta\\ 3.2, its worked line 0.037, 0.80, 2.84: the latter agree
with equation 4-20 and are what is computed. The manual's probabilities
of the two-way stop-controlled sites are reproduced; those of its
signalised sites (0.99, 0.81, 0.71, ... at intersections 11, 9, 12) are
not obtained from equations 4-20 to 4-24 with the data of Table 4-5
under any reading tried (sample or population variance, \\\bar p\\ or
\\p^\*\\ in eq. 4-22): this function gives 0.96, 0.72, 0.62 there, with
the same ranking of the top four sites. The manual's excess proportions
subtract proportions already rounded to two decimals (0.61 - 0.34 = 0.27
for 0.262).

## References

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 4,
sections 4.4.2.9 and 4.4.2.10, pp. 4-52 to 4-58, equations 4-18 to 4-25.
AASHTO, Washington, DC. ISBN 978-1-56051-477-0.

Srinivasan, R., Gross, F., Lan, B. and Bahar, G. (2016). *Reliability of
Safety Management Methods: Network Screening*. FHWA-SA-16-037. Federal
Highway Administration, Office of Safety, Washington, DC. Table 1, p. 5
(both measures are not affected by regression to the mean when based on
a long period).

Federal Highway Administration (n.d.). *Screening Your Network to
Improve Roadway Safety Performance - Getting Started*. FHWA-SA-17-008.
Federal Highway Administration, Washington, DC. (A worked example of the
method with HSM equations 4-18 to 4-23; its alpha uses the threshold
proportion where equation 4-21 uses the mean proportion.)

Midwest Research Institute (2002). *White Paper for Module 1: Network
Screening*. Federal Highway Administration, U.S. Department of
Transportation, Washington, DC. As cited in the Highway Safety Manual
(2010), chapter 4, reference 6, p. 4-84 (not read here).

## See also

[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md),
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
[`ebshr()`](https://rootcoder007.github.io/crimlab/reference/ebshr.md).

## Examples

``` r
x <- c(21, 2, 5, 2, 1, 2, 0, 12, 3, 9)
n <- c(35, 23, 34, 17, 17, 13, 11, 30, 20, 25)
pexcs(x, n, lim = 0.6)
#> pexcs: probability of a crash type above its threshold, 10 sites
#>  site grp  x  n      p pstar alpha beta   prob excess rank
#>     1 all 21 35 0.6000 0.253  1.65  4.9 1.0000  0.347    1
#>     8 all 12 30 0.4000 0.253  1.65  4.9 0.9407  0.147    2
#>    10 all  9 25 0.3600 0.253  1.65  4.9 0.8424  0.107    3
#>     6 all  2 13 0.1538 0.253  1.65  4.9 0.2087     NA    4
#>     9 all  3 20 0.1500 0.253  1.65  4.9 0.1438     NA    5
#>     4 all  2 17 0.1176 0.253  1.65  4.9 0.1018     NA    6
#>     3 all  5 34 0.1471 0.253  1.65  4.9 0.0729     NA    7
#>     2 all  2 23 0.0870 0.253  1.65  4.9 0.0310     NA    8
#>     5 all  1 17 0.0588 0.253  1.65  4.9     NA     NA   NA
#>     7 all  0 11 0.0000 0.253  1.65  4.9     NA     NA   NA
```
