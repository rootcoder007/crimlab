# Critical crash rate: network screening of sites against their population

Flags the road sections or intersections whose observed collision rate
is above the rate that chance alone would rarely reach given their
exposure, the critical rate method of network screening (Highway Safety
Manual, chapter 4): a first list of sites for a closer look and, for
police, for traffic enforcement.

## Usage

``` r
crtrt(n, expo, grp = NULL, level = 0.95, p = NULL)
```

## Arguments

- n:

  The collisions of each site: numbers from 0.

- expo:

  The exposure of each site (MEV or MVKM): positive numbers.

- grp:

  `NULL` (one population), or the reference population of each site:
  labels.

- level:

  The one-sided confidence level of \\P\\. Default `0.95`.

- p:

  `NULL`, or \\P\\ itself: one positive number (then `level` is not
  used).

## Value

A data frame of class `crtrt` with a row per site: `grp`, `n`, `expo`,
`rate`, `ra`, `rc`, `flag`, `ratio` (`rate / rc`) and `rel`
(`rate / ra`: the crash rate method of Lord, Qin and Geedipally (2021,
section 8.2.2) flags sites above twice the reference rate, `rel > 2`).

## Method

Sites \\i\\ in a reference population (sites of one type: signalised
intersections, two-lane rural segments), collisions \\n_i\\ and exposure
\\M_i\\ (million entering vehicles, or million vehicle-kilometres, from
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md)).
The observed rate is \\R_i = n_i / M_i\\, the population's average rate
\$\$R_a = \frac{\sum_i M_i R_i}{\sum_i M_i} = \frac{\sum_i n_i}{\sum_i
M_i}\$\$ (the HSM weights by entering vehicles per day, which is the
same when all sites cover the same years), and the critical rate
\$\$R\_{c,i} = R_a + P \sqrt{R_a / M_i} + \frac{1}{2 M_i},\$\$ with
\\P\\ the one-sided standard normal quantile of the confidence level
(`level`: \\P\\ = 1.036, 1.282, 1.645, 2.326 and 2.576 at 85, 90, 95, 99
and 99.5 per cent, the values of HSM exhibit 4-46 from the PIARC Road
Safety Manual, 2003, are `qnorm(level)` rounded); a site with \\R_i \>
R\_{c,i}\\ is flagged. The term \\P\sqrt{R_a/M_i}\\ is the normal
approximation to a Poisson count of mean \\R_a M_i\\, and \\1/(2M_i)\\
its continuity correction. Worked case of the HSM: \\R_a = 1.03\\, MEV =
24.1 at 95 per cent, for which the HSM prints \\R_c = 1.40\\ (p. 4-39);
the formula gives 1.391, the printed value carrying the rounding of its
intermediate steps. The default level, 0.95, is the one the HSM's worked
case uses; `p` gives \\P\\ directly.

## Assumptions

Collisions at each site are Poisson with mean proportional to exposure
at the population's rate; the flag is a screening rule, not a test with
a stated error rate over many sites (no multiplicity correction), and
regression to the mean makes sites flagged on a high year look better
afterwards whatever is done: confirm with
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md).

The critical rate is an upper control limit: \\R\_{c,i} \> R_a\\ needs
\\P \ge 0\\, so `level` must be above 0.5 (usual values 0.90, 0.95 and
0.99, with \\P\\ = 1.282, 1.645 and 2.326).

Errors: `n` or `expo` not numbers from 0 (`expo` positive), of different
lengths; `grp` not one label per site; `level` outside (0.5, 1); `p` not
positive; a population without exposure.

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Cambridge, MA. ISBN 978-0-12-816818-9
(sections 8.2.2 and 8.2.3, equations 8.1 to 8.3, exercise 8.3).

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, chapter 4 (network
screening), section 4.4.2.5. AASHTO, Washington, DC. Chapter 4,
equations 4-10 and 4-11 and exhibit 4-46, sample problem pp. 4-36 to
4-39.

## See also

[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md) for
exposures,
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
for expected crashes with regression to the mean,
[`enfal()`](https://rootcoder007.github.io/crimlab/reference/enfal.md).

## Examples

``` r
crtrt(n = c(34, 12, 5, 20), expo = c(24.1, 10.9, 8.5, 21.3))
#>   grp  n expo      rate       ra       rc  flag     ratio       rel
#> 1 all 34 24.1 1.4107884 1.095679 1.467146 FALSE 0.9615870 1.2875928
#> 2 all 12 10.9 1.1009174 1.095679 1.663052 FALSE 0.6619861 1.0047810
#> 3 all  5  8.5 0.5882353 1.095679 1.745056 FALSE 0.3370867 0.5368683
#> 4 all 20 21.3 0.9389671 1.095679 1.492214 FALSE 0.6292445 0.8569728
```
