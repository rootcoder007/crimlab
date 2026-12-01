# Shift of proportions of a target collision type after a treatment

Whether a treatment changed the share of one kind of collision (fatal
and injury, night, rear-end) among all collisions at the treated sites:
the average after-minus-before difference in proportions and the
Wilcoxon signed-rank test of the Highway Safety Manual's shift of
proportions method (section 9.4.3, appendix 9A.3), with the exact
two-sided p-value in place of the manual's table lookup.

## Usage

``` r
shfpr(xb, nb, xa, na, level = 0.9)
```

## Arguments

- xb, nb:

  Target and all collisions of each site before.

- xa, na:

  Target and all collisions of each site after.

- level:

  The confidence level of the decision (default 0.9).

## Value

A list of class `shfpr`: `tab` (`pb`, `pa`, `d`, `rank`, the rank `NA`
at a zero difference), `dbar`, `tplus`, `nstar`, `p`, `sig`, `level`.

## Notation and estimator

Treated sites \\i = 1..n\\: target collisions \\x\_{iB}\\ of \\N\_{iB}\\
before and \\x\_{iA}\\ of \\N\_{iA}\\ after. With \\p\_{iB} =
x\_{iB}/N\_{iB}\\, \\p\_{iA} = x\_{iA}/N\_{iA}\\ and \\d_i = p\_{iA} -
p\_{iB}\\ (HSM eq. 9A.3-1 to 9A.3-3) the average shift is \$\$\bar d =
\frac{1}{n}\sum_i d_i.\$\$ (eq. 9A.3-4). The test (eq. 9A.3-5 to 9A.3-7)
ranks \\\|d_i\|\\ of the \\n^\*\\ sites with \\d_i \ne 0\\, ties at
their average rank, and sums the ranks of the positive differences,
\$\$T^+ = \sum\_{d_i \> 0} \mathrm{rank}(\|d_i\|).\$\$ Under the null
hypothesis that the differences are symmetric about 0, each sign is +
or - with probability 1/2 independently given the ranks; the exact law
of \\T^+\\ given the (tied) ranks is computed by convolution over the
doubled ranks (whole numbers), and the two-sided p-value is \\\min\\1,
2\min\[P(T^+ \ge t), P(T^+ \le t)\]\\\\. This is exact with or without
ties (conditional on the ranks), and equals
`stats::wilcox.test(d, exact = TRUE)` when there are no ties or zeros.
The manual's rule, significant when \\T^+\\ is outside its two tabled
critical values, is replaced by \\p \le 1 - \\`level`.

## Assumptions and failure

Sites independent; the change in proportion is measured against no
comparison group, so anything else that changed the share of the type
(reporting thresholds, injury coding) is credited to the treatment.
Proportions are unweighted: a site with two collisions counts as much as
one with forty. A site with no collisions in a period has no proportion
and is refused in words; all differences zero is refused (no test). The
convolution has \\O(n^{\*3})\\ cost; \\n^\*\\ up to a few thousand is
fast.

Reproduces Highway Safety Manual (2010) section 9.12 (13 passing-lane
sites, fatal-and-injury share: average shift 0.10, \\T^+ = 54\\, not
significant at 90 per cent).

## References

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 9,
sample problem 9.12 (pp. 9-31 to 9-33) and appendix 9A.3 (equations
9A.3-1 to 9A.3-7, pp. 9-41 to 9-43). AASHTO, Washington, DC. ISBN
978-1-56051-477-0.

Hollander, M. and Wolfe, D. A. (1973). *Nonparametric Statistical
Methods*. Wiley, New York (the edition the HSM cites; the signed-rank
law is computed here, not read from it).

## See also

[`cgba()`](https://rootcoder007.github.io/crimlab/reference/cgba.md),
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md).

## Examples

``` r
shfpr(xb = c(9, 3, 2, 6, 1), nb = c(17, 6, 6, 17, 1),
      xa = c(3, 2, 2, 2, 1), na = c(3, 3, 3, 3, 2))
#> shfpr: shift of proportions at 5 sites
#> average shift 0.1569; T+ = 10 of n* = 5; exact p = 0.625 (not significant) at 90%
```
