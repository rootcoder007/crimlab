# Synthetic control for one treated unit

A weighted average of units never treated that tracks the treated unit
before the policy, as its counterfactual after; with the placebo test
that runs the same method on every comparison unit.

## Usage

``` r
synthc(y, unit, time, first, plac = TRUE, x = NULL, v = 1)
```

## Arguments

- y:

  The outcome: finite numbers, one per row (counts from 0 for
  `fam = "pois"` or `"nb"`).

- unit:

  The unit of each row: labels.

- time:

  The period of each row: numbers; a balanced panel.

- first:

  The period the treated unit is first treated, on its rows; `NA`, 0 or
  `Inf` on the rows of the comparison units. Exactly one unit is
  treated, from a period after the first.

- plac:

  `TRUE` to run the placebo test (default `TRUE`).

- x:

  `NULL` (default; the outcomes alone are matched), or predictors: a
  numeric matrix (or vector) of finite numbers with one row per row of
  `y`; only the rows before adoption are read.

- v:

  The weight of each standardised predictor: one positive number, or one
  per column of `x` (default 1).

## Value

An object of class `synthc`, a list: `weights` (`unit`, `w`); `path`
(`time`, `treated`, `synth`, `gap`); `fit`, one row: `rmspepre`,
`rmspepost`, their `ratio` and the placebo `p` (`NA` without the
placebos); `plac` (`unit`, `ratio`; `NULL` without); and `unit`, the
treated unit.

## Details

With \\y\_{1t}\\ the treated unit's outcome in period \\t\\, \\y\_{jt}\\
that of comparison unit \\j = 1, \dots, J\\, and \\T_0\\ the periods
before adoption, the weights solve \$\$\hat w = \arg\min\_{w} \sum\_{t
\le T_0} \Big(y\_{1t} - \sum_j w_j y\_{jt}\Big)^2 \quad \text{subject to
} w_j \ge 0, \\ \sum_j w_j = 1.\$\$ The problem is the nearest point of
a convex hull to the origin, solved exactly by Wolfe's (1976)
minimum-norm-point algorithm. Without `x` the weights match the outcomes
before adoption only. The effect in each period is the gap
\\\hat\alpha_t = y\_{1t} - \sum_j \hat w_j y\_{jt}\\, and the fit is
summarised by the root mean squared gap before and after adoption,
\$\$\mathrm{rmspe}\_{pre} = \Big(\frac{1}{T_0} \sum\_{t \le T_0}
\hat\alpha_t^2\Big)^{1/2}, \qquad \mathrm{rmspe}\_{post} =
\Big(\frac{1}{T_1} \sum\_{t \> T_0} \hat\alpha_t^2\Big)^{1/2}, \qquad r
= \frac{\mathrm{rmspe}\_{post}}{\mathrm{rmspe}\_{pre}},\$\$ with \\T_1\\
the periods after. For inference each comparison unit in turn is treated
as if it had adopted, with the other \\J - 1\\ as its donors, giving its
ratio \\r_j\\; the placebo \\p\\-value (Abadie, Diamond and Hainmueller
2010) is \$\$p = \frac{1 + \\\\j : r_j \ge r\\}{1 + J}.\$\$ A placebo
whose weights cannot be solved counts as below the treated unit. The
smallest \\p\\ possible is \\1 / (1 + J)\\, so with few comparison units
the test cannot reject at the usual levels.

**Notation.** The treated unit \\1\\, comparison units \\j = 1, \dots,
J\\, periods \\t\\, \\T_0\\ before and \\T_1\\ after adoption; \\w\\ the
weights on the simplex.

**Algorithm.** Wolfe's minimum-norm-point algorithm on the columns of
the matched matrix (one per comparison unit), exact up to rounding; the
placebos repeat it with each comparison unit as the treated one and the
others as its pool.

**Assumptions.** As stated above: the treated unit's untreated path is a
convex combination of the comparison units' paths, no spillover to the
comparison units, and no anticipation.

## Predictors

With `x`, \\K\\ columns of predictors (Abadie, Diamond and Hainmueller
2010: the covariates of their \\X_1\\, \\X_0\\), each unit's predictor
\\k\\ is its mean over its periods before adoption, \\\bar x\_{jk}\\,
divided by \\s_k\\, the standard deviation of \\\bar x\_{\cdot k}\\ over
all \\J + 1\\ units (denominator \\J\\), and the weights solve
\$\$\min\_{w} \sum\_{t \le T_0} \Big(y\_{1t} - \sum_j w_j
y\_{jt}\Big)^2 + \sum\_{k = 1}^{K} \frac{v_k}{s_k^2} \Big(\bar x\_{1k} -
\sum_j w_j \bar x\_{jk}\Big)^2\$\$ over the same simplex, by the same
algorithm (the \\K\\ predictors are \\K\\ more rows of the matched
matrix). `v` is the importance of each standardised predictor against
one period's outcome, fixed by the user: 1 by default. The data-driven
choice of Abadie, Diamond and Hainmueller, \\V\\ minimising the fit of
the outcomes before adoption over the weights it implies, is a nested
non-convex problem and is not done; nor are the outcomes dropped from
the match, as they are when only a few of their averages enter \\X\\.
The gaps, `rmspepre` and the placebos (each with the same `x` and `v`)
are those of the outcomes alone. A predictor with the same mean in every
unit is refused (it cannot be standardised and does not inform the
weights).

A good fit before adoption is needed for the gap after it to mean
anything: read `rmspepre` against the size of the effect. The method
assumes the treated unit lies within the range of the comparison units
(the weights cannot extrapolate) and that no comparison unit was itself
affected by the policy.

Errors: an unbalanced panel; no treated unit or more than one; fewer
than two comparison units; an adoption period that is not a period of
`time` after the first; weights that cannot be solved (degenerate
paths).

## Worked example

The Golub Capital Social Impact Lab (2023, ch. 7) compares difference in
differences, synthetic control and synthetic difference in differences
on the California tobacco panel (sec. 7.2.3 for the synthetic control).

## References

Abadie, A., Diamond, A. and Hainmueller, J. (2010). Synthetic control
methods for comparative case studies: estimating the effect of
California's tobacco control program. *Journal of the American
Statistical Association*, 105(490), 493-505.
[doi:10.1198/jasa.2009.ap08746](https://doi.org/10.1198/jasa.2009.ap08746)

Wolfe, P. (1976). Finding the nearest point in a polytope. *Mathematical
Programming*, 11(1), 128-149.
[doi:10.1007/BF01580381](https://doi.org/10.1007/BF01580381)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md)
for several treated units adopting together,
[`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
for adoption at different times.

## Examples

``` r
d <- expand.grid(year = 2010:2024, town = LETTERS[1:8])
i <- match(d$town, LETTERS)
d$first <- ifelse(d$town == "A", 2019, NA)
d$rate <- 20 + i + (d$year - 2010) * (0.2 + i / 20) +
  sin(seq_len(120)) - 3 * (d$town == "A" & d$year >= 2019)
s <- synthc(d$rate, d$town, d$year, d$first)
s
#> synthc: unit A, root mean squared gap 1.513816 before and 4.813741 after; placebo p 0.125
#>  unit          w
#>     B 0.97743517
#>     C 0.02256483
s$path
#>    time  treated    synth        gap
#> 1  2010 21.84147 21.73204  0.1094300
#> 2  2011 22.15930 21.39643  0.7628652
#> 3  2012 21.64112 21.91334 -0.2722228
#> 4  2013 20.99320 23.08438 -2.0911860
#> 5  2014 21.04108 24.10976 -3.0686850
#> 6  2015 21.97058 24.32360 -2.3530189
#> 7  2016 23.15699 23.80616 -0.6491748
#> 8  2017 23.73936 23.31002  0.4293338
#> 9  2018 23.41212 23.56819 -0.1560760
#> 10 2019 19.70598 24.62017 -4.9141882
#> 11 2020 19.50001 25.77562 -6.2756096
#> 12 2021 20.21343 26.24909 -6.0356627
#> 13 2022 21.42017 25.88213 -4.4619607
#> 14 2023 22.24061 25.28897 -3.0483649
#> 15 2024 22.15029 25.29182 -3.1415360
# with a predictor: a share of young residents, say
d$young <- 0.2 + i / 100 + (d$year - 2010) / 1000
synthc(d$rate, d$town, d$year, d$first, x = d$young, v = 5)$weights
#>   unit w
#> 1    B 1
#> 2    C 0
#> 3    D 0
#> 4    E 0
#> 5    F 0
#> 6    G 0
#> 7    H 0
```
