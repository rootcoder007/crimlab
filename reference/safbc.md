# Economic appraisal and priority of safety projects

Present value of the benefits of safety projects (collisions avoided
valued in money), net present value, benefit-cost ratio,
cost-effectiveness, and the priority order given by incremental
benefit-cost analysis, as in chapters 7 and 8 of the Highway Safety
Manual. Useful for ranking enforcement or engineering projects that
compete for one budget.

## Usage

``` r
safbc(ben, cost, i = NULL, y = NULL, red = NULL, proj = NULL)
```

## Arguments

- ben:

  Benefit of each project: annual (with `i`) or present value.

- cost:

  Present cost of each project: positive numbers.

- i:

  `NULL` (the default: `ben` is already a present value), or the
  discount rate (0.04 for 4 per cent).

- y:

  The service life in years: one positive number, needed with `i` and
  not read without it (default `NULL`).

- red:

  `NULL` (the default; `ceff` is then `NA`), or the collisions each
  project avoids: positive numbers.

- proj:

  `NULL` (the default: the projects are numbered `"1"`, `"2"`, ...), or
  project names.

## Value

A data frame of class `safbc` with one row per project: `proj`, `pvb`,
`cost`, `npv`, `bcr`, `ceff` (`NA` without `red`), `rnpv` (rank by NPV),
`rinc` (incremental benefit-cost rank).

## Notation and estimator

Projects \\j\\, benefit \\B_j\\ and present cost \\K_j\\. With a
discount rate \\i\\ and service life \\y\\ years, `ben` is a uniform
annual benefit converted by (HSM eq. 7-1, 7-2) \$\$\mathrm{PV}\_j = B_j
\frac{(1+i)^y - 1}{i(1+i)^y}\$\$ (\\y B_j\\ when \\i = 0\\); without
`i`, `ben` is already a present value. Then \\\mathrm{NPV}\_j =
\mathrm{PV}\_j - K_j\\ (eq. 7-3, 8-2), \\\mathrm{BCR}\_j =
\mathrm{PV}\_j / K_j\\ (eq. 7-4) and, with the collisions avoided
\\\Delta N_j\\ (`red`), the cost-effectiveness \\K_j / \Delta N_j\\ (eq.
8-1).

## Incremental benefit-cost ranking

The projects with \\\mathrm{BCR} \> 1\\ are ordered by cost (ties by
their order in the input). Starting from the cheapest, the current
choice \\c\\ is compared with each next project \\h\\ in turn by
\\(\mathrm{PV}\_h - \mathrm{PV}\_c)/(K_h - K_c)\\ (eq. 8-3): above 1 the
dearer project becomes the choice; at equal cost the one with the larger
benefit does (HSM section 8.4.3). The last choice gets the highest
priority; the procedure is repeated without it until every project is
ranked (HSM chapter 8). Projects with \\\mathrm{BCR} \le 1\\ are not
ranked (`NA`). No budget constraint is imposed; for one, choose by
integer programming (not done here).

## Assumptions

Benefits are the monetised collisions avoided (expected collisions times
a cost per collision by severity, e.g. from
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
and a crash modification factor); constant annual benefits over the
service life when `i` is given; costs already in present value.

Reproduces Highway Safety Manual (2010) section 8.4 sample problem
(tables 8-8 to 8-11: net present values and the incremental ranking of
nine projects, Intersection 2 first and Intersection 7 last).

## References

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 7
(economic appraisal, equations 7-1 to 7-4) and chapter 8 (prioritize
projects, equations 8-1 to 8-3, sample problem tables 8-8 to 8-11).
AASHTO, Washington, DC. ISBN 978-1-56051-477-0.

## See also

[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
[`cgba()`](https://rootcoder007.github.io/crimlab/reference/cgba.md),
[`enfal()`](https://rootcoder007.github.io/crimlab/reference/enfal.md).

## Examples

``` r
safbc(ben = c(1.8e6, 1.2e6, 2.9e6), cost = c(1e5, 2e5, 2.25e5),
      proj = c("a", "b", "c"))
#>   proj     pvb   cost     npv      bcr ceff rnpv rinc
#> 1    a 1800000 100000 1700000 18.00000   NA    2    2
#> 2    b 1200000 200000 1000000  6.00000   NA    3    3
#> 3    c 2900000 225000 2675000 12.88889   NA    1    1
safbc(ben = c(20000, 50000), cost = c(1e5, 3e5), i = 0.04, y = 20)
#>   proj      pvb  cost      npv      bcr ceff rnpv rinc
#> 1    1 271806.5 1e+05 171806.5 2.718065   NA    2    2
#> 2    2 679516.3 3e+05 379516.3 2.265054   NA    1    1
```
