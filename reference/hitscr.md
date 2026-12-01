# Hit score of a geographic profile

A geographic profile ranks the cells of a search area; searched from the
highest score down, the hit score is the share of the area searched
before the offender's home is reached (Rossmo 2000), the smaller the
better. Cells scored the same as the home cell are counted both ways:
`hit` searches them after the home, `hitt` before it.

## Usage

``` r
hitscr(s, home)
```

## Arguments

- s:

  The scores of the cells: finite numbers, higher searched first (a
  profile from
  [`jtsurf()`](https://rootcoder007.github.io/crimlab/reference/jtsurf.md),
  say).

- home:

  The cells holding the home: cell numbers from 1 to `length(s)`, one or
  several (several offenders, or candidate homes).

## Value

A data frame with one row per home: `home`, `above` (the cells scored
higher), `ties` (the cells scored the same, the home included), `rank`
(`above + 1`), and the hit scores in per cent, `hit`
(`100 * above / length(s)`) and `hitt`
(`100 * (above + ties) / length(s)`).

## Details

With \\N\\ cells, scores \\s_c\\ and the home cell \\h\\, \$\$a_h =
\\\\c : s_c \> s_h\\, \quad t_h = \\\\c : s_c = s_h\\, \quad
\mathrm{hit} = 100\\\frac{a_h}{N}, \quad \mathrm{hitt} =
100\\\frac{a_h + t_h}{N},\$\$ so `hit` counts the cells searched before
the home under the most favourable order of ties and `hitt` includes the
home's cell and every tie. Compare
[`jtacc()`](https://rootcoder007.github.io/crimlab/reference/jtacc.md),
whose `hitbest` is \\(a_h + 1)/N\\ as a share. The score depends only on
the ranks of \\s\\; cells of unequal area are counted equally.
Algorithm: one pass over the cells per home, \\O(N)\\, exact comparisons
(no tolerance for ties). Assumptions: the home is in the search area;
the score measures the ranking, not its uncertainty.

## References

Rossmo, D. K. (2000). *Geographic Profiling*. CRC Press.
[doi:10.1201/9781420048780](https://doi.org/10.1201/9781420048780)

## Examples

``` r
hitscr(c(0.9, 0.5, 0.7, 0.5, 0.1), home = 2)
#>   home above ties rank hit hitt
#> 1    2     2    2    3  40   80
```
