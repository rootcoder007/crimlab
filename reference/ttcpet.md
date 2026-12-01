# Time to collision and post-encroachment time (surrogate safety)

Surrogate measures of conflict severity from vehicle trajectories (video
or radar): the time to collision of a following vehicle at each time
step, its minimum, the time exposed (TET) and time integrated (TIT)
below a threshold; and, from the times two road users occupy a conflict
area, the post-encroachment time. Useful where collisions are too rare
to evaluate a site or an enforcement measure by counts.

## Usage

``` r
ttcpet(
  gap = NULL,
  vf = NULL,
  vl = NULL,
  dt = 0.1,
  thr = 1.5,
  tout = NULL,
  tin = NULL
)
```

## Arguments

- gap:

  The gap \\D_t\\ at each time step; `NULL` (default) with only PET.

- vf, vl:

  The speeds of the follower and the leader (default `NULL`; needed with
  `gap`).

- dt:

  The time step \\\tau\\ (default 0.1).

- thr:

  The TTC threshold \\T^\*\\ (default 1.5).

- tout, tin:

  `NULL` (default; no PET), or for each event the time the first road
  user left the conflict area and the time the second entered it.

## Value

A list of class `ttcpet`: `ttc` (per step), `min`, `tet`, `tit`, `thr`,
`dt` (with `gap`), and `pet` (with `tout`, `tin`).

## Definitions

At time steps \\t = 1..T\\ of length \\\tau\\ (`dt`), the gap \\D_t\\
between the front of the follower and the rear of the leader and their
speeds \\V_t\\ (follower) and \\V\_{t}^{l}\\ (leader):
\$\$\mathrm{TTC}\_t = \frac{D_t}{V_t - V_t^{l}}\quad (V_t \>
V_t^{l}),\$\$ and `Inf` when the follower is not faster (no collision
course; Lord et al. 2021, eq. 11.1, after Hayward 1971). With threshold
\\T^\*\\ (`thr`) and \\\delta_t = 1\\0 \le \mathrm{TTC}\_t \le T^\*\\\\
(eq. 11.2, 11.3, sums for the integral): \$\$\mathrm{TET} = \sum_t
\delta_t \tau,\qquad \mathrm{TIT} = \sum_t \delta_t (T^\* -
\mathrm{TTC}\_t)\tau.\$\$ Post-encroachment time of an event:
\\\mathrm{PET} = t\_{\mathrm{in}} - t\_{\mathrm{out}}\\, the time the
second road user enters the conflict area less the time the first left
it (Lord et al. 2021, section 11.5.2); negative values (both inside
together) are refused.

## Assumptions

Constant speeds over the prediction (TTC ignores acceleration and
evasive action; the modified TTC of eq. 11.4 is not computed), one
leader-follower pair on one path, distances and speeds in consistent
units (metres and metres per second give seconds). Missing values are
refused. Threshold values in the literature range from 1 to 3 s (Lord et
al. 2021, p. 377). Peaks over a threshold of these measures can be
modelled with
[`gpdmle()`](https://rootcoder007.github.io/crimlab/reference/gpdmle.md).

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Chapter 11, section 11.5.2, pp. 376-377, equations 11.1 to 11.3.

Hayward, J. C. (1971). Near misses as a measure of safety at urban
intersection. Master's thesis, The Pennsylvania State University (cited
from Lord et al.; not read here).

Jiao, Y., Calvert, S. C., van Cranenburgh, S. and van Lint, H. (2026).
Learning collision risk proactively from naturalistic driving data at
scale. *Nature Machine Intelligence*, 8(3), 337-350.
[doi:10.1038/s42256-026-01189-w](https://doi.org/10.1038/s42256-026-01189-w)
. arXiv:2505.13556. A recent source on two-dimensional surrogate safety
measures (its Table 4).

## See also

[`gpdmle()`](https://rootcoder007.github.io/crimlab/reference/gpdmle.md).

## Examples

``` r
g <- c(30, 25, 20, 15, 12, 10, 11, 13)
ttcpet(g, vf = c(20, 20, 20, 20, 19, 17, 15, 14), vl = rep(14, 8),
       dt = 0.5, thr = 3)
#> ttcpet: minimum TTC 2.4; below 3: TET 1, TIT 0.55
ttcpet(tout = c(10.2, 33.0), tin = c(11.5, 33.8))
#> PET of 2 events: 1.3 0.8 
```
