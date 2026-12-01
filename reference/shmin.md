# Fewest shifts that cover an hourly staffing curve

The least number of shifts of one length, and when each starts, so that
every hour of a daily or weekly cycle has at least the officers (or
call-takers) it needs on duty, e.g. the numbers
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
or
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
give by hour. The cycle wraps: a shift that starts at 22:00 covers the
first hours of the next day. The answer is an exact optimum for this
class of problems.

## Usage

``` r
shmin(dem, len = 8, start = NULL, srf = NULL)
```

## Arguments

- dem:

  The staff needed in each hour of the cycle, starting at hour 0:
  numbers from 0 (24 for a day, 168 for a week).

- len:

  The shift length in hours: one whole number from 1 to the length of
  `dem` (default 8).

- start:

  `NULL` (the default: a shift may start at any hour), or the hours at
  which shifts may start (whole numbers from 0), or a logical vector,
  one value per hour.

- srf:

  `NULL` (the default: no `ros`), or a shift-relief factor: the officers
  to assign are then the total times `srf`.

## Value

A list of class `shmin`: `x`, the shifts starting at each hour (named by
hour from 0); `cov` and `dem`, the cover and the demand (as rounded up)
of each hour; `surp`, the cover above demand; `tot` (\\S\\); `lb`, the
lower bound \\\max(\max d, \lceil \sum d / L \rceil)\\; `len`; with
`srf` also `ros`, \\S\\ times `srf`.

## Setting and problem

Hours \\h = 0, \dots, T-1\\ of a cycle (\\T = 24\\ for a day, 168 for a
week, the length of `dem`), demand \\d_h\\ (fractional demands are
rounded up), shifts of \\L\\ whole hours that may start at the hours of
a set \\J\\ (`start`; all hours by default), \\x_j\\ shifts starting at
hour \\j\\: \$\$\min \sum\_{j} x_j \quad \text{s.t.} \quad
\sum\_{k=0}^{L-1} x\_{(h-k) \bmod T} \ge d_h \\\\ \forall h, \qquad x_j
\in \\0, 1, \dots\\, \\ x_j = 0 \text{ for } j \notin J.\$\$

## Algorithm

With partial sums \\y_t = \sum\_{j \le t} x_j\\ (\\y\_{-1} = 0\\,
\\y\_{T-1} = S\\ the total) the cover of hour \\h\\ is \\y_h -
y\_{h-L}\\ for \\h \ge L - 1\\ and \\y_h + S - y\_{h-L+T}\\ for \\h \<
L - 1\\, so for a fixed \\S\\ the constraints, with \\y_t - y\_{t-1} \ge
0\\, \\y_j - y\_{j-1} \le 0\\ for \\j \notin J\\ and \\y\_{T-1} -
y\_{-1} = S\\, are all of the form \\y_a - y_b \ge w\\: a system of
difference constraints, feasible exactly when its constraint graph has
no negative cycle, and then the shortest-path distances from a source
joined to every node by 0 are a solution, whole numbers because the
bounds are (Bellman-Ford, at most \\T + 1\\ rounds of relaxation; the
distances are unique, so the solution returned does not depend on the
order of relaxation). Feasibility is monotone in \\S\\ (one more shift
at an allowed start keeps every hour covered), so the least \\S\\ is
found by bisection between \\\max(\max_h d_h, \lceil \sum_h d_h / L
\rceil)\\ and \\\sum_h d_h\\, which is always feasible when every hour
with demand can be covered. This is the circular-ones structure that
Bartholdi, Orlin and Ratliff (1980) solve by a sequence of such
problems. Work: \\O(T^2 \log \sum d)\\.

## Assumptions and scope

One shift length at a time and shifts that are worked every day of the
cycle. Days off, several lengths at once, breaks and the officers who
rotate through the shifts (the two-dimensional rostering problem) are
not solved here:
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
gives the cover a rotation produces, and
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md)
the officers to assign per shift on duty (`srf` multiplies the result).
Among several optimal start patterns one is returned.

Errors: `dem` not numeric, not finite or below 0, or empty; `len` not a
whole number from 1 to the cycle; `start` not hours of the cycle (whole
numbers from 0 to \\T - 1\\) or a logical vector of length \\T\\; an
hour with demand that no allowed start covers (named); `srf` not
positive.

## References

Bartholdi, J. J., Orlin, J. B. and Ratliff, H. D. (1980). Cyclic
scheduling via integer programs with circular ones. *Operations
Research*, 28(5), 1074-1085.
[doi:10.1287/opre.28.5.1074](https://doi.org/10.1287/opre.28.5.1074)

## See also

[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
and
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
for the demand curve,
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
for the cover of a rotation,
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md).

## Examples

``` r
d <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10,
       11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
s <- shmin(d, len = 8)
s$tot
#> [1] 27
s$x[s$x > 0]
#>  0  5  6  7  8 12 13 14 15 16 17 
#>  5  1  2  2  5  1  1  1  2  6  1 
# starts only at 06:00, 14:00 and 22:00 (three fixed shifts)
shmin(d, 8, start = c(6, 14, 22))$x[c("6", "14", "22")]
#>  6 14 22 
#> 11 12  9 
```
