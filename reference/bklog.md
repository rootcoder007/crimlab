# Little's law on a court docket

From the arrival and disposition times of cases (a disposition missing
or after the horizon: still pending), the time-average backlog equals
the filing rate times the mean time to disposition when every case has
been disposed (Little 1961).

## Usage

``` r
bklog(arrive, dispose, horizon = NULL, target = NULL)
```

## Arguments

- arrive:

  The arrival time of each case: numbers from 0.

- dispose:

  The disposition time of each case: numbers, `NA` for one pending.

- horizon:

  `NULL` (the latest arrival or disposition) or the end of the window:
  one positive number.

- target:

  `NULL` (the default: no `need`), or a target backlog: one number from
  0.

## Value

An object of class `bklog`, a list: `est`, a named vector (`cases`,
`pending`, `rate` the filing rate, `wait` the mean time to disposition,
`backlog`, `occup` the case-time, `resid`); `horizon`; and `need` (with
`target`).

## Details

With \\n\\ cases arriving at \\a_i\\ in the window from 0 to the horizon
\\h\\, \\d_i\\ the disposition, and \\e_i = \min(d_i, h)\\ (\\h\\ for a
pending case), \$\$\lambda = \frac{n}{h}, \qquad W = \frac{1}{n_d}
\sum\_{i\\ \mathrm{disposed}} (d_i - a_i), \qquad L = \frac{1}{h} \sum_i
(e_i - a_i), \qquad \mathrm{resid} = L - \lambda W,\$\$ with \\n_d\\ the
disposed cases; `occup` is \\\sum_i (e_i - a_i)\\, the case-time.
`resid` is 0 up to rounding when no case is pending and `NA` otherwise.
The backlog counts each pending case to the horizon; the mean time is
over the disposed cases, which understates the truth when cases are
pending (see
[`losbnd()`](https://rootcoder007.github.io/crimlab/reference/losbnd.md)).
Given a target backlog \\L^\*\\, `need` is \\L^\* / \lambda\\, the mean
time to disposition that holds it at the present filing rate. See
`proof("bklog")`.

**Notation.** Cases \\i = 1, \dots, n\\ with \\a_i\\, \\d_i\\, \\e_i\\
and the horizon \\h\\ as above; \\L\\ the time-average backlog \\h^{-1}
\sum_i (e_i - a_i)\\.

**Algorithm.** Closed form, one pass over the cases.

**Assumptions.** \\L = \lambda W\\ is an identity over a window that
starts and ends empty; with cases pending at the horizon (or pending
before 0, which the data cannot show) it holds only approximately, and
`resid` is then not reported.

Errors: an arrival below 0 or after the horizon; a disposition before
its arrival or infinite; `horizon` not positive; `target` below 0.

## References

Little, J. D. C. (1961). A proof for the queuing formula: L = lambda W.
*Operations Research*, 9(3), 383-387.
[doi:10.1287/opre.9.3.383](https://doi.org/10.1287/opre.9.3.383)

## Examples

``` r
bklog(arrive = c(0, 2, 3, 7, 9), dispose = c(5, 4, 12, NA, 15),
      horizon = 20, target = 2)
#> bklog: Little's law over a horizon of 20 
#>   cases pending    rate    wait backlog   occup   resid 
#>    5.00    1.00    0.25    5.50    1.75   35.00      NA 
```
