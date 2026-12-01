# Reliability of the staffing rules over a grid of cyclic scenarios

The experiment of Green, Kolesar and Soares (2001): every scenario of a
grid of relative amplitudes, planning periods, targets, sizes \\\rho\\
and service rates (the sinusoid of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
with \\\bar\lambda = \rho\mu\\) staffed by each rule and evaluated
exactly; printed in the layouts of the paper's tables.

## Usage

``` r
erlrel(
  mu,
  rho,
  ra = 1,
  plen = 1,
  tgt = 0.2,
  rules = NULL,
  lag = "emw",
  mx = "grid",
  cyc = 24,
  nrec = 288,
  nint = 48
)

# S3 method for class 'erlrel'
print(x, what = c("n110", "win", "meas"), rule = NULL, ...)

# S3 method for class 'erlrel'
summary(object, ...)
```

## Arguments

- mu, rho:

  The service rates and the sizes \\\rho = \bar\lambda/\mu\\: numbers
  above 0.

- ra, plen, tgt:

  The relative amplitudes (in (0, 1\]), planning periods and targets (in
  (0, 1)) of the grid. Defaults `ra = 1`, `plen = 1`, `tgt = 0.2`.

- rules:

  `NULL` (the paper's six: `"savg"`, `"smax"`, `"smix"`, `"lavg"`,
  `"lmax"`, `"lmix"`) or names among those and `"spha"`, `"lspha"`,
  `"mavg"`, `"mmax"`.

- lag:

  `"emw"` (the default), `"mu"` or the lag: one number from 0 to `cyc`.

- mx:

  `"grid"` (the default) or `"exact"`: the largest rate of a window over
  the record points or exactly.

- cyc:

  The cycle length: one number above 0. Default `24`.

- nrec:

  The record points of the cycle: one whole number from 2 to \\10^5\\.
  Default `288`.

- nint:

  The intervals of the error count: one whole number. Default `48`.

- x:

  A result of `erlrel()`.

- what:

  `"n110"` (the default), `"win"` or `"meas"`.

- rule:

  The rule shown by `"n110"` and `"meas"`: `NULL` (the first) or its
  name.

- ...:

  Not used.

- object:

  A result of `erlrel()`.

## Value

A list of class `erlrel`: `tab` (a row per scenario and rule: `ra`,
`plen`, `tgt`, `rho`, `mu`, `rule`, `n110`, `nab`, `avg`, `wavg`,
`pmax`, `pimax`, `shrs`), `win` (a row per scenario, `win` the code or
-1 without the six rules), `main` (`rule`, `par`, `val`, `n`, `nun`),
`two` (`rule`, `p1`, `v1`, `p2`, `v2`, `n`, `nun`), `cyc`.

## Tables

`print(x, what = "n110")` gives, for one rule, the number of intervals
above 110 per cent of the target (the paper's Tables 2, 6 and 7: rows
\\R_A\\, \\PP\\, \\\tau\\; columns \\\rho\\, then \\\mu\\);
`what = "win"` the codes of the winning rule (Table 9, see
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md));
`what = "meas"` the four measures of the paper's Table 5 (24-hour
average, largest at the record points, largest interval mean, intervals
above 110 per cent; rows \\\mu\\, columns \\\rho\\) for the first
\\R_A\\, \\PP\\ and \\\tau\\.
[`summary()`](https://rdrr.io/r/base/summary.html) gives the counts of
unreliable scenarios (`n110 > 0`) by each parameter (Table 3: `main`,
with the total and the per cent) and by pairs (Table 4: `two`). Table 1
is the grid itself.

## Cost

One
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
evaluation per scenario and rule; the paper's 1,296 scenarios times six
rules take hours, the work growing with \\\rho\\ (states) times
\\\rho\mu\\ (steps). The call refuses more than \\10^5\\ scenario-rules
and can be interrupted.

## References

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research*, 49(4), 549-564.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)
(tables 1 to 7 and 9).

## See also

[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md).

## Examples

``` r
r <- erlrel(mu = c(2, 4), rho = 2, ra = c(0.5, 1), plen = 2,
            tgt = 0.2, rules = "savg")
print(r, what = "n110")
#> Intervals above 110% of target, savg 
#>                     rho 2 mu 2 rho 2 mu 4
#> RA 0.5, PP 2, T 0.2 1          0         
#> RA 1, PP 2, T 0.2   5          4         
summary(r)$main
#>   rule  par val n nun pct
#> 1 savg   ra 0.5 2   1  50
#> 2 savg   ra 1.0 2   2 100
#> 3 savg plen 2.0 4   3  75
#> 4 savg  tgt 0.2 4   3  75
#> 5 savg  rho 2.0 4   3  75
#> 6 savg   mu 2.0 2   2 100
#> 7 savg   mu 4.0 2   1  50
```
