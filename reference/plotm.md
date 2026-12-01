# Plot methods for the package's results

Every result of the package that holds something to draw has a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method, on base
graphics only. No argument beyond the object is needed; every method
takes the same customisation: `main`, `col` or `pal`, and `...` passed
to the base-graphics call, with the session look set by
[`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).
Each method returns, invisibly, the data it drew (a data frame, or a
list of them), so the same picture can be drawn with any other tool.
Series that differ in colour also differ in line type or point shape,
and shaded cells carry their numbers, so no plot depends on colour
alone.

## Usage

``` r
# S3 method for class 'indgap'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'dualcont'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'commidx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'stdprev'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'ordcmp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'welprof'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'holbal'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'healchg'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'trchlthgap'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'cnscwb'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'cwbscr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'cntreg'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'dastd'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'grprr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'sirex'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'svymx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'mndla'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'thrtst'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'sarml'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'spcure'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'mtrbnd'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'pbbnd'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'dkfig'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'smdbal'
plot(
  x,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL,
  type = c("dots", "hist"),
  data = NULL
)

# S3 method for class 'jmono'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'relchk'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'dissix'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'didfe'
plot(x, ..., main = NULL, col = NULL, pal = NULL, type = "dots")

# S3 method for class 'evtst'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'stgdid'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'synthc'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'sdidx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'wcbx'
plot(x, ..., main = NULL, col = NULL, pal = NULL, type = "hist")

# S3 method for class 'trndrr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'stkflw'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'dktflw'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'jpipe'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'hsper'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'yoypx'
plot(x, ..., main = NULL, col = NULL, pal = NULL, what = "pctchg")

# S3 method for class 'cumrsk'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'crcar'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'gbtrj'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'agemix'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'apcie'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'kmrec'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'lftab'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'lnroc'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'lnkpr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'cconc'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'crossk'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'bandx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'jdgiv'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'xcser'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'hwkres'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'arwt'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'crsev'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'gmixlr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'pedlr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'hypq'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'lnsize'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'lostay'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'pinpl'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'mmshr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'rptvic'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'ctabx'
plot(x, ..., main = NULL, col = NULL, pal = NULL, type = c("res", "mosaic"))

# S3 method for class 'knxnr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'qdrtst'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'trnmat'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'zcomp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'kdsurf'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'prohs'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'sdbsim'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'bufas'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'cmpsc'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'ebshr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'ibench'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'kscan'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'xpimp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'xppdp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'xpale'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'xpcp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'xpshap'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'enpath'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x:

  A result of the package.

- ...:

  Passed to the base-graphics call that draws the frame.

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

- type:

  For `didfe` with its leave-one-out estimates: `"dots"` (each estimate
  with its interval) or `"hist"` (their histogram, with the estimate
  from every unit and a summary). For `wcbx(mthd = "perm")`: `"hist"` or
  `"density"`. For `smdbal`: `"dots"` (the differences) or `"hist"` (the
  densities by arm, with `data`). For `ctabx`: `"res"` (the residuals as
  shaded cells, the default) or `"mosaic"` (the mosaic display: the
  width of each row's strip is its share of the total, the height of
  each tile in it the column's share of the row, so each area is the
  cell's share \\n\_{ij}/n\\ less the gaps of 0.02; tiles shaded by the
  Pearson residual \\(n\_{ij} - E\_{ij}) / \sqrt{E\_{ij}}\\ in the bins
  beyond 2 and 4 either way, Friendly's (1994) shading, borders dashed
  where the residual is negative; empty rows and columns are left out
  and an empty cell is a dotted line; Friendly and Meyer 2016, section
  5.2).

- data:

  For `smdbal(type = "hist")`: a list of `x`, `d` and, if used, `w` and
  `ps`, as given to
  [`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md).

- what:

  For `yoypx`: `"pctchg"` (the percent change with its interval) or
  `"value"` (the values themselves over the periods).

## Value

Invisibly, the data drawn: a data frame, or for a method of several
panels a list of data frames. A result missing a part the plot needs is
refused.

## Details

What each method draws:

- Estimates with intervals, as a dot-and-interval (forest) chart:
  `cntreg` (rate ratios, log scale), `dastd`, `grprr`, `sirex`, `svymx`,
  `mndla`, `thrtst` (thresholds), `sarml` and `spcure` (coefficients),
  `mtrbnd` (bounds by treatment), `pbbnd` (bounds of published cells),
  `dkfig` (bounds on the dark figure), `didfe` (with its Goodman-Bacon
  comparisons and leave-one-out estimates when computed), `smdbal`
  (covariate balance), `jmono` (rates by judge), `relchk` (the readings
  of a table against the claim) and `dissix` (segregation indices).

- Effects by time since adoption: `evtst` and `stgdid`, before adoption
  in open circles and after in filled ones; `pal = "diverging"` draws
  them blue before and red after.

- The power of a design: `wcbx(mthd = "power")`, the power at each
  effect tried, with the power asked for and the minimum detectable
  effect marked. The permutations of `wcbx(mthd = "perm")`: the
  statistics of the draws, one panel per outcome, with the observed one
  in red and its p-value in the title.

- Paths over time: `synthc` and `sdidx` (treated against its synthetic
  comparison, as plain lines with a dotted line at the adoption;
  `type = "o"` adds a point mark on every period), `trndrr` (series and
  fitted trend), `stkflw` (population, person-days, average daily
  population and length of stay), `dktflw` (clearance rate and pending
  cases), `jpipe`, `hsper`, `yoypx` (percent change with its interval),
  `cumrsk`, `agemix`, `apcie`, `crcar` (the share of persons offending
  in each period and the share who have offended by it) and `gbtrj` (the
  fitted trajectory of each group as a line, the mean of the persons
  assigned to it at each time as points, the groups' shares in the key).

- Curves: `kmrec` and `lftab` (survival), `lnroc` (lineup ROC curves),
  `lnkpr` (the ROC of the linkage model), `cconc` (Lorenz curve),
  `crossk` (cross K function), `bandx` (the statistic against the top
  band's cap), `jdgiv` (sensitivity of the instrument), `xcser`
  (cross-correlations) and `hwkres` (time-rescaling residuals).

- Bars: `arwt`, `crsev`, `gmixlr` and `pedlr` (log10 likelihood ratio by
  locus), `hypq` (workload of each unit), `lnsize`, `lostay`, `mmshr`
  (stacked, hatched), `pinpl` and `rptvic` (observed against expected).

- Matrices and surfaces: `ctabx` (residuals), `knxnr` (Knox ratios),
  `qdrtst`, `trnmat`, `zcomp`, `kdsurf`, `prohs` (hot cells outlined)
  and `sdbsim`.

- Explanations of a prediction function and paths of a fit: `xpimp`
  (each column's importance, its range over the shuffles as the bar, and
  with `by` each group's in its own colour and shape), `xppdp` and
  `xpale` (the curve), `xpcp` (one profile per row), `xpshap` (each
  value with \\\pm 1.96\\ standard errors, one colour per row explained)
  and `enpath` (the coefficient paths against \\\log\lambda\\, and with
  folds the cross-validated loss with one standard error either side,
  `lmin` dashed and `l1se` dotted). `smdbal` with `type = "hist"` and
  `data = list(x =, d =, w =, ps =)`: one panel per covariate and one
  for the propensity, the density of each arm over shared bins
  (\\\sum\_{i \in a, b} w_i / (W_a h_b)\\, \\W_a\\ the arm's weight and
  \\h_b\\ the bin's width; the propensity unweighted).

- Points: `bufas` (distances to sites), `cmpsc` (segment positions),
  `ebshr` (raw against shrunk values), `ibench` (rate against benchmark)
  and `kscan` (clusters as circles).

- Indigenous health and wellbeing, each group's level with its interval
  and a star on an estimate the source flags: `indgap` and `trchlthgap`
  (ratio to the reference group, log scale), `dualcont` (wellness beside
  distress), `welprof` and `mhcont` (every indicator, by group),
  `healchg` (change between two periods), `holbal` (level and balance of
  the domains), `commidx`, `stdprev`, `ordcmp`, and `cnscwb` and
  `cwbscr` (the four components of a Community Well-Being score and the
  score).

## References

Friendly, M. (1994). Mosaic displays for multi-way contingency tables.
*Journal of the American Statistical Association*, 89(425), 190-200.
[doi:10.1080/01621459.1994.10476460](https://doi.org/10.1080/01621459.1994.10476460)

Friendly, M. and Meyer, D. (2016). *Discrete Data Analysis with R:
Visualization and Modeling Techniques for Categorical and Count Data*.
Chapman and Hall/CRC, Boca Raton. Chapter 5, section 5.2.
[doi:10.1201/b19022](https://doi.org/10.1201/b19022)

## Examples

``` r
d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
i <- match(d$town, LETTERS)
first <- rep(c(2019, 2021, NA), each = 4)
d$first <- first[i]
d$bylaw <- as.integer(!is.na(d$first) & d$year >= d$first)
d$rate <- 30 + i + 0.5 * (d$year - 2015) - 4 * d$bylaw + sin(seq_len(120))
plot(evtst(d$rate, d$town, d$year, d$first, leads = 3, lags = 3))

plot(didfe(d$rate, d$town, d$year, d$bylaw, bacon = TRUE, loo = TRUE))

plot(didfe(d$rate, d$town, d$year, d$bylaw, loo = TRUE), type = "hist")

plot(wcbx(d$rate, d$town, d$year, d$bylaw, mthd = "perm", reps = 99,
          seed = 1))

one <- d[d$town %in% c("A", "I", "J", "K", "L"), ]
plot(synthc(one$rate, one$town, one$year, one$first))

plot(grprr(c(a = 120, b = 95, c = 30), c(a = 6e4, b = 2.1e4, c = 1.5e4)))

plot(kmrec(c(3, 8, 8, 12, 20, 24), event = c(1, 1, 0, 1, 0, 1),
           grp = c("a", "a", "a", "b", "b", "b")))

plot(trnmat(c("N", "N", "E", "N", "W", "W", "E", "E"),
            c(1, 1, 1, 2, 2, 2, 3, 3), time = c(1, 2, 3, 1, 2, 3, 1, 2)))

set.seed(1)
plot(cconc(rpois(200, 2), nsim = 0))

p <- data.frame(id = rep(1:40, each = 5), time = rep(1:5, 40))
p$y <- rpois(200, ifelse(p$id <= 15, 0.3, 0.5 * p$time))
plot(gbtrj(p, "id", "y", k = 2, deg = 1))

plot(crcar(p, "id", "y"))
```
