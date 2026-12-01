# Forensic evidence and forensic accounting

Likelihood ratios for forensic comparisons, how well a system that
reports them is calibrated, the plots that show it, and the tests of
financial statements and ledgers.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Forensics

### Genotype match probability

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md):
The chance that an unrelated person from the same population shares a
DNA profile, locus by locus and overall. With `theta = 0` this is the
product rule (`p^2` for a homozygote, 2pq for a heterozygote). A
positive `theta` applies the Balding-Nichols correction for shared
ancestry. That never makes a homozygote match rarer than the product
rule says; it can make a heterozygote match rarer when both alleles are
common. See `proof("gtmp")`.

``` r

gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)
#> $locus
#>   locus   hom         mp
#> 1    D3 FALSE 0.07467851
#> 2   vWA  TRUE 0.06607071
#> 
#> $log10mp
#> [1] -2.306795
#> 
#> $log10lr
#> [1] 2.306795
# the alternative source a full sibling
gtmp(p = 0.1, hom = TRUE, theta = 0.03, rel = "sibling")$locus
#>   locus  hom        mp
#> 1     1 TRUE 0.3329362
# two subpopulations, 70 and 30 percent
gtmp(p = cbind(a = c(0.1, 0.2), b = c(0.3, 0.1)),
     q = cbind(c(0.2, NA), c(0.1, NA)), hom = c(FALSE, TRUE),
     w = c(a = 0.7, b = 0.3))$sub
#>   sub   w   log10mp      post
#> 1   a 0.7 -2.795880 0.8615385
#> 2   b 0.3 -3.221849 0.1384615
```

### Posterior probability from a likelihood ratio

[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md):
Turns a likelihood ratio into the probability of the first hypothesis,
which needs a prior. A large ratio with a small prior can still leave
that probability low; reading the ratio as the probability is the
prosecutor’s fallacy. See `proof("lrpost")`.

``` r

lrpost(lr = 1e6, prior = 1 / 5e6)
#> [1] 0.1666667
```

### Log-likelihood-ratio cost

[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md):
Scores a set of likelihood ratios against the truth. Ratios from
same-source comparisons should be large and ratios from different-source
comparisons small. The cost is 1 for a system that always answers 1. It
is above 0 for any set of ratios, and tends to 0 as the ratios of a
system that separates the two kinds perfectly grow without bound. See
`proof("cllr")` and
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md).

``` r

cllr(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#> [1] 0.3008346
```

### Log-likelihood-ratio cost after recalibration

[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md):
Splits the cost of a set of likelihood ratios into `min`, their cost
after recalibration with the pool-adjacent-violators algorithm, which
keeps their order and gives each block of pooled ratios the value that
costs that block least, and `cal`, the rest (`cllr - min`). That `min`
is the least cost of every order-keeping recalibration, so that `cal` is
never negative, is not proved. A system can separate the two kinds of
comparison well and still report ratios that are too large or too small.
See `proof("cllrmin")` and `proof("lrcal")`.

``` r

cllrmin(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#>      cllr       min       cal 
#> 0.3008346 0.0000000 0.3008346
```

### Calibrated likelihood ratios

[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md):
Recalibrates a set of likelihood ratios against the truth with the
pool-adjacent-violators algorithm, keeping their order. The result can
hold 0 and `Inf`: the data never contradicted those ratios. See
`proof("lrcal")`.

``` r

lrcal(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#> $same
#> [1] Inf Inf Inf
#> 
#> $diff
#> [1] 0 0 0
```

### Tippett plot

[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md):
For each value on the axis, the share of same-source and of
different-source likelihood ratios above it. A good system keeps the
same-source curve high to the right of 0 and the different-source curve
low; where each crosses 0 shows the rate of misleading evidence.
[`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
records no theorem for this plot.

``` r

tipplt(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
```

![](forensics_files/figure-html/tipplt-1.png)

### Empirical cross-entropy plot

[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md):
The information a set of likelihood ratios still leaves missing, across
prior odds: for the ratios as reported, for the same ratios after
calibration, and for a system that always reports 1. Reported ratios
above the last curve do harm at that prior. At even prior odds the first
two curves pass through the values of
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md).
[`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
records no theorem for this plot.

``` r

eceplt(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
```

![](forensics_files/figure-html/eceplt-1.png)

### Mixture likelihood ratio

[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md):
The weight of a DNA mixture at one locus for one account of who
contributed against another. Each account names the alleles of the
mixture its known contributors do not explain and the number of unknown
contributors who must explain them. Peak heights, drop-out and
coancestry are not modelled. See `proof("mixlr")`.

``` r

# victim explains a and b; suspect would explain c and d
p <- c(a = 0.1, b = 0.2, c = 0.05, d = 0.15)
mixlr(p, np = character(0), xp = 0, nd = c("c", "d"), xd = 1)
#>      num      den       lr 
#>  1.00000  0.01500 66.66667
```

### Continuous DNA mixture likelihood ratio (gamma model)

[`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md):
The weight of a DNA mixture for one account of who contributed against
another, from the peak heights, not only from which alleles were seen.
Each account names the reference profiles it holds to be contributors
(`hp`, the prosecution’s, usually the person of interest and any
undisputed contributor; `hd`, the defence’s); the rest of the `nc`
contributors are unknown people whose genotypes are summed over. The
model’s parameters are fitted by maximum likelihood under each account
separately and the ratio of the two maxima reported, marker by marker
and over all markers.

``` r

# a two-person mixture at two markers: is S a contributor, with the
# victim V, or are V and an unknown person?
peaks <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                    allele = c(14, 15, 16, 17, 16, 17, 18),
                    height = c(1210, 380, 1150, 420, 1400, 1960, 610))
freq <- data.frame(locus = rep(c("D3", "vWA"), c(5, 5)),
                   allele = c(13, 14, 15, 16, 17, 15, 16, 17, 18, 19),
                   freq = c(0.05, 0.1, 0.25, 0.25, 0.2,
                            0.1, 0.2, 0.3, 0.2, 0.1))
ref <- data.frame(id = rep(c("V", "S"), each = 2),
                  locus = rep(c("D3", "vWA"), 2),
                  a1 = c(14, 16, 15, 17), a2 = c(16, 17, 17, 18))
gmixlr(peaks, freq, ref, hp = c("V", "S"), nc = 2, hd = "V")
#> gmixlr: 2 markers; log10 LR 1.920759, LR 83.32179
#>  hyp    loglik       mu      omega beta xi conv iter
#>   hp -43.35714 1782.500 0.09470922   NA NA TRUE    9
#>   hd -47.77985 1782.483 0.09471434   NA NA TRUE   12
#> mixture proportions:
#>  hyp who         m
#>   hp   V 0.7287494
#>   hp   S 0.2712506
#>   hd   V 0.7287524
#>   hd  U1 0.2712476
```

``` r

res <- gmixlr(peaks, freq, ref, hp = c("V", "S"), nc = 2, hd = "V")
plot(res)
```

![](forensics_files/figure-html/gmixlr-plot-1.png)

### Kinship index

[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md):
The weight of two DNA profiles for a stated relationship against no
relationship, locus by locus and overall. Loci are taken as independent;
there is no allowance for mutation; coancestry enters through `theta`.
See `proof("kinidx")`.

``` r

kinidx(g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2), rel = "sibling")
#> $locus
#>   locus   idx
#> 1     1 8.375
#> 
#> $log10idx
#> [1] 0.9229848
#> 
#> $post
#> [1] 0.8933333
kinidx(g1 = c(12, 14), g2 = c(12, 15), freq = c(0.1, 0.2), rel = "half",
       theta = 0.03)$locus
#>   locus      idx
#> 1     1 1.543307
```

### Paternity index

[`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md):
The weight of the DNA evidence that an alleged father is the father of a
child, against an unrelated man, locus by locus and overall. With the
mother’s genotype the index uses the allele the child must have received
from the father; without it the index is the parent-child
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md).
Without `mu` there is no allowance for mutation, so one inconsistent
locus gives an index of 0; with `mu` such a locus gets the index of a
single mutation (below). See `proof("patidx")`.

``` r

patidx(child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2),
       mother = c(12, 12))
#> $locus
#>   locus idx
#> 1     1 2.5
#> 
#> $log10idx
#> [1] 0.39794
#> 
#> $post
#> [1] 0.7142857
patidx(child = c(12, 12), father = c(12, 12), freq = c(0.1, 0.1),
       mother = c(12, 12), theta = 0.03)$locus
#>   locus      idx
#> 1     1 5.023041
# an apparent one-step paternal mutation, rate 0.002
patidx(child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2),
       mother = c(12, 12), mu = 0.002)$locus
#>   locus     idx
#> 1     1 0.00225
```

### Pedigree likelihood ratio

[`pedlr()`](https://rootcoder007.github.io/crimlab/reference/pedlr.md):
The weight of DNA profiles for one family tree against another: is this
child the son of that man, are these remains the missing brother of the
people who reported him missing, are two people full or half siblings.
Each tree is a table of people and their parents; people who are not
typed (a dead parent, a missing relative) are summed over. The
likelihood of the profiles is computed under each tree, marker by
marker, and the ratio reported with its base-10 logarithm, the product
over independent markers.

``` r

# is AF the father of C? The mother M is typed too.
trio <- data.frame(id = c("AF", "M", "C"), fid = c(NA, NA, "AF"),
                   mid = c(NA, NA, "M"))
alt <- data.frame(id = c("AF", "M", "C", "X"), fid = c(NA, NA, "X", NA),
                  mid = c(NA, NA, "M", NA))
geno <- data.frame(id = rep(c("AF", "M", "C"), 2),
                   locus = rep(c("D3", "vWA"), each = 3),
                   a1 = c(14, 15, 15, 16, 17, 17),
                   a2 = c(16, 17, 16, 18, 17, 19))
freq <- data.frame(locus = rep(c("D3", "vWA"), c(4, 4)),
                   allele = c(14, 15, 16, 17, 16, 17, 18, 19),
                   freq = c(0.1, 0.25, 0.25, 0.2, 0.2, 0.3, 0.2, 0.1))
pedlr(trio, geno, freq, alt)
#> pedlr: 2 markers, mutation model none
#>  locus       l1        l2 lr
#>     D3 -2.90309 -3.204120  2
#>    vWA     -Inf -3.142668  0
#> log10 LR -Inf; LR 0
# the child's vWA allele 19 cannot come from AF without a mutation
pedlr(trio, geno, freq, alt, mut = "equal", rate = 0.002)
#> pedlr: 2 markers, mutation model equal
#>  locus        l1        l2          lr
#>     D3 -2.904393 -3.204554 1.996002003
#>    vWA -5.444349 -3.141802 0.004982566
#> log10 LR -2.002386; LR 0.009945212
```

``` r

res <- pedlr(trio, geno, freq, alt, mut = "equal", rate = 0.002)
plot(res)
```

![](forensics_files/figure-html/pedlr-plot-1.png)

### Database search

[`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md):
What a match found by trawling a database is worth. `np` is the bound of
the second National Research Council report: the match probability times
the number of profiles searched. `any` is the exact chance of at least
one chance match among that many unrelated profiles, never above `np`.
`post` takes the other view (Balding and Donnelly): everyone else in the
database was excluded, so among `pop` possible sources with equal prior
the matching person’s probability of being the source goes up, not down.
See `proof("dbsrch")`.

``` r

dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
#>           np          any         post          lrs          lrd          fac 
#> 5.000000e-03 4.987521e-03 9.756098e-01 1.200000e+09 2.000000e+02 1.666667e-07 
#>         pair 
#> 1.000000e+00
# a prior from other evidence; a database of 100000 profiles
dbsrch(mp = 1e-9, n = 1e5, prior = 1e-6, delta = 0.3)
#>           np          any         post          lrs          lrd          fac 
#> 1.000000e-04 9.999500e-05 9.993005e-01 1.428570e+09 3.333333e+03 2.333336e-06 
#>         pair 
#> 9.932628e-01
```

### Likelihood ratio of measured evidence

[`preslr()`](https://rootcoder007.github.io/crimlab/reference/preslr.md):
Weighs measurements (a tissue density, a pXRF calcium level, a marker of
antemortem ingestion) under two competing hypotheses, each a normal
model of what the measurement would be: the likelihood ratio is the
probability of the evidence under H1 over that under H2. Its verbal band
follows the usual forensic scale on \|log10 LR\|: 0 none, up to 1 weak,
2 moderate, 3 moderately strong, 4 strong, 6 very strong, above
extremely strong support. The ratio measures support, not the
probability that a hypothesis is true.

``` r

preslr(c(1.9, 2.3, 2.1), m1 = 2, s1 = 0.3, m2 = 1, s2 = 0.4)
#> $ll1
#> [1] 0.2439917
#> 
#> $ll2
#> [1] -11.60169
#> 
#> $llr
#> [1] 11.84569
#> 
#> $lr
#> [1] 139481.2
#> 
#> $l10
#> [1] 5.144516
#> 
#> $verbal
#> [1] "very strong support for H1"
```

### Two-level model for multivariate trace evidence

[`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md),
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md):
[`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
estimates the background of the two-level normal model of Aitken and
Lucy (2004) from a reference collection, `x_ij = theta_i + e_ij`, items
`theta_i ~ N(mu, C)` and measurements within an item `e_ij ~ N(0, U)`:
the overall mean, the pooled within-item covariance and the ANOVA
between-item covariance (unbiased for any pattern of replication).
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
gives the likelihood ratio of same source against different sources for
two items (a control and a recovered fragment, say) from their mean
vectors, computed in logarithms from Cholesky factors so that atypical
or distant items give a finite value.

``` r

set.seed(1)
th <- matrix(rnorm(20, 10, 2), 10, 2)
x <- th[rep(1:10, each = 3), ] + matrix(rnorm(60, 0, 0.2), 30, 2)
bg <- tlvc(x, rep(1:10, each = 3))
tlvlr(th[1, ], th[1, ] + 0.05, 3, 3, bg)
#>       ln    log10 
#> 5.978629 2.596485
tlvlr(th[1, ], th[2, ], 3, 3, bg)
#>        ln     log10 
#> -387.3127 -168.2078
```

### Scott-Knott grouping of measurements

[`skp()`](https://rootcoder007.github.io/crimlab/reference/skp.md):
Splits sorted measurements into groups that differ (Scott and Knott
1974) when the variance of one measurement is known, as in the forensic
glass version of Triggs, Curran, Buckleton and Walsh (1997): a segment
is split at the cut with the largest between-groups sum of squares when
that is significant at `alpha`, judged against `nsim` simulated samples
of independent normal values with the known variance (a test of exact
size under that null).

``` r

set.seed(1)
x <- c(rnorm(5, 1.5180, 4e-5), rnorm(5, 1.5195, 4e-5))
skp(x, s2 = 4e-5^2, nsim = 199, seed = 1)
#>  [1] 1 1 1 1 1 2 2 2 2 2
```

### Glass fragments recovered under transfer and persistence

[`tfrp()`](https://rootcoder007.github.io/crimlab/reference/tfrp.md):
The probability of recovering 0, 1, … fragments of glass from a suspect
under the transfer, persistence and recovery model of Curran, Triggs,
Buckleton, Walsh and Hicks (1998), with uncertain parameters averaged
over: the transfer amount and the distance deterministically (by
quadrature), the time since the offence exactly, and the loss and
recovery rates by `nsim` Monte Carlo draws (exactly when every rate is
fixed).

``` r

par <- c(80, 50, 0.5, 0.05, 0.8, 0.9, 0.1, 0.2, 0.4, 0.6, 0.05, 0.1,
         0.5, 0.7, 1, 1, 0.5)
tfrp(par, ymax = 10, nsim = 100, seed = 1)$prob
#>     y          p           se
#> 1   0 0.10287150 0.0010164458
#> 2   1 0.06268975 0.0006369714
#> 3   2 0.05098681 0.0005238537
#> 4   3 0.04475979 0.0004628842
#> 5   4 0.04070553 0.0004220358
#> 6   5 0.03776832 0.0003907530
#> 7   6 0.03548773 0.0003643062
#> 8   7 0.03362473 0.0003402004
#> 9   8 0.03204053 0.0003169996
#> 10  9 0.03064810 0.0002938519
#> 11 10 0.02938989 0.0002702679
```

### Lowess smoothing

[`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md):
Robust locally weighted regression (Cleveland 1979) with the conventions
of the classic implementation, so that the fit equals that of
[`stats::lowess()`](https://rdrr.io/r/stats/lowess.html); the fitted
values come back in the order of the input, not sorted.

``` r

lwss(c(3, 1, 2, 5, 4), c(2, 1, 3, 6, 4))
#> [1] 2 1 3 6 4
```

### The Chumbley score for two tool-mark profiles

[`chmb()`](https://rootcoder007.github.io/crimlab/reference/chmb.md):
Compares two striated tool-mark profiles by the deterministic Chumbley
score (Chumbley et al. 2010; Hadler and Morris 2018): each profile is
trimmed and detrended by its lowess smooth, the pair of windows of
`wopt` points with the largest correlation fixes the shift, and windows
of `wval` points at that shift are compared with windows at other shifts
by a standardised Wilcoxon rank-sum statistic. The validation windows
are stepped by `wval` from the best pair as the authors’ own
implementation steps them (toolmaRk 0.0.2, `chumbley_non_random()`,
whose values this function reproduces): with windows numbered from 1 to
nr by their start, a step backward is taken while the next start is at
least 1, a step forward while it is below nr, so the window flush with
the end of a profile is never used while the one flush with its start
is. Hadler and Morris (2018, p. 851) fix only steps of `wval` from the
best pair with no pixel shared between windows; which boundary windows
are used is not stated there. The asymmetry is that of the reference
software and is kept.

``` r

set.seed(1)
m <- cumsum(rnorm(700))
a <- m[1:600] + rnorm(600, sd = 0.2)
b <- m[51:650] + rnorm(600, sd = 0.2)
chmb(a, b, wopt = 120, wval = 30)
#>        nsame        ndiff            u            p 
#> 13.000000000  4.000000000  2.943920289  0.001620417
```

### Congruent matching profile segments (CMPS) of two bullet signatures

[`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md):
How many pieces of one land engraved area’s signature line up, at one
common shift, with another’s: the CMPS score of Chen et al. (2019), the
count of congruent matching profile segments, with its share of the
segments. A high score points to the same barrel, a low one to different
barrels; no threshold is implied, since the scores of same- and
different-source pairs depend on the data and the settings (Ju and
Hofmann 2022).

``` r

set.seed(1)
a <- cumsum(rnorm(600, sd = 0.5)) + sin(seq_len(600) / 9)
b <- a[31:600] + rnorm(570, sd = 0.1)
cmpsc(a, b)
#> cmpsc: 11 of 12 segments congruent (0.9166667) at lag -30
cmpsc(a, cumsum(rnorm(570, sd = 0.5)))$score
#> [1] 2
```

``` r

res <- cmpsc(a, b)
plot(res)
```

![](forensics_files/figure-html/cmpsc-plot-1.png)

### Likelihood ratio of a reported match with a laboratory error rate

[`lrfpp()`](https://rootcoder007.github.io/crimlab/reference/lrfpp.md):
The weight of a reported DNA match when the laboratory can report a
match that is not there (a false positive, from contamination, a sample
switch or a misreading) and can miss one that is (a false negative). A
false positive probability far above the match probability caps the
ratio near its reciprocal, whatever the match probability: with a match
probability of one in a billion and a false positive probability of one
in a thousand the ratio is about 1000, not a billion.

``` r

lrfpp(m = 1e-9, f = c(0, 1e-4, 1e-3))
#>       m     f fn          lr  log10lr
#> 1 1e-09 0e+00  0 1.00000e+09 9.000000
#> 2 1e-09 1e-04  0 9.99990e+03 3.999996
#> 3 1e-09 1e-03  0 9.99999e+02 3.000000
```

### Match probability of a Y-STR or mitochondrial haplotype

[`hapmp()`](https://rootcoder007.github.io/crimlab/reference/hapmp.md):
The chance that an unrelated man (Y chromosome) or person (mitochondrial
DNA) of the same population carries a haplotype seen in the person of
interest, from how often it appears in a database, with the coancestry
correction of Balding and Nichols. Lineage markers are inherited whole,
so loci are not multiplied: the haplotype is counted as one type.

``` r

hapmp(x = 0, n = 2e5, theta = 1e-5, mthd = "cp")
#>   x     n           pi          mp       lr  log10lr
#> 1 0 2e+05 1.497855e-05 2.49784e-05 40034.59 4.602435
hapmp(x = c(0, 3), n = 2e5)
#>   x     n           pi           mp        lr  log10lr
#> 1 0 2e+05 4.999975e-06 4.999975e-06 200001.00 5.301032
#> 2 3 2e+05 1.999990e-05 1.999990e-05  50000.25 4.698972
```

### Sampling uncertainty of a profile match probability

[`alfreq()`](https://rootcoder007.github.io/crimlab/reference/alfreq.md):
How much a profile’s match probability could change because the allele
frequencies come from a database of limited size: the frequencies are
given the Dirichlet posterior of the database counts, the match
probability is computed for draws from it, and an upper quantile of the
draws gives a lower bound on the likelihood ratio (the approach Weir
2020, section 11.2, attributes to Beecham and Weir 2011, and Dawid and
Mortera 2020, section 8.7.1, describe as a Dirichlet posterior).

``` r

prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
cnt <- data.frame(locus = "L", allele = c("a", "b", "c"),
                  n = c(20, 40, 140))
alfreq(prof, cnt, nsim = 2000, seed = 7)[c("mp", "up", "log10lo")]
#> $mp
#> [1] 0.04
#> 
#> $up
#> [1] 0.06548115
#> 
#> $log10lo
#> [1] 1.183884
```

### Exact test of Hardy-Weinberg proportions

[`hwex()`](https://rootcoder007.github.io/crimlab/reference/hwex.md):
Tests, marker by marker, whether the genotypes of a sample (an allele
frequency database, say) are in Hardy-Weinberg proportions, by the exact
conditional test given the allele counts: exactly for two alleles, by
permutation of the alleles for more. A database is checked this way
before its frequencies are multiplied into match probabilities (Weir
2020, section 11.3.1); a small p-value says the genotypes are not
independent pairs of alleles, through population structure, typing error
(allele drop-out, null alleles) or chance among many markers.

``` r

g <- data.frame(locus = "A", a1 = c("a", rep("a", 8), "b"),
                a2 = c("a", rep("b", 8), "b"))
hwex(g)
#> $tab
#>   locus  n nall het ehet         p se  mthd
#> 1     A 10    2   8    5 0.1998095  0 exact
#> 
#> $seed
#> [1] 1850543082
```

### Allele-matching estimates of population structure and kinship

[`betaw()`](https://rootcoder007.github.io/crimlab/reference/betaw.md):
Estimates the coancestry theta of the sampling formula from allele
counts of several populations, as the population-specific beta_i and
their average beta_W (Weir 2020, section 12.2.1; Goudet, Kay and Weir
2018), or the kinship of every pair of people from SNP allele dosages
(section 12.2.3; Weir and Goudet 2017). Both measure relationship
relative to the average pair of the reference set, so they can be
negative.

``` r

cnt <- data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
                  allele = c("a", "b", "a", "b"), n = c(50, 50, 90, 10))
betaw(cnt)
#> $pop
#>   pop        beta
#> 1  P1 -0.01010101
#> 2  P2  0.63636364
#> 
#> $betaw
#> [1] 0.3131313
#> 
#> $locus
#>   locus  mb
#> 1     L 0.5
```

### Semi-continuous DNA mixture likelihood ratio (drop-out and drop-in)

[`semilr()`](https://rootcoder007.github.io/crimlab/reference/semilr.md):
The weight of a DNA profile, possibly a mixture of low template, for one
account of its contributors against another, from which alleles were
seen, allowing alleles of a contributor to drop out and foreign alleles
to drop in: the semi-continuous model (Gill et al. 2006; Gill and Haned
2013) that Weir (2020, section 11.4.1) describes. Peak heights are not
used
([`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md)
uses them); with no drop-out and no drop-in the ratio is that of
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md).

``` r

# one marker: the suspect is ab, only a is seen
alle <- data.frame(locus = "L", allele = "a")
freq <- data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2))
ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "b")
semilr(alle, freq, ref, hp = "S", nc = 1, d = 0.3, pc = 0.05)
#> $lr
#> [1] 4.441278
#> 
#> $log10lr
#> [1] 0.647508
#> 
#> $locus
#>   locus     lp        ld  log10lr
#> 1     L 0.1995 0.0449195 0.647508
```

### Posterior on the number of contributors to a DNA mixture

[`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md):
The probability of each number of unknown contributors to a mixture,
from the alleles seen at every marker, given the profiles of any
contributors taken as known, under the model of
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md):
every allele of every contributor is seen, nothing else is, people are
unrelated and markers independent. The number of contributors is
otherwise an assumption of every mixture ratio; this shows how far the
alleles alone constrain it (Dawid and Mortera 2020, section 8.6.1).

``` r

mix <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                  allele = c(14, 15, 16, 17, 16, 17, 18))
freq <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                   allele = c(14, 15, 16, 17, 16, 17, 18),
                   freq = c(0.1, 0.25, 0.25, 0.2, 0.2, 0.3, 0.2))
ncpost(mix, freq)
#>   x nc  log10lik      post
#> 1 1  1      -Inf 0.0000000
#> 2 2  2 -2.519418 0.2205569
#> 3 3  3 -2.184870 0.4765062
#> 4 4  4 -2.381587 0.3029370
```

### Non-contributor test of a mixture likelihood ratio

[`ncntst()`](https://rootcoder007.github.io/crimlab/reference/ncntst.md):
How often an unrelated person who did not contribute to a DNA mixture
would get a likelihood ratio at least as large as the person of
interest’s: the person of interest is replaced by people drawn from the
population, and the share whose ratio reaches the observed one is the
tail probability P(LR \>= LR_POI \| Hd) (Gill and Haned 2013; Weir 2020,
section 11.2; Kaye 2020, section 10.3.3). Under the model of
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md)
the distribution is computed exactly when it is small enough, by
simulation otherwise.

``` r

mix <- data.frame(locus = "L", allele = c("a", "b", "c", "d"))
freq <- data.frame(locus = "L", allele = c("a", "b", "c", "d"),
                   freq = c(0.1, 0.2, 0.05, 0.15))
ref <- data.frame(id = c("V", "S"), locus = "L", a1 = c("a", "c"),
                  a2 = c("b", "d"))
ncntst(mix, freq, ref, poi = "S", known = "V", xp = 0, xd = 1)
#> $lr
#> [1] 66.66667
#> 
#> $log10lr
#> [1] 1.823909
#> 
#> $p
#> [1] 0.015
#> 
#> $lo
#> [1] 0.015
#> 
#> $hi
#> [1] 0.015
#> 
#> $bound
#> [1] 0.015
#> 
#> $mean
#> [1] 1
#> 
#> $mthd
#> [1] "exact"
#> 
#> $nsim
#> [1] 0
#> 
#> $seed
#> NULL
#> 
#> $locus
#>   locus       lr mean
#> 1     L 66.66667    1
```

### Screen unidentified remains against relatives’ reference profiles

[`dviscr()`](https://rootcoder007.github.io/crimlab/reference/dviscr.md):
For disaster victim identification, missing-person work or familial
searching: every profile of `rem` (remains, or a crime-scene profile) is
compared with every reference profile, each reference standing in a
stated relationship to the person sought (the person’s own sample, a
parent, a full or half sibling, a cousin), and the pairs are ranked by
the kinship index of that relationship against no relationship (Weir
2020, sections 12.2.2.3 and 12.3; Brenner and Weir 2003). Each index is
that of
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
at the markers both profiles have.

``` r

freq <- data.frame(locus = rep(c("L", "M"), each = 3),
                   allele = c("a", "b", "c", "x", "y", "z"),
                   freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
rem <- data.frame(id = rep(c("R1", "R2"), each = 2), locus = c("L", "M"),
                  a1 = c("a", "x", "b", "z"), a2 = c("b", "y", "c", "z"))
refs <- data.frame(id = rep(c("F1", "F2"), each = 2), locus = c("L", "M"),
                   a1 = c("a", "x", "c", "y"), a2 = c("c", "x", "c", "z"))
dviscr(rem, refs, freq, rel = c(F1 = "parent", F2 = "sibling"))
#>   rem ref     rel nloc    log10lr        lr  nfp
#> 1  R1  F1  parent    2  0.7958800 6.2500000 0.64
#> 2  R2  F2 sibling    2 -0.3010300 0.5000000 4.00
#> 3  R1  F2 sibling    2 -0.7781513 0.1666667 4.00
#> 4  R2  F1  parent    2       -Inf 0.0000000 4.00
```

### Specific-source likelihood ratio of a normal measurement

[`sslr()`](https://rootcoder007.github.io/crimlab/reference/sslr.md):
The weight of a trace measurement (a fingerprint feature vector, a glass
refractive index, an elemental profile) for “the trace comes from this
known source” against “it comes from another source of the population”,
when the known source is measured by control replicates and sources and
measurements are normal. Unlike the common-source ratio of
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md),
the known source is fixed, not a random member of the population.

``` r

sslr(eu = 9.5, es = c(9.2, 8.8, 9.1), mu = 10, cb = 10, cu = 2, cs = 1)
#> $lr
#> [1] 2.187052
#> 
#> $log10lr
#> [1] 0.3398591
#> 
#> $ln0
#> [1] -1.389254
#> 
#> $ln1
#> [1] -2.171809
#> 
#> $m
#> [1] 3
```

### Likelihood ratios from comparison scores

[`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md):
Converts the scores of a comparison system (a fingerprint, bullet, voice
or glass comparison algorithm) into likelihood ratios, using the scores
of same-source and different-source pairs of a calibration set: by
logistic regression with equal priors, by two normal distributions with
a common variance (linear discriminant analysis), or by the ratio of two
kernel density estimates. A score alone has no evidential meaning; the
calibration set gives it one, and only for cases like those in the set.

``` r

set.seed(1)
s <- rnorm(40, 1)
d <- rnorm(60, -1)
scrlr(c(-1, 0, 1.5), s, d)$tab
#>      x        llr    log10lr          lr         lo         hi extrap
#> 1 -1.0 -2.3528030 -1.0218093  0.09510222 0.02822254  0.3204684  FALSE
#> 2  0.0 -0.2657058 -0.1153946  0.76666466 0.39784364  1.4774013  FALSE
#> 3  1.5  2.8649400  1.2442276 17.54799971 5.69854895 54.0369656  FALSE
scrlr(c(-1, 0, 1.5), s, d, "gauss")$tab
#>      x        llr    log10lr          lr         lo         hi extrap
#> 1 -1.0 -2.6768150 -1.1625260  0.06878188 0.02434498  0.1943295  FALSE
#> 2  0.0 -0.2567171 -0.1114908  0.77358701 0.49105434  1.2186775  FALSE
#> 3  1.5  3.3734296  1.4650619 29.17842639 9.10299218 93.5275511  FALSE
```

### Validation metrics of a set of likelihood ratios

[`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md):
The performance of a likelihood-ratio system on a validation set of
same-source and different-source comparisons, in the metrics of Ramos et
al. (2020): the log-likelihood-ratio cost and its split into
discrimination and calibration, the quadratic (Brier) score, the rates
of misleading evidence with exact intervals, the area under the ROC
curve with its DeLong interval, the equal error rate of the ROC convex
hull, the DET points, the observed rates of strong misleading evidence
beside the bound 1/k, and the calibrated ratio of each reported one. The
metrics describe the validation set; they speak to a case only as far as
the set resembles it.

``` r

r <- lrperf(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
r$stat
#>      cllr       min       cal     brier       auc     auclo     auchi       eer 
#> 0.4239265 0.2500000 0.1739265 0.1056345 0.9375000 0.7642620 1.0000000 0.1250000
r$rme
#>   kind n x rate          lo        hi
#> 1 same 4 1 0.25 0.006309463 0.8058796
#> 2 diff 4 1 0.25 0.006309463 0.8058796
```

### Error rates of a black-box study, with inconclusives

[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md):
The false positive and false negative rates of examiners’ conclusions on
pairs of known truth (fingerprints, firearms, handwriting, hair), under
the three ways of counting inconclusive conclusions that the literature
argues over, with exact two-sided intervals, the one-sided upper bound
PCAST (2016) asks for, the likelihood ratios of a positive and of a
negative conclusion (Kaye 2020, equation 10.1) with the intervals of
Simel et al. (1991), the likelihood ratio of every category of
conclusion, and, with examiners identified, intervals from resampling
examiners.

``` r

# the latent print responses of Ulery et al. (2011), value for ID
truth <- rep(c(TRUE, FALSE), c(3663 + 1856 + 450, 6 + 455 + 3622))
call <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
            c(3663, 1856, 450, 6, 455, 3622))
bbxerr(truth, call)$rate
#>   kind   x    n         est          lo          hi          up
#> 1  fpr   6 3628 0.001653804 0.000607151 0.003596133 0.003261539
#> 2  fnr 450 4113 0.109409190 0.100027836 0.119349294 0.117743222
bbxerr(truth, call, inc = "include")$lr
#>   kind          est          lo           hi  meth
#> 1  lr+ 629.19743676 282.8306952 1.399740e+03 simel
#> 2  lr-   0.07550046   0.0690816 8.251575e-02 simel
```

### Verbal equivalents of likelihood ratios

[`lrverb()`](https://rootcoder007.github.io/crimlab/reference/lrverb.md):
Puts each likelihood ratio into the band of a published verbal scale and
gives its words: the ENFSI (2015) scale, the scale of Nordgaard et
al. (2012) used by the Swedish National Forensic Centre, or the grades
of Jeffreys. A verbal scale is a convention for reporting a number; it
says nothing the number does not, and a band cannot be read back as a
number.

``` r

lrverb(c(0.002, 1, 50, 2e4, 1e7))
#>      lr  log10lr grade                     words favours
#> 1 2e-03 -2.69897    -3 moderately strong support  second
#> 2 1e+00  0.00000     0                no support neither
#> 3 5e+01  1.69897     2          moderate support   first
#> 4 2e+04  4.30103     5       very strong support   first
#> 5 1e+07  7.00000     6  extremely strong support   first
lrverb(c(0.002, 1, 50, 2e4, 1e7), "nordgaard")
#>      lr  log10lr grade                             words favours
#> 1 2e-03 -2.69897    -2                           support  second
#> 2 1e+00  0.00000     0 support neither one nor the other neither
#> 3 5e+01  1.69897     1            support to some extent   first
#> 4 2e+04  4.30103     3                    strong support   first
#> 5 1e+07  7.00000     4          extremely strong support   first
```

### Decision analysis for a likelihood ratio

[`lrdec()`](https://rootcoder007.github.io/crimlab/reference/lrdec.md):
Turns a likelihood ratio and a prior into the decision that maximises
expected utility among identification, inconclusive and exclusion, with
the utilities of Taroni, Bozza and Biedermann (2020) set by two
indifference probabilities, and, given a loss ratio, into the two-action
rule “identify when the posterior odds exceed the loss ratio” with the
smallest ratio that makes identification the better decision. The prior
and the utilities are the decision maker’s, not the scientist’s: the
function shows what follows from them.

``` r

lrdec(lr = c(10, 1e4, 1e7), prior = 1e-3)
#> $tab
#>      lr prior        post         eu1   eu2       eu3  dec
#> 1 1e+01 0.001 0.009910803 0.009910803 0.999 0.9999009 excl
#> 2 1e+04 0.001 0.909173561 0.909173561 0.999 0.9909083  inc
#> 3 1e+07 0.001 0.999900110 0.999900110 0.999 0.9900010   id
#> 
#> $cut
#>    lo    hi   mid 
#> 0.100 0.999    NA
lrdec(lr = 1e5, prior = 1e-3, rl = 100)$tab
#>         lr prior      post       eu1   eu2       eu3 dec lrmin  act
#> post 1e+05 0.001 0.9901088 0.9901088 0.999 0.9900989 inc 99900 TRUE
```

``` r

res <- lrdec(lr = c(10, 1e4, 1e7), prior = 1e-3)
plot(res)
```

![](forensics_files/figure-html/lrdec-plot-1.png)

### Bullet signatures: cross-correlation, distance and the sequence average maximum

[`blfeat()`](https://rootcoder007.github.io/crimlab/reference/blfeat.md):
Compares two bullet land signatures (striation heights along the land
engraved area, already extracted and detrended) by their largest
cross-correlation over relative shifts, the shift where it is reached
and the root-mean-square height difference there; and summarises a
land-by-land matrix of similarity scores between two bullets by its
sequence averages and their maximum, SAM (VanderPlas, Carriquiry,
Hofmann, Hamby and Tai 2020, sec. 16.5.1).

``` r

set.seed(1)
s <- cumsum(rnorm(300))
a <- s[21:280] + rnorm(260, 0, 0.3)
b <- s[31:290] + rnorm(260, 0, 0.3)
r <- blfeat(a, b)
r[c("ccf", "lag", "d")]
#> $ccf
#> [1] 0.9919406
#> 
#> $lag
#> [1] 10
#> 
#> $d
#> [1] 0.4455137
scr <- matrix(0.1, 6, 6)
scr[cbind(1:6, c(3:6, 1:2))] <- 0.8
blfeat(scr = scr)[c("sam", "kmax")]
#> $sam
#> [1] 0.8
#> 
#> $kmax
#> [1] 2
```

### Glass elemental comparison: match intervals, t intervals, Hotelling’s T2 and simulated match rates

[`glsmch()`](https://rootcoder007.github.io/crimlab/reference/glsmch.md):
Compares the elemental concentrations of a recovered glass fragment with
replicate measurements of a known source by the ASTM “mean plus or minus
n SD” match interval (E2330, E2927, E2926), by per-element two-sample t
intervals, or by Hotelling’s two-sample T^2 test; and, from a covariance
matrix of the log concentrations, simulates the rate at which the chosen
criterion declares a match when the true means differ by delta on the
log scale (Pan, Chen and Kafadar 2020, sec. 18.3-18.4; Pan and Kafadar
2018).

``` r

k <- rbind(c(30500, 2217, 206), c(30110, 2150, 194), c(30580, 2226, 208))
colnames(k) <- c("Mg", "Al", "Ti")
glsmch(k, c(30400, 2321, 240))
#> $tab
#>   elem       mean         sd         lo         hi     r   out
#> 1   Mg 30396.6667 251.462390 26749.0667 34044.2667 30400 FALSE
#> 2   Al  2197.6667  41.525093  1933.9467  2461.3867  2321 FALSE
#> 3   Ti   202.6667   7.571878   172.3792   232.9542   240  TRUE
#> 
#> $match
#> [1] FALSE
#> 
#> $t2
#> NULL
#> 
#> $rate
#> NULL
v <- diag(0.04^2, 3)
glsmch(k, c(30400, 2321, 240), log = TRUE,
       sim = list(v = v, delta = c(0, 0.1, 0.2), nsim = 500, seed = 1))
#> $tab
#>   elem      mean          sd        lo        hi         r   out
#> 1   Mg 10.322065 0.008290422 10.202065 10.442065 10.322198 FALSE
#> 2   Al  7.695032 0.018995034  7.575032  7.815032  7.749753 FALSE
#> 3   Ti  5.311091 0.037750950  5.160087  5.462095  5.480639  TRUE
#> 
#> $match
#> [1] FALSE
#> 
#> $t2
#> NULL
#> 
#> $rate
#>   delta  rate          se
#> 1   0.0 1.000 0.000000000
#> 2   0.1 0.616 0.021750586
#> 3   0.2 0.006 0.003453694
```

``` r

res <- glsmch(k, c(30400, 2321, 240), log = TRUE,
              sim = list(v = v, delta = c(0, 0.1, 0.2), nsim = 500, seed = 1))
plot(res)
```

![](forensics_files/figure-html/glsmch-plot-1.png)

### GMM-UBM score for forensic voice comparison

[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md):
Trains a Gaussian mixture model with diagonal covariances on feature
vectors pooled from a sample of the relevant population (the universal
background model, UBM) by the EM algorithm, adapts its means to the
known speaker’s feature vectors by maximum a posteriori (MAP)
adaptation, and scores the questioned recording by the mean over its
feature vectors of the log ratio of the two mixture densities (Morrison,
Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez 2020, sec. 20.4;
Reynolds, Quatieri and Dunn 2000).

``` r

set.seed(1)
bg <- rbind(matrix(rnorm(400, 0), 200), matrix(rnorm(400, 3), 200))
kn <- matrix(rnorm(60, 0.5), 30)
q <- matrix(rnorm(40, 0.5), 20)
gmmubm(bg, kn, q, g = 2, seed = 1)$score
#> [1] 0.1879086
```

### Insect age for a minimum post-mortem interval: degree hours and growth curves

[`adhpmi()`](https://rootcoder007.github.io/crimlab/reference/adhpmi.md):
Estimates how long before collection immature insects started
developing, from a temperature series at the scene: by accumulated
degree hours (ADH) against the user’s required ADH for the observed
stage (`method = "adh"`), or by reconstructing the expected larval
length under the varying temperatures from the user’s
constant-temperature growth curves and choosing the hatching time whose
expected length best fits the measured larvae (`method = "curve"`,
Pigoli, Hall and Aston 2020, sec. 19.3 and 19.6).

``` r

adhpmi(rep(16, 240), ldt = 1, req = c(1800, 3600))$start
#> [1] 120 240
tg <- seq(0, 200, by = 10)
cv <- cbind(pmin(tg / 10, 15), pmin(tg / 5, 15))
set.seed(1)
r <- adhpmi(rep(c(12, 18), each = 40), method = "curve", curv = cv,
            tc = c(10, 20), tg = tg, y = rnorm(10, 9, 0.5))
r$start
#> [1] 56
```

``` r

plot(r)
```

![](forensics_files/figure-html/adhpmi-plot-1.png)

### Bayesian inspection of a consignment

[`cnsamp()`](https://rootcoder007.github.io/crimlab/reference/cnsamp.md):
Decides, with a beta prior and a two-action loss, whether the proportion
of positive units (for example units holding an illegal drug) in a
seized consignment exceeds a threshold, from the number found positive
among the units inspected; gives the posterior probabilities of the two
propositions, the expected losses before and after the inspection, and
the number of units that must be inspected, all of them positive, for
the posterior probability of the exceedance to reach a stated level.

``` r

cnsamp(0, 0, loss = c(1e5, 1e5))
#> $prior
#>   h1   h2 
#> 0.95 0.05 
#> 
#> $post
#>   h1   h2 
#> 0.95 0.05 
#> 
#> $el0
#>    d1    d2 
#>  5000 95000 
#> 
#> $el
#>    d1    d2 
#>  5000 95000 
#> 
#> $dec0
#> [1] "d1"
#> 
#> $dec
#> [1] "d1"
#> 
#> $evpi
#> [1] 5000
#> 
#> $vsi
#> [1] 0
#> 
#> $nreq
#> [1] 58
cnsamp(0, 0, a = 3, b = 0.3, loss = c(1e5, 1e5))
#> $prior
#>        h1        h2 
#> 0.4052458 0.5947542 
#> 
#> $post
#>        h1        h2 
#> 0.4052458 0.5947542 
#> 
#> $el0
#>       d1       d2 
#> 59475.42 40524.58 
#> 
#> $el
#>       d1       d2 
#> 59475.42 40524.58 
#> 
#> $dec0
#> [1] "d2"
#> 
#> $dec
#> [1] "d2"
#> 
#> $evpi
#> [1] 40524.58
#> 
#> $vsi
#> [1] 0
#> 
#> $nreq
#> [1] 25
cnsamp(z = 20, n = 20, nc = 200)
#> $prior
#>         h1         h2 
#> 0.95024876 0.04975124 
#> 
#> $post
#>        h1        h2 
#> 0.3228702 0.6771298 
#> 
#> $el0
#>         d1         d2 
#> 0.04975124 0.95024876 
#> 
#> $el
#>        d1        d2 
#> 0.6771298 0.3228702 
#> 
#> $dec0
#> [1] "d1"
#> 
#> $dec
#> [1] "d2"
#> 
#> $evpi
#> [1] 0.3228702
#> 
#> $vsi
#> [1] -0.2731189
#> 
#> $nreq
#> [1] 50
```

### Probability that an eyewitness identification is accurate

[`ewacc()`](https://rootcoder007.github.io/crimlab/reference/ewacc.md):
Estimates, by maximum likelihood from whether each witness chose someone
in a lineup, the probability theta that the lineups held the culprit,
and from it each witness’s probability of an accurate decision, given
each witness’s classifier probabilities of choosing the target and of
not choosing when the target is absent (Liu, Kafadar, Garrett and Yaffe
2020, sec. 21.7).

``` r

ewacc(x = rep(c(TRUE, FALSE), 50), p1 = 0.6, p2 = 0.1, a1 = 0.7)
#> $theta
#> [1] 0.5
#> 
#> $se
#> [1] 0.125
#> 
#> $ci
#>        lo        hi 
#> 0.2573386 0.7426614 
#> 
#> $acc
#>   [1] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [17] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [33] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [49] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [65] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [81] 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65 0.65
#>  [97] 0.65 0.65 0.65 0.65
#> 
#> $loglik
#> [1] -69.31472
#> 
#> $n
#> [1] 100
```

### Meta-analysis of sensitivity and specificity

[`dtamet()`](https://rootcoder007.github.io/crimlab/reference/dtamet.md):
Pools the sensitivity and specificity of a diagnostic or identification
procedure over several studies: by the logit-normal bivariate
random-effects model (Reitsma et al. 2005; Chu and Cole 2006), fitted by
maximum likelihood with adaptive Gauss-Hermite quadrature, or by the
fixed-effect nonparametric estimator of Zapf et al. (2015) with its
study-level sandwich covariance (Liu, Kafadar, Garrett and Yaffe 2020,
sec. 21.4). In eyewitness research sensitivity is the hit rate and
specificity one minus the false-alarm rate.

``` r

tp <- c(46, 23, 73, 59, 67, 29, 30, 58)
fn <- c(16, 9, 13, 12, 9, 16, 20, 14)
tn <- c(79, 66, 82, 85, 79, 49, 48, 31)
fp <- c(32, 11, 19, 20, 27, 19, 5, 18)
dtamet(tp, fn, tn, fp, nq = 5)$se
#>       est        lo        hi     sterr 
#> 0.7741396 0.7030109 0.8322968 0.1888598
dtamet(tp, fn, tn, fp, method = "np")$sp
#>        est         lo         hi      sterr 
#> 0.77462687 0.72653070 0.82272303 0.02453931
```

### Exact inference in a small discrete Bayesian network

[`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md):
Gives the marginal distribution of every node of a discrete Bayesian
network, before or after evidence on some nodes, and the probability of
that evidence, by exact enumeration of the joint distribution: the
computation that software such as HUGIN or gRain performs, for networks
small enough to tabulate (Dawid and Mortera 2020, sec. 8.3).

``` r

st <- c("white", "blue")
cab <- c(white = 0.62, blue = 0.38)
wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2),
             list(witness = st, cab = st))
bnet(list(cab = cab, witness = wit), ev = c(witness = "blue"))
#> $marg
#> $marg$cab
#>     white      blue 
#> 0.3179487 0.6820513 
#> 
#> $marg$witness
#> white  blue 
#>     0     1 
#> 
#> 
#> $pev
#> [1] 0.39
```

``` r

res <- bnet(list(cab = cab, witness = wit), ev = c(witness = "blue"))
plot(res)
```

![](forensics_files/figure-html/bnet-plot-1.png)

### Bayes factor by approximate Bayesian computation

[`abcbf()`](https://rootcoder007.github.io/crimlab/reference/abcbf.md):
Estimates the Bayes factor between two propositions whose likelihoods
cannot be written down but can be simulated from, by rejection ABC model
choice: draw a proposition from its prior, simulate a pseudo-observation
under it, and count how often the pseudo-observations fall within a
tolerance of the observed summary under each proposition (Neumann,
Hendricks and Ausdemore 2020, sec. 13.4.3, eq. 13.13 and Algorithm 1).

``` r

s0 <- function(n) rnorm(n, 1)
s1 <- function(n) rnorm(n, 0)
r <- abcbf(0.8, s0, s1, n = 2e4, q = 0.02, seed = 1)
c(r$bf, exact = dnorm(0.8, 1) / dnorm(0.8, 0))
#>             exact 
#> 1.185792 1.349859
```

### Bayesian population rates of a black-box study with examiner effects

[`bbxbay()`](https://rootcoder007.github.io/crimlab/reference/bbxbay.md):
The rate of each conclusion (identification, exclusion, inconclusive, no
value, …) among mated and among non-mated presentations of a black-box
study, as the posterior of the population mean of a beta-binomial model
in which every examiner has an own rate: the dependence of one
examiner’s responses, which binomial intervals ignore, widens the
interval. A deterministic grid posterior; it answers the question of
Hendricks and Neumann’s approximate Bayesian computation (Neumann et
al. 2020, sec. 13.5.3, Table 13.4) for the examiner level of dependence,
not for the dependence between test items.

``` r

set.seed(1)
ex <- rep(1:30, each = 20)
truth <- rep(c(TRUE, FALSE), 300)
p <- ifelse(truth, 0.6 + rnorm(30, 0, 0.1)[ex], 0.02)
u <- runif(600) < p
call <- ifelse(runif(600) < 0.5, "inc", "excl")
call[u] <- "id"
bbxbay(truth, call, ex)$tab
#>      truth call   x   n nexam         raw        est       mean          lo        hi
#> 1    mated excl  54 300    30 0.180000000 0.18702678 0.18739056 0.126289580 0.2754618
#> 2    mated   id 181 300    30 0.603333333 0.61091758 0.60588779 0.500000000 0.6558205
#> 3    mated  inc  65 300    30 0.216666667 0.22527815 0.22338357 0.166337532 0.2754618
#> 4 nonmated excl 145 300    30 0.483333333 0.47118217 0.47732588 0.420100240 0.5798998
#> 5 nonmated   id   2 300    30 0.006666667 0.01953094 0.02588807 0.004151388 0.0947874
#> 6 nonmated  inc 153 300    30 0.510000000 0.52093467 0.51433339 0.420100240 0.5798998
```

### Conjugate posterior of a proportion or a rate

[`cjpost()`](https://rootcoder007.github.io/crimlab/reference/cjpost.md):
Updates a beta prior for a proportion with a binomial count, or a gamma
prior for a Poisson rate with a count over an exposure, and summarises
the posterior: mean, variance, median, an equal-tailed credible
interval, the posterior probability above a threshold, the weight of the
prior in the posterior mean, and the prior predictive probability of a
count at least as large as the one observed (the computation of Banks
and Tackett 2020, sec. 3.2.2, for a nurse with many deaths on his
shifts).

``` r

# 3 fraudulent claims in 50 audited, flat prior: P(rate > 3%)?
cjpost(3, 50, thr = 0.03)$thr
#>    thr      pthr
#> 1 0.03 0.9334468
# 9 deaths in a year; prior rate 4 per year, 95% range 2 to 6 (eq. 3.4)
cjpost(9, 1, "pois", a = 16, b = 4)$tab
#>   mean var sd   median       lo      hi  wt      ptail
#> 1    5   1  1 4.933494 3.235736 7.14202 0.8 0.03617499
op <- par(no.readonly = TRUE)
plot(cjpost(3, 50, a = 0.5, b = 0.5))
```

![](forensics_files/figure-html/cjpost-1.png)

``` r

par(op)
```

### Congruent matching cells of two cartridge-case surfaces

[`cmcnt()`](https://rootcoder007.github.io/crimlab/reference/cmcnt.md):
The congruent matching cells (CMC) score of Song (2013) for two breech
face impressions measured on the same pixel grid: the reference surface
is cut into square cells, each cell is registered on the compared
surface by the rotation and translation that maximise its correlation,
and a cell counts as congruent when its correlation is high and its
registration agrees with that of the other cells. The count is a score:
[`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md)
gives its precision and recall against the cut-off over a set of
comparisons of known truth (VanderPlas et al. 2020, sec. 16.4, Figures
16.6 and 16.8).

``` r

set.seed(1)
a <- matrix(rnorm(40 * 40), 40)
b <- a[c(3:40, 1:2), ] + matrix(rnorm(1600, 0, 0.3), 40)
r <- cmcnt(a, b, cell = 10, ang = 0, maxs = 3)
r$n
#> [1] 12
r$reg
#> ang  dx  dy 
#>   0   0  -2
op <- par(no.readonly = TRUE)
plot(r)
```

![](forensics_files/figure-html/cmcnt-1.png)

``` r

par(op)
```

``` r

plot(r)
```

![](forensics_files/figure-html/cmcnt-plot-1.png)

### Detection error trade-off (DET) curve and equal error rate

[`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md):
The miss and false-alarm rates of a comparison system at every threshold
of its scores (or log likelihood ratios), the equal error rate of the
ROC convex hull, and precision and recall at each threshold; plots of
the DET curve, of the histograms of the scores by class (the four panels
of Ramos et al. 2020, Figure 7.3, without ROC and calibration, which
[`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md)
and
[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md)
cover) and of precision and recall against the threshold (VanderPlas et
al. 2020, Figure 16.8).

``` r

set.seed(1)
r <- detcrv(rnorm(200, 2), rnorm(300))
r$eer
#> [1] 0.1423333
op <- par(no.readonly = TRUE)
plot(r)
```

![](forensics_files/figure-html/detcrv-1.png)

``` r

plot(r, type = "hist")
```

![](forensics_files/figure-html/detcrv-2.png)

``` r

plot(r, type = "pr")
```

![](forensics_files/figure-html/detcrv-3.png)

``` r

par(op)
```

``` r

plot(r)
```

![](forensics_files/figure-html/detcrv-plot-1.png)

### Rotation- and scale-invariant registration (Fourier-Mellin)

[`fmreg()`](https://rootcoder007.github.io/crimlab/reference/fmreg.md):
Estimates the rotation, scale and translation that carry a reference
image onto a questioned impression, by the Fourier-Mellin method (Reddy
and Chatterji 1996): the magnitude spectrum ignores translation, and in
log-polar coordinates rotation and scale become shifts found by
phase-only correlation; the image is then rotated and scaled back and
the translation found by a cross-correlation on the common support. An
aid for comparing shoeprints beyond the methods of Wiesner,
Kaplan-Damary, Eltzner and Huckemann (2020, ch. 17). The plot shows `a`,
`b` and `b` brought back.

``` r

f <- function(x, y) {
  sin(x / 2.3) * cos(y / 3.1) + ((x %/% 6 + y %/% 9) %% 2)
}
a <- outer(0:63, 0:63, function(r, c) f(c, r))
t <- 20 * pi / 180
b <- outer(0:63, 0:63, function(r, c) {
  x <- c - 32
  y <- r - 32
  f((cos(t) * x + sin(t) * y) / 1.1 + 32, (-sin(t) * x + cos(t) * y) / 1.1 +
    32)
})
g <- fmreg(a, b)
g
#> Fourier-Mellin: rotation 19.91 degrees, scale 1.1102, then shift 0.360509 rows, 0.201817 columns
#> quality 0.947 (log-polar peak 0.047); resolution 0.70 degrees, scale factor 1.0272 per step
plot(g)
```

![](forensics_files/figure-html/fmreg-1.png)

``` r

plot(g)
```

![](forensics_files/figure-html/fmreg-plot-1.png)

### FRStat: the ratio of the two error rates at an observed score

[`frstat()`](https://rootcoder007.github.io/crimlab/reference/frstat.md):
The statistic of the U.S. Defense Forensic Science Center (Swofford et
al. 2018) for a friction-ridge comparison: at the observed similarity
score of a case, the share of same-source (mated) comparisons that score
as low or lower (the rate of erroneous exclusion if the score were the
threshold) over the share of different-source (non-mated) comparisons
that score as high or higher (the rate of erroneous identification).
Neumann et al. (2020, sec. 13.6) explain why this ratio of tail
probabilities is not a likelihood ratio, nor a score-based likelihood
ratio: it is returned with its two rates so that it is not read as one.

``` r

set.seed(1)
s <- rnorm(200, 2)
d <- rnorm(500, -1)
frstat(c(0, 1, 2), s, d)
#>   x   pex   pid        ratio log10ratio
#> 1 0 0.005 0.156   0.03205128 -1.4941546
#> 2 1 0.135 0.022   6.13636364  0.7879111
#> 3 2 0.530 0.002 265.00000000  2.4232459
frstat(c(0, 1, 2), s, d, "gauss")
#>   x        pex        pid       ratio log10ratio
#> 1 0 0.01423028 0.16098637   0.0883943 -1.0535758
#> 2 1 0.13251836 0.02604598   5.0878619  0.7065353
#> 3 2 0.48474346 0.00189982 255.1523752  2.4067996
```

### Phase-only and normalised cross-correlation of two images

[`phcorr()`](https://rootcoder007.github.io/crimlab/reference/phcorr.md):
Scores the similarity of a questioned impression and a reference image
and finds the translation that aligns them, by phase-only correlation
(Kuglin and Hines 1975) or normalised cross-correlation, computed with
the package’s FFT in two dimensions. This goes beyond the methods of
Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020, ch. 17), which
describe no comparison score; it is offered for score-based likelihood
ratios built from same-source and different-source scores
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)).
The plot draws the correlation surface with its peak.

``` r

a <- outer(1:32, 1:64, function(i, j) sin(i / 3) * cos(j / 5) + (i > 20))
b <- a[c(5:32, 1:4), c(9:64, 1:8)]  # a shifted by -(4, 8)
p <- phcorr(a, b)
p
#> Phase-only correlation: peak 1.0000 at a shift of 4 rows, 8 columns (64 x 32)
plot(p)
```

![](forensics_files/figure-html/phcorr-1.png)

``` r

plot(p)
```

![](forensics_files/figure-html/phcorr-plot-1.png)

### Inverse-variance meta-analysis and weighted analysis of variance

[`pmeta()`](https://rootcoder007.github.io/crimlab/reference/pmeta.md):
Pools study estimates (log pAUC of lineup procedures, log diagnostic
ratios, log error rates) by inverse-variance weights, fixed or random
effects (DerSimonian-Laird), with the heterogeneity statistics, and,
with moderators, the sequential weighted analysis of variance of Liu et
al. (2020, sec. 21.8, Table 21.5); a forest plot.

``` r

# Table 21.4: 5 + log(pAUC) of 12 conditions, weights 1 / CI length
y <- c(1.31112, 1.72983, 0.92546, 1.87643, 1.49344, 1.22774, 1.08798,
       1.58875, 1.70316, 0.98262, 0.65719, 1.49344)
w <- c(47.6, 33.3, 55.6, 45.5, 47.6, 47.6, 52.6, 41.7, 38.5, 58.8, 66.7,
       55.6)
m <- data.frame(proc = rep(c("SIM", "Seq2", "Seq5"), each = 4),
                weapon = rep(rep(c("Yes", "No"), each = 2), 3),
                feature = rep(c("Yes", "No"), 6))
pmeta(y, w = w, mod = m, ord = 2)$anova
#>             term df         ss         ms       stat          p
#> 1           proc  2  8.0294728  4.0147364 1.12799139 0.46992671
#> 2         weapon  1  2.9389847  2.9389847 0.82574523 0.45942428
#> 3        feature  1 14.7386258 14.7386258 4.14100487 0.17882986
#> 4    proc:weapon  2  0.5959853  0.2979926 0.08372483 0.92274346
#> 5   proc:feature  2 10.4172426  5.2086213 1.46342858 0.40593830
#> 6 weapon:feature  1 34.8121395 34.8121395 9.78091453 0.08882829
#> 7      Residuals  2  7.1183813  3.5591906         NA         NA
# random effects from standard errors
r <- pmeta(c(0.2, 0.5, 0.1, 0.4), se = c(0.1, 0.2, 0.15, 0.1),
           method = "dl")
r$pool
#>         est         se        lo       hi     stat            p
#> 1 0.2856272 0.08019062 0.1284565 0.442798 3.561853 0.0003682459
op <- par(no.readonly = TRUE)
plot(r)
```

![](forensics_files/figure-html/pmeta-1.png)

``` r

par(op)
```

``` r

plot(r)
```

![](forensics_files/figure-html/pmeta-plot-1.png)

### Power and sample size of a two-sample comparison of means

[`pwr2s()`](https://rootcoder007.github.io/crimlab/reference/pwr2s.md):
The power and the chance of a false acceptance (beta) of the test that
two means are equal, against a true difference `delta`, for a z test
(known standard deviation) or a two-sample t test (pooled standard
deviation); or, given the power wanted, the smallest sample sizes that
reach it. The test of the equality of the refractive indices of known
and questioned glass of Kaye (2020, sec. 2.6.1) is the z case.

``` r

# Table 2.7: delta one standard error, 10 known and 5 questioned
s <- 4e-5
sdd <- s * sqrt(1 / 10 + 1 / 5)
pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01, 0.001))
#>         delta    sd n1 n2 alpha          se     crit        dcrit      power      beta
#> 1 2.19089e-05 4e-05 10  5 0.050 2.19089e-05 1.959964 4.294066e-05 0.17007505 0.8299250
#> 2 2.19089e-05 4e-05 10  5 0.010 2.19089e-05 2.575829 5.643359e-05 0.05770713 0.9422929
#> 3 2.19089e-05 4e-05 10  5 0.001 2.19089e-05 3.290527 7.209183e-05 0.01100431 0.9889957
# fragments per side for 80% power at that difference
pwr2s(sdd, s, power = 0.8)[c("n1", "n2", "power")]
#>   n1 n2    power
#> 1 53 53 0.804999
op <- par(no.readonly = TRUE)
plot(pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01)))
```

![](forensics_files/figure-html/pwr2s-1.png)

``` r

par(op)
```

``` r

res <- pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01, 0.001))
plot(res)
```

![](forensics_files/figure-html/pwr2s-plot-1.png)

### Runs test of randomness: above and below, or up and down

[`runtst()`](https://rootcoder007.github.io/crimlab/reference/runtst.md):
Tests whether a sequence in time order (daily counts of calls, the order
of cases on a docket, hits and misses of a patrol) is random, by its
number of runs. `"ab"` counts the runs of a sequence of two kinds: the
two values of `x`, or the values above and below `thr` (by default the
median); `"ud"` counts the runs up and down, the runs of the signs of
the successive differences. Too few runs point to clustering or a trend,
too many to alternation. The exact null distribution is computed for
every sample size, and the normal approximation with a continuity
correction is given beside it.

``` r

# above (A) or below (B) the usual high, ten days in a row
runtst(c("A", "A", "B", "A", "B", "B", "A", "A", "A", "B"),
       alt = "greater")
#> runtst: runs above and below, greater-sided
#>   n1 = 6 (A), n2 = 4 (B)
#>   runs = 6, null mean 5.8, sd 1.424
#>   exact p = 0.5952; normal z = -0.2107, p = 0.5835
# a trend in yearly counts: runs up and down
runtst(c(12362, 12739, 13057, 13955, 14123, 15698, 17523, 18610,
         19842, 20310, 22500, 23080, 21916), type = "ud", alt = "less")
#> runtst: runs up and down, less-sided
#>   m = 13 values with non-zero differences
#>   runs = 2, null mean 8.333, sd 1.41
#>   exact p = 1.315e-06; normal z = -4.136, p = 1.765e-05
# daily calls about the median
set.seed(2)
runtst(rpois(60, 20))$p
#> [1] 0.6022799
try(runtst(c("a", "b", "c")))
#> Error : runtst: `x` must hold labels of two kinds, not 3.
```

### Kinship of pairs of individuals from SNP genotypes

[`snpkin()`](https://rootcoder007.github.io/crimlab/reference/snpkin.md):
Estimates the kinship coefficient of every pair of individuals typed at
many biallelic SNPs: by the allele-matching estimator of Weir and Goudet
(2017) described by Weir (2020, sec. 12.2.3), relative to the sample as
reference population, or by the KING-robust estimator of Manichaikul et
al. (2010), which needs no allele frequencies and is robust to
population structure between families.

``` r

set.seed(1)
p <- runif(2000, 0.1, 0.9)
par1 <- rbind(rbinom(2000, 1, p), rbinom(2000, 1, p))
par2 <- rbind(rbinom(2000, 1, p), rbinom(2000, 1, p))
kid <- function() {
  par1[cbind(sample(2, 2000, TRUE), 1:2000)] +
    par2[cbind(sample(2, 2000, TRUE), 1:2000)]
}
un <- t(replicate(6, rbinom(2000, 2, p)))
g <- rbind(sib1 = kid(), sib2 = kid(), un)
round(snpkin(g)$kin[1:3, 1:3], 3)
#>        sib1   sib2       
#> sib1  0.481  0.236 -0.012
#> sib2  0.236  0.487 -0.019
#>      -0.012 -0.019  0.474
round(snpkin(g, "king")$kin[1:3, 1:3], 3)
#>       sib1  sib2      
#> sib1 0.500 0.259 0.028
#> sib2 0.259 0.500 0.014
#>      0.028 0.014 0.500
```

## Forensic accounting

### Altman Z-score of financial distress

[`altz()`](https://rootcoder007.github.io/crimlab/reference/altz.md):
The Z-score is a weighted sum of five ratios of a firm’s balance sheet
and income statement; a low score is the profile of the firms that went
bankrupt in Altman’s samples. With total assets TA: X_1 = WC / TA
(working capital), X_2 = RE / TA (retained earnings), X_3 = EBIT / TA
(earnings before interest and taxes), X_4 = E / TL (equity over total
liabilities) and X_5 = S / TA (sales).

``` r

# two years of one listed manufacturer (millions)
altz(
  wc = c(120, 40), re = c(300, 180), ebit = c(90, -15),
  eq = c(800, 150), ta = c(1000, 950), tl = c(400, 700),
  sales = c(1100, 900)
)
#>          z     zone
#> 1 3.161000     safe
#> 2 1.339624 distress
altz(120, 300, 90, 600, 1000, 400, model = "nonmfg")
#>       z zone
#> 1 3.945 safe
try(altz(120, 300, 90, 600, 1000, 400))
#> Error : altz: `sales` is needed for model "public".
```

### Beneish M-score of earnings manipulation

[`benm()`](https://rootcoder007.github.io/crimlab/reference/benm.md):
The M-score is a weighted sum of eight indices, each a ratio of this
year to the year before, that were larger among the firms later found to
have manipulated their earnings than among their peers (Beneish 1999).
Every argument is the series of one firm, a value per year in order of
time; a score comes out for each year from the second.

``` r

# three years of one firm (millions)
benm(
  rec = c(100, 130, 210), sales = c(1000, 1150, 1500),
  cogs = c(600, 700, 980), ca = c(400, 450, 620),
  ppe = c(300, 320, 330), ta = c(900, 1000, 1300),
  dep = c(30, 31, 28), sga = c(150, 170, 200),
  debt = c(350, 400, 600), ni = c(80, 95, 160), cfo = c(85, 80, 40)
)
#>           m  flag     dsri      gmi      aqi      sgi     depi      sgai       tata
#> 1 -2.133619 FALSE 1.130435 1.022222 1.035000 1.150000 1.029326 0.9855072 0.01500000
#> 2 -1.438917  TRUE 1.238462 1.128763 1.170569 1.304348 1.129223 0.9019608 0.09230769
#>       lvgi
#> 1 1.028571
#> 2 1.153846
try(benm(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1))
#> Error : benm: two years at least are needed.
```

### Nigrini’s digit tests of amounts

[`nigtst()`](https://rootcoder007.github.io/crimlab/reference/nigtst.md):
The tests of Nigrini (2012) that
[`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md)
does not run, on the amounts of a ledger: the summation test, the
last-two digits test, the number duplication test and the conformity
labels of the mean absolute deviation. They point to the amounts to read
first; a departure is a reason to look, not a finding of fraud, and many
honest ledgers (fixed prices, fees, instalments) depart.

``` r

set.seed(1)
x <- round(exp(runif(2000, log(10), log(1e5))), 2)
x <- c(x, rep(4999, 25))
r <- nigtst(x)
r$conf
#>       test         mad       conf
#> 1    first 0.007936532 acceptable
#> 2   second 0.010213801   marginal
#> 3 firsttwo 0.002163146   marginal
r$chisq
#>        chisq           df            p 
#> 2.315432e+02 9.900000e+01 1.256572e-12
head(r$dup)
#>    amount count        share
#> 1 4999.00    25 0.0123456790
#> 2   10.78     2 0.0009876543
#> 3   10.95     2 0.0009876543
#> 4   11.28     2 0.0009876543
#> 5   11.40     2 0.0009876543
#> 6   12.13     2 0.0009876543
head(r$sum[order(-r$sum$share), ])
#>    digit  n      sum      share        exp
#> 61    70 21 551211.6 0.02473120 0.01111111
#> 70    79 19 505876.1 0.02269713 0.01111111
#> 56    65 14 479331.5 0.02150615 0.01111111
#> 60    69 12 433272.4 0.01943962 0.01111111
#> 50    59 13 429553.6 0.01927277 0.01111111
#> 42    51 24 394336.5 0.01769269 0.01111111
try(nigtst(c(1, 2, 3)))
#> Error : nigtst: `x` holds no positive amount of at least `lo`.
```

### Relative size factor of the largest amount in each subset

[`rsfac()`](https://rootcoder007.github.io/crimlab/reference/rsfac.md):
For each vendor, payee or employee, the largest amount divided by the
next largest: the relative size factor of Nigrini (2011). An amount many
times the subset’s usual size can be an error of entry (a misplaced
decimal point), a payment to the wrong account, or a fraud slipped in
among honest ones; a vendor with one large invoice among small ones
stands out here although its invoice is small beside the ledger’s
largest. A large factor is a reason to read the invoice, not a finding.

``` r

x <- c(120, 135, 110, 1250, 300, 310, 290, 95, 2000)
v <- c("a", "a", "a", "a", "b", "b", "b", "c", "c")
rsfac(x, v, cut = 5)
#>   group n total  max second       rsf      rsfm  flag
#> 1     c 2  2095 2000     95 21.052632 21.052632  TRUE
#> 2     a 4  1615 1250    135  9.259259 10.273973  TRUE
#> 3     b 3   900  310    300  1.033333  1.050847 FALSE
try(rsfac(x, v[-1]))
#> Error : rsfac: `by` must have one label per amount, 9.
```

### Round amounts and amounts just under a limit

[`rndnum()`](https://rootcoder007.github.io/crimlab/reference/rndnum.md):
Two screens of the amounts of a ledger, of all of it or of each subset
(an employee’s expense claims, a branch’s cash deposits). The round
number test: invented amounts are round more often than real ones, so
the share of amounts that are multiples of 10, 100 or 1000 is set
against the share a smooth spread of amounts gives. The limit test: an
amount kept just under an approval limit, or cash deposits kept under
the reporting threshold (10,000 dollars for a large cash transaction
report under Canada’s Proceeds of Crime (Money Laundering) and Terrorist
Financing Act; “structuring” under 31 U.S.C. 5324 in the United States)
piles amounts up just below the limit and thins them out above it.
Either is a reason to look at the amounts flagged, not a finding:
prices, fees and limits that people respect honestly make round amounts
and gaps of their own.

``` r

set.seed(2)
x <- round(exp(runif(3000, log(100), log(50000))), 2)
# deposits held under 10,000
x <- c(x, round(runif(60, 9500, 9999), 2), rep(5000, 30))
r <- rndnum(x, lim = 10000)
r$round
#>   group mult    n  k       share   exp            p
#> 1  <NA>   10 3090 32 0.010355987 1e-03 7.979152e-22
#> 2  <NA>  100 3090 30 0.009708738 1e-04 1.216653e-48
#> 3  <NA> 1000 3090 30 0.009708738 1e-05 1.588180e-78
r$lim
#>   group   lim    w below above            p      theta        se          pd
#> 1  <NA> 10000 1000   106    46 6.286547e-07 -0.3874844 0.1178541 0.001009622
try(rndnum(x, dp = 1.5))
#> Error : rndnum: `dp` must be a whole number.
```

### Same-same-same and same-same-different duplicate transactions

[`ssdup()`](https://rootcoder007.github.io/crimlab/reference/ssdup.md):
Duplicate payments: the same invoice paid twice, or paid once to each of
two vendors, a billing scheme of the Association of Certified Fraud
Examiners’ manual. The same-same-same test finds the transactions equal
on every column of `same` and `diff` (exact duplicates); the
same-same-different test finds those equal on the columns of `same` (the
amount, the date, the invoice number) that differ on a column of `diff`
(the vendor), the pattern of Nigrini (2011) and of the duplicate tests
of the IIA’s guide (2009). A group is a reason to pull the invoices:
recurring charges, instalments and split deliveries make honest
duplicates.

``` r

p <- data.frame(
  inv = c("A1", "A1", "A2", "B7", "B7", "C3"),
  amt = c(500, 500, 120, 980, 980, 75),
  date = c("2024-03-01", "2024-03-01", "2024-03-02", "2024-03-05",
           "2024-03-05", "2024-03-06"),
  vendor = c("v1", "v1", "v1", "v2", "v3", "v2")
)
ssdup(p, same = c("inv", "amt", "date"), diff = "vendor")
#>   type grp row n inv amt       date vendor
#> 1  sss   1   1 2  A1 500 2024-03-01     v1
#> 2  sss   1   2 2  A1 500 2024-03-01     v1
#> 3  ssd   1   4 2  B7 980 2024-03-05     v2
#> 4  ssd   1   5 2  B7 980 2024-03-05     v3
try(ssdup(p, same = "total"))
#> Error : ssdup: no such column(s): total.
```
