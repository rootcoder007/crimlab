# Forensic statistics, chapter by chapter

The methods of the *Handbook of Forensic Statistics* (Banks, Kafadar,
Kaye and Tackett, eds., 2020, CRC), in the order of its chapters, as
crimlab computes them. Where the Handbook prints a worked example, its
small published inputs are used and the line “Reproduces” says how
closely crimlab’s numbers agree with the printed ones.
[`?name`](https://rdrr.io/r/base/name.html) gives the formulas,
variances and references in full.

## Interval for a proportion (chapter 2)

[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md):
for x events in n trials, the Wilson (1927) interval solves \|p -
theta\| = z sqrt(theta (1 - theta) / n) for theta, with p = x / n and z
the normal quantile at (1 + level) / 2; Clopper-Pearson, Jeffreys and
mid-p intervals are options.

``` r

# an allele seen 10 times in 100 sampled chromosomes, at three levels
do.call(rbind, lapply(c(0.90, 0.95, 0.99), function(g) {
  cbind(level = g, smlci(10, 100, method = "wilson", level = g))
}))
#>   level  x est         lo        hi
#> 1  0.90 10 0.1 0.06071867 0.1603555
#> 2  0.95 10 0.1 0.05522914 0.1743657
#> 3  0.99 10 0.1 0.04602581 0.2037507
```

Reproduces Handbook Table 2.1 (0.0607-0.1604, 0.0552-0.1744,
0.0460-0.2038) to the printed four decimals.

## Error rates of a black-box study (chapters 2 and 13)

[`bbxerr()`](https://rootcoder007.github.io/crimlab/reference/bbxerr.md):
false positive and false negative proportions of examiners’ calls by
true source, with and without inconclusive calls in the denominator,
each with its interval, and the likelihood ratios of the calls.

``` r

# the counts of the FBI-Noblis latent print study as the Handbook reports them
truth <- rep(c(TRUE, FALSE), c(3663 + 1856 + 450, 6 + 455 + 3622))
call <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
            c(3663, 1856, 450, 6, 455, 3622))
bbxerr(truth, call)$rate
#>   kind   x    n         est          lo          hi          up
#> 1  fpr   6 3628 0.001653804 0.000607151 0.003596133 0.003261539
#> 2  fnr 450 4113 0.109409190 0.100027836 0.119349294 0.117743222
smlci(6, 3628, method = "wilson")
#>   x         est           lo          hi
#> 1 6 0.001653804 0.0007581666 0.003603659
```

Reproduces Table 2.3 (false positive proportion 6 / 3628 = 0.17%, false
negative 450 / 4113 = 10.9%) and the 95% Wilson interval of Table 2.4
(0.08% to 0.36%, printed to two decimals).

## Permutation test of refractive indices (chapter 2)

[`rndtst()`](https://rootcoder007.github.io/crimlab/reference/rndtst.md):
the Fisher-Pitman randomisation test of a difference in means, over all
assignments when they are few (here 3,003).

``` r

k <- c(1.51844, 1.51848, 1.51844, 1.51850, 1.51840, 1.51848, 1.51846,
       1.51846, 1.51844, 1.51848)   # window
q <- c(1.51848, 1.51850, 1.51848, 1.51844, 1.51846)   # clothing
rndtst(c(k, q), rep(0:1, c(10, 5)))$tab
#>       est    stat         p     lo           hi
#> 1 1.4e-05 1.4e-05 0.5397301 -2e-05 4.666667e-05
```

The two-sided p-value is twice the smaller one-sided one (0.489); the
Handbook’s 0.44 (section 2.8.2, Evett’s data) counts \|T\*\| \>= \|T\|
over 9,999 random permutations, which over all 3,003 assignments is
0.446.

## Expected utility of a reporting decision (chapter 5)

[`lrdec()`](https://rootcoder007.github.io/crimlab/reference/lrdec.md):
with prior probability pi of the first proposition and likelihood ratio
LR, the posterior is pi LR / (pi LR + 1 - pi); identification,
inconclusive and exclusion have expected utilities computed from the
indifference probabilities alpha and alpha\* (Taroni, Bozza and
Biedermann’s utility table); `lrmin` is the smallest LR for which
identifying beats not identifying at loss ratio r: LR \> r (1 - pi) /
pi.

``` r

d <- lrdec(lr = c(100, 1000, 1e5, 1e6),
           prior = c(1 / 11, 1 / 11, 1 / 1001, 1 / 1001))
d$tab
#>      lr       prior      post       eu1   eu2       eu3 dec
#> 1 1e+02 0.090909091 0.9090909 0.9090909 0.999 0.9909091 inc
#> 2 1e+03 0.090909091 0.9900990 0.9900990 0.999 0.9900990 inc
#> 3 1e+05 0.000999001 0.9900990 0.9900990 0.999 0.9900990 inc
#> 4 1e+06 0.000999001 0.9990010 0.9990010 0.999 0.9900100  id
lrdec(lr = 1e6, prior = 1 / 1001, rl = 1000)$tab$lrmin
#> [1] 1e+06
```

Reproduces Table 5.4 (prior odds 1/1000 and loss ratio 1000 need LR
10^6) and the utilities 0.999 of Table 5.3.

## Validating likelihood ratios (chapters 7 and 20)

[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md) is
the log-likelihood-ratio cost Cllr = (1/2) \[mean_same log2(1 + 1/LR) +
mean_diff log2(1 + LR)\];
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)
recalibrates by the pool-adjacent-violators algorithm and
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md)
gives Cllr after it;
[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md)
draws the Tippett plot (share of same- and different-source LRs above
each value) and
[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md)
the empirical cross-entropy plot against the prior log odds;
[`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md)
collects the rates of misleading evidence.

``` r

set.seed(2)
same <- exp(rnorm(60, 2, 1.5))   # LRs of same-source comparisons
diff <- exp(rnorm(90, -2, 1.5))  # LRs of different-source comparisons
c(cllr = cllr(same, diff), cllrmin = cllrmin(same, diff))
#>         cllr cllrmin.cllr  cllrmin.min  cllrmin.cal 
#>    0.3993501    0.3993501    0.2935880    0.1057621
lrperf(same, diff)$rme
#>   kind  n  x       rate         lo        hi
#> 1 same 60  5 0.08333333 0.02761331 0.1838578
#> 2 diff 90 10 0.11111111 0.05458560 0.1948586
```

``` r

tipplt(same, diff)
```

![](forensic-statistics_files/figure-html/tippett-1.png)

``` r

eceplt(same, diff)
```

![](forensic-statistics_files/figure-html/ece-1.png)

Figure types of Handbook chapter 7 (Figure 7.3 Tippett, Figure 7.4 ECE
with Cllr and Cllr-min) and chapter 20 (Figure 20.13); simulated scores,
no printed example to match.

## From comparison scores to likelihood ratios (chapters 13 and 20)

[`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md):
LR(s) = f_same(s) / f_diff(s) by logistic regression of the source on
the score (the default, as in chapter 20.7), normal densities or kernel
densities.

``` r

set.seed(1)
scrlr(c(-1, 0, 1.5), same = rnorm(40, 1), diff = rnorm(60, -1))$tab
#>      x        llr    log10lr          lr         lo         hi extrap
#> 1 -1.0 -2.3528030 -1.0218093  0.09510222 0.02822254  0.3204684  FALSE
#> 2  0.0 -0.2657058 -0.1153946  0.76666466 0.39784364  1.4774013  FALSE
#> 3  1.5  2.8649400  1.2442276 17.54799971 5.69854895 54.0369656  FALSE
```

## A Bayesian network: the hit-and-run cab (chapter 8)

[`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md):
exact inference by enumeration in a small discrete network given as
conditional probability tables.

``` r

st <- c("white", "blue")
cab <- c(white = 0.62, blue = 0.38)
wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2), list(witness = st, cab = st))
pf <- array(c(0.9, 0.1, 0.1, 0.9), c(2, 2), list(paint = st, cab = st))
bnet(list(cab = cab, witness = wit), ev = c(witness = "blue"))$marg$cab
#>     white      blue 
#> 0.3179487 0.6820513
bnet(list(cab = cab, witness = wit, paint = pf),
     ev = c(witness = "blue", paint = "blue"))$marg$cab
#>      white       blue 
#> 0.04924543 0.95075457
```

Reproduces Example 8.1: 68.21% blue after the witness (Figure 8.3) and
95.08% after the witness and the paint flake (Figure 8.6).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
marginals as bars, not the network.

## Match probabilities and kinship (chapters 11 and 12)

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md):
the single-locus match probability with the Balding-Nichols coancestry
correction, e.g. for a heterozygote 2 \[theta + (1 - theta) p\]\[theta +
(1 - theta) q\] / \[(1 + theta)(1 + 2 theta)\], multiplied over loci;
`rel` gives the probability for a relative.
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
is the likelihood ratio related versus unrelated, k0 + k1 / (2 p) … as
in Weir’s Table 12.3;
[`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md)
the paternity index.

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
10^kinidx(c("u", "u"), c("u", "u"), c(0.1, 0.1), rel = "sibling")$log10idx
#> [1] 30.25
10^patidx(c("u", "u"), c("u", "u"), c(0.1, 0.1), mother = c("u", "u"),
          theta = 0.03)$log10idx
#> [1] 5.023041
```

The sibling index equals 1/4 + 1/(2 p) + 1/(4 p^2) = 30.25 of Table 12.3
at p = 0.1, and the paternity index (1 + 3 theta) / \[4 theta + (1 -
theta) p\] of Table 12.4, exactly.

## Database searches (chapter 14)

[`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md):
expected adventitious matches n p and the probability that the matching
person is the source given the search.

``` r

dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
#>           np          any         post          lrs          lrd          fac 
#> 5.000000e-03 4.987521e-03 9.756098e-01 1.200000e+09 2.000000e+02 1.666667e-07 
#>         pair 
#> 1.000000e+00
```

## Glass (chapter 18)

[`glsmch()`](https://rootcoder007.github.io/crimlab/reference/glsmch.md):
the ASTM E2330 interval (mean of the known fragments +/- 4 standard
deviations, with a floor on the relative standard deviation), t
intervals or Hotelling’s T2 per element, and simulated match rates for a
true difference delta.

``` r

k3 <- rbind(c(30500, 2217, 206), c(30110, 2150, 194), c(30580, 2226, 208))
colnames(k3) <- c("Mg", "Al", "Ti")
glsmch(k3, c(30400, 2321, 240))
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
```

## Insect age and the minimum post-mortem interval (chapter 19)

[`adhpmi()`](https://rootcoder007.github.io/crimlab/reference/adhpmi.md):
accumulated degree hours sum_t max(T_t - T0, 0) dt run backwards from
discovery until the development requirement is met.

``` r

adhpmi(rep(16, 240), ldt = 1, req = c(1800, 3600))$start
#> [1] 120 240
```

## Eyewitness lineups (chapter 21)

[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md):
the lineup ROC (hit rate against false alarm rate as the confidence
criterion moves), partial area up to a false alarm rate, and
confidence-accuracy points;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
curves by procedure.

``` r

set.seed(3)
n <- 400
tp <- rep(0:1, each = n / 2)
proc <- rep(c("sim", "seq"), n / 2)
ch <- c("suspect", "filler", "none")
pick <- ifelse(tp == 1, sample(ch, n, TRUE, c(0.5, 0.15, 0.35)),
               sample(ch, n, TRUE, c(0.1, 0.3, 0.6)))
conf <- ifelse(pick == "none", NA, sample(1:5, n, TRUE))
r <- lnroc(tp, pick, conf, proc = proc)
r$pauc
#>   proc    pauc se lo hi   diff dse  p   dpp
#> 1  seq 0.02375 NA NA NA  0.000   0 NA 0.724
#> 2  sim 0.01475 NA NA NA -0.009   0  0 0.792
plot(r)
```

![](forensic-statistics_files/figure-html/lineup-1.png)

Figure type of Handbook Figure 21.6 (ROC curves of simultaneous and
sequential lineups), on simulated witnesses.
