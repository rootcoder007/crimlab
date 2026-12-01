# CrimeStat-style spatial analysis

The routines of Levine’s *CrimeStat IV* manual (version 4.02, National
Institute of Justice), chapter by chapter, on one simulated incident
pattern: two hot spots on a background of scattered incidents in a 10 by
10 km window. Chapter numbers refer to the manual.

``` r

set.seed(1)
p <- rbind(cbind(rnorm(80, 3, 0.4), rnorm(80, 7, 0.4)),
           cbind(rnorm(60, 7, 0.6), rnorm(60, 3, 0.5)),
           cbind(runif(60, 0, 10), runif(60, 0, 10)))
colnames(p) <- c("x", "y")
ptmap(p, main = "Simulated incidents")
```

![](crimestat-methods_files/figure-html/data-1.png)

## Centrography (chapter 4)

[`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md):
mean centre, standard deviations of X and Y and the standard distance
sqrt(sum ((x - xbar)^2 + (y - ybar)^2) / (n - 2));
[`cgmedn()`](https://rootcoder007.github.io/crimlab/reference/cgmedn.md)
the median centre;
[`webpt()`](https://rootcoder007.github.io/crimlab/reference/webpt.md)
the centre of minimum distance (Weiszfeld’s iteration);
[`sdell()`](https://rootcoder007.github.io/crimlab/reference/sdell.md)
the standard deviational ellipse (angle and the two axes from the
eigen-decomposition of the coordinate covariance);
[`cvhull()`](https://rootcoder007.github.io/crimlab/reference/cvhull.md)
the convex hull.

``` r

cgstat(p)
#>          w         mx         my         sx         sy        sdd         gx         gy 
#> 200.000000   4.969012   5.194268   2.319577   2.256542   3.236112   4.360723   4.563221 
#>         hx         hy 
#>   3.604763   3.674445
cgmedn(p)
#>        x        y 
#> 4.009276 6.338884
webpt(p)
#>            x            y          obj          gap         iter         code 
#> 4.171513e+00 5.936658e+00 6.087873e+02 2.429153e-08 1.250000e+02 1.000000e+00
sdell(p)
#>        mx        my         a         b     angle      area 
#>  4.969012  5.194268  2.772470  1.669082  2.385641 14.537653
nrow(cvhull(p)$hull)
#> NULL
```

## Spatial autocorrelation (chapter 5)

[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md):
Moran’s I = (n / S0) sum_ij w_ij z_i z_j / sum_i z_i^2 with its normal
and permutation inference;
[`gearc()`](https://rootcoder007.github.io/crimlab/reference/gearc.md)
Geary’s C;
[`gorg()`](https://rootcoder007.github.io/crimlab/reference/gorg.md) the
general G. Here on counts in a 5 by 5 grid of cells.

``` r

cx <- cut(p[, 1], 0:5 * 2)
cy <- cut(p[, 2], 0:5 * 2)
cnt <- as.vector(table(cx, cy))
g <- as.matrix(expand.grid(x = 1:5, y = 1:5))
w <- spwt(g, k = 4)
gmoran(cnt, w, nsim = 199, seed = 1)
#>   var          i           e         vn          vr         zn         zr        pn
#> 1   x -0.1076363 -0.04166667 0.01471421 0.007608441 -0.5438454 -0.7563034 0.7067261
#>          pr pperm s0
#> 1 0.7752663 0.885 25
```

## Distance analysis (chapter 6)

[`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md):
the nearest-neighbour index R = dbar_obs / (0.5 sqrt(A / n)) with its
z-test (Clark and Evans) for the first k orders;
[`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
Ripley’s L(r) with simulation envelopes under complete spatial
randomness.

``` r

nnidx(p[, 1], p[, 2], win = c(0, 10, 0, 10), kmax = 3)
#> $order
#>   k      mean       exp     ratio pclu preg        sd
#> 1 1 0.2618899 0.3535534 0.7407366  NaN  NaN 0.1848106
#> 2 2 0.4029929 0.5303301 0.7598908  NaN  NaN 0.1925094
#> 3 3 0.4978331 0.6629126 0.7509785  NaN  NaN 0.1949659
#> 
#> $ce
#>   donnelly      ratio          z         zc 
#>  0.3644160  0.7186564 -7.0143021 -7.2152673 
#> 
#> $dist
#> NULL
ripenv(p[, 1], p[, 2], win = c(0, 10, 0, 10), r = seq(0.25, 3, 0.25),
       nsim = 39, seed = 1)$test
#>        t        p 
#> 1.483331 0.025000
```

## Hot spots of points (chapters 7 and 8)

[`fzmode()`](https://rootcoder007.github.io/crimlab/reference/fzmode.md):
incidents within a search radius of each incident (fuzzy mode);
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md):
nearest-neighbour hierarchical clustering, pairs closer than the
threshold distance of chance at probability p, clusters of at least
`minpts`, then clusters of clusters;
[`kmpart()`](https://rootcoder007.github.io/crimlab/reference/kmpart.md):
K-means partitioning;
[`stacel()`](https://rootcoder007.github.io/crimlab/reference/stacel.md):
STAC search circles.
[`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
draws the clusters.

``` r

head(fzmode(p[, 1], p[, 2], r = 0.5))
#> [1] 37 48 17 10 43 33
nn <- nnhclu(p[, 1], p[, 2], area = 100, p = 0.01, minpts = 10)
nn$clusters
#>   order points units       mx       my       wx       wy         a         b     angle
#> 1     1     33    33 3.101662 6.914337 3.111248 6.908493 0.1707812 0.1465495 0.8356290
#> 2     1     14    14 6.890525 2.987595 6.876570 2.982219 0.1728389 0.1092881 0.6981306
#> 3     1     10    10 2.894329 7.363901 2.870379 7.379191 0.2013156 0.1044860 0.5884833
#>      thresh
#> 1 0.3231525
#> 2 0.3231525
#> 3 0.3231525
km <- kmpart(p[, 1], p[, 2], k = 3, seed = 1)
km$cen
#>          x        y  n        ss        sd
#> 1 3.248105 7.105889 99 147.60385  85.79445
#> 2 7.356514 3.514786 86 280.90430 121.92207
#> 3 2.638651 2.206601 15  52.39604  26.54031
ptmap(p, cl = km$cl, main = "K-means partition, k = 3")
```

![](crimestat-methods_files/figure-html/hotspots-1.png)

## Hot spots of zones (chapter 9)

[`lmorn()`](https://rootcoder007.github.io/crimlab/reference/lmorn.md):
Anselin’s local Moran I_i = z_i sum_j w_ij z_j / (sum z^2 / n) with
permutation p-values, here on the grid counts.

``` r

l <- lmorn(cnt, w, nsim = 199, seed = 1)
head(if (is.data.frame(l)) l else l[[1]])
#>            ii           e         v           z         p pperm quad
#> 1  0.10361718 -0.04166667 0.1270255  0.40763538 0.6835414 0.325    2
#> 2  0.10361718 -0.04166667 0.1270255  0.40763538 0.6835414 0.280    2
#> 3  0.08006782 -0.04166667 0.1270255  0.34156091 0.7326814 0.505    2
#> 4 -0.02040944 -0.04166667 0.1270255  0.05964321 0.9524398 0.265    3
#> 5 -0.24491334 -0.04166667 0.1270255 -0.57026665 0.5684969 0.165    3
#> 6  0.08163778 -0.04166667 0.1270255  0.34596588 0.7293684 0.070    2
```

## Kernel density (chapter 10)

[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md):
the intensity surface lambda(s) = sum_i K_h(s - x_i) with the normal,
quartic, triangular, uniform or negative-exponential kernel, an edge
correction, and the bandwidth chosen or given.

``` r

k <- kdsurf(p, win = c(0, 10, 0, 10), nx = 60, edge = "uniform")
plot(k)
```

![](crimestat-methods_files/figure-html/kde-1.png)

## Space-time interaction (chapter 12)

[`knxnr()`](https://rootcoder007.github.io/crimlab/reference/knxnr.md):
Knox’s count of pairs close in space and in time against its permutation
distribution, by distance and time bands;
[`mantst()`](https://rootcoder007.github.io/crimlab/reference/mantst.md):
Mantel’s correlation of the space and time distance matrices;
[`stmavg()`](https://rootcoder007.github.io/crimlab/reference/stmavg.md):
the spatial-temporal moving average;
[`crwalk()`](https://rootcoder007.github.io/crimlab/reference/crwalk.md):
the correlated walk of a series (distances, bearings and intervals
between successive events).

``` r

tt <- c(runif(80, 0, 60), runif(60, 100, 160), runif(60, 0, 365))
kx <- knxnr(p, t = tt, ds = c(0.5, 1), dt = c(7, 14), nsim = 99, seed = 2)
plot(kx)
```

![](crimestat-methods_files/figure-html/spacetime-1.png)

``` r

mantst(p[, 1], p[, 2], t = tt, nsim = 199, seed = 1)
#>            r        pairs          pup          plo           p2 
#> 3.300875e-01 1.990000e+04 5.000000e-03 1.000000e+00 5.000000e-03
o <- order(tt[1:20])
crwalk(p[o, 1], p[o, 2], nsim = 99, seed = 1)
#> $fit
#>      steps         ml        ml2          c          s       head 
#> 19.0000000  0.6844072  0.5744634 -0.4037065 -0.2681044 -0.9239460 
#> 
#> $msd
#>   k       obs       exp        x       y     sdx       sdy
#> 1 1 0.5744634 0.5744634 3.029384 6.64791 0.53418 0.4831204
#> 
#> $sim
#> $sim$x
#>            [,1]
#>   [1,] 3.908529
#>   [2,] 3.178066
#>   [3,] 3.182775
#>   [4,] 2.796835
#>   [5,] 2.310903
#>   [6,] 3.597667
#>   [7,] 2.845253
#>   [8,] 2.299315
#>   [9,] 2.405440
#>  [10,] 2.268449
#>  [11,] 3.040027
#>  [12,] 2.781670
#>  [13,] 2.394132
#>  [14,] 2.905391
#>  [15,] 4.302564
#>  [16,] 2.951127
#>  [17,] 2.455553
#>  [18,] 3.070286
#>  [19,] 2.996350
#>  [20,] 3.169709
#>  [21,] 2.531574
#>  [22,] 2.927638
#>  [23,] 3.309658
#>  [24,] 2.919389
#>  [25,] 2.866248
#>  [26,] 2.353496
#>  [27,] 3.474570
#>  [28,] 2.937264
#>  [29,] 3.268776
#>  [30,] 3.434313
#>  [31,] 3.322989
#>  [32,] 3.201000
#>  [33,] 3.309658
#>  [34,] 3.031965
#>  [35,] 3.443571
#>  [36,] 3.414894
#>  [37,] 4.078141
#>  [38,] 2.998521
#>  [39,] 3.318627
#>  [40,] 3.079769
#>  [41,] 3.908529
#>  [42,] 4.159280
#>  [43,] 3.472643
#>  [44,] 3.317638
#>  [45,] 2.423449
#>  [46,] 2.876164
#>  [47,] 3.169709
#>  [48,] 3.326305
#>  [49,] 3.076916
#>  [50,] 3.434313
#>  [51,] 2.648756
#>  [52,] 2.845253
#>  [53,] 2.353890
#>  [54,] 2.645004
#>  [55,] 2.905391
#>  [56,] 3.326305
#>  [57,] 2.887761
#>  [58,] 2.617112
#>  [59,] 4.118047
#>  [60,] 3.265462
#>  [61,] 2.743469
#>  [62,] 4.143071
#>  [63,] 3.380501
#>  [64,] 3.316688
#>  [65,] 2.649067
#>  [66,] 3.242106
#>  [67,] 3.323699
#>  [68,] 2.334497
#>  [69,] 4.278051
#>  [70,] 2.482649
#>  [71,] 2.692971
#>  [72,] 3.320901
#>  [73,] 3.988302
#>  [74,] 2.163066
#>  [75,] 3.319820
#>  [76,] 2.339734
#>  [77,] 2.617735
#>  [78,] 2.534960
#>  [79,] 2.997820
#>  [80,] 2.617735
#>  [81,] 3.148856
#>  [82,] 3.246978
#>  [83,] 2.810423
#>  [84,] 3.316688
#>  [85,] 2.866248
#>  [86,] 2.847993
#>  [87,] 2.273480
#>  [88,] 3.960826
#>  [89,] 2.310080
#>  [90,] 4.298210
#>  [91,] 2.163066
#>  [92,] 3.313103
#>  [93,] 2.738330
#>  [94,] 2.617065
#>  [95,] 2.137518
#>  [96,] 2.580869
#>  [97,] 2.353890
#>  [98,] 2.367708
#>  [99,] 3.210781
#> 
#> $sim$y
#>            [,1]
#>   [1,] 6.653008
#>   [2,] 6.512834
#>   [3,] 7.665187
#>   [4,] 6.933362
#>   [5,] 7.075709
#>   [6,] 6.319221
#>   [7,] 7.390660
#>   [8,] 6.764797
#>   [9,] 6.079495
#>  [10,] 6.529033
#>  [11,] 6.670476
#>  [12,] 7.055183
#>  [13,] 7.253921
#>  [14,] 6.931868
#>  [15,] 5.819223
#>  [16,] 7.183701
#>  [17,] 6.995316
#>  [18,] 6.715689
#>  [19,] 7.102982
#>  [20,] 6.799468
#>  [21,] 7.144515
#>  [22,] 6.067242
#>  [23,] 6.659419
#>  [24,] 6.835806
#>  [25,] 6.475877
#>  [26,] 6.751391
#>  [27,] 6.546132
#>  [28,] 7.223007
#>  [29,] 6.444176
#>  [30,] 5.769943
#>  [31,] 6.889115
#>  [32,] 7.520715
#>  [33,] 6.659419
#>  [34,] 6.746194
#>  [35,] 5.705189
#>  [36,] 6.531435
#>  [37,] 6.694780
#>  [38,] 6.516031
#>  [39,] 7.189613
#>  [40,] 6.780721
#>  [41,] 6.653008
#>  [42,] 5.920858
#>  [43,] 5.501837
#>  [44,] 7.257814
#>  [45,] 6.087898
#>  [46,] 6.408945
#>  [47,] 6.799468
#>  [48,] 6.660586
#>  [49,] 6.968547
#>  [50,] 5.769943
#>  [51,] 7.249593
#>  [52,] 7.390660
#>  [53,] 6.292084
#>  [54,] 5.754950
#>  [55,] 6.931868
#>  [56,] 6.660586
#>  [57,] 6.989595
#>  [58,] 7.219202
#>  [59,] 6.704608
#>  [60,] 6.572975
#>  [61,] 6.975842
#>  [62,] 5.932355
#>  [63,] 6.146339
#>  [64,] 7.323220
#>  [65,] 6.522255
#>  [66,] 6.531528
#>  [67,] 6.840140
#>  [68,] 6.287744
#>  [69,] 5.836611
#>  [70,] 7.353225
#>  [71,] 6.367955
#>  [72,] 7.032988
#>  [73,] 6.672654
#>  [74,] 6.249386
#>  [75,] 7.107464
#>  [76,] 6.754796
#>  [77,] 6.905178
#>  [78,] 6.332599
#>  [79,] 5.916507
#>  [80,] 6.905178
#>  [81,] 6.830778
#>  [82,] 7.156266
#>  [83,] 5.937727
#>  [84,] 7.323220
#>  [85,] 6.475877
#>  [86,] 7.385667
#>  [87,] 6.017927
#>  [88,] 6.665887
#>  [89,] 6.528292
#>  [90,] 6.748979
#>  [91,] 6.249386
#>  [92,] 7.570251
#>  [93,] 6.234809
#>  [94,] 5.724079
#>  [95,] 6.421838
#>  [96,] 6.523469
#>  [97,] 6.292084
#>  [98,] 6.061891
#>  [99,] 6.603852
```

## Journey to crime (chapters 13 and 14)

[`jtdecay()`](https://rootcoder007.github.io/crimlab/reference/jtdecay.md):
distance-decay functions (negative exponential, normal, lognormal,
truncated);
[`jtsurf()`](https://rootcoder007.github.io/crimlab/reference/jtsurf.md):
the likelihood surface of the offender’s base from a solved series;
[`jtacc()`](https://rootcoder007.github.io/crimlab/reference/jtacc.md)
and [`bjtc()`](https://rootcoder007.github.io/crimlab/reference/bjtc.md)
follow the manual’s accuracy measures and Bayesian origin-destination
method.

``` r

jtdecay(c(0, 0.5, 1, 2, 5), type = "negexp", par = c(1, 1))
#> [1] 1.000000000 0.606530660 0.367879441 0.135335283 0.006737947
s <- jtsurf(c(2, 3, 4), c(2, 4, 3), win = c(0, 6, 0, 6), nx = 30, ny = 30,
            type = "negexp", par = c(1, 1), mode = "lik")
s$peak
#>  cell     x     y 
#> 467.0   3.3   3.1
```

Other routines of the manual have functions of their own (see their help
pages): correlograms
([`spcorr()`](https://rootcoder007.github.io/crimlab/reference/spcorr.md)),
dual kernel ratios
([`kdsurf2()`](https://rootcoder007.github.io/crimlab/reference/kdsurf2.md)),
the conditional logit of location choice
([`clgt()`](https://rootcoder007.github.io/crimlab/reference/clgt.md)),
the trip distribution step of crime travel demand
([`grvty()`](https://rootcoder007.github.io/crimlab/reference/grvty.md))
and the linear nearest-neighbour index
([`lnnidx()`](https://rootcoder007.github.io/crimlab/reference/lnnidx.md)).
