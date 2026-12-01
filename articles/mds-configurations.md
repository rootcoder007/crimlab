# Multidimensional scaling and its uncertainty

Classical, metric and ordinal scaling, Procrustes comparison, individual
differences and bootstrap uncertainty, following Borg and Groenen (2005,
*Modern Multidimensional Scaling*, 2nd ed., Springer), Groenen and Borg
(2014, “Past, present, and future of multidimensional scaling”, in
Blasius and Greenacre, eds., *Visualization and Verbalization of Data*,
CRC), Jacoby and Armstrong (2014, *American Journal of Political
Science* 58(1), 264-278) and Greenacre and Groenen (2016, *Journal of
Classification* 33, 442-459). Configurations are drawn with
[`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md);
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a fit also
draws the Shepard diagram and the stress per point
([`?plotmds`](https://rootcoder007.github.io/crimlab/reference/plotmds.md)).

## Classical scaling (Borg and Groenen chapter 12)

[`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md)
gives B = -1/2 J D^(2) J, J = I - 11’/n;
[`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md)
the coordinates X = Q+ Lambda+^(1/2) from its largest positive
eigenvalues;
[`mdsfit()`](https://rootcoder007.github.io/crimlab/reference/mdsfit.md)
the share of the eigenvalues kept.

``` r

# four facial expressions: Borg and Groenen's numerical example (12.2)
D <- matrix(c(0, 4.05, 8.25, 5.57, 4.05, 0, 2.54, 2.69,
              8.25, 2.54, 0, 2.11, 5.57, 2.69, 2.11, 0), 4)
round(dblctr(D)$B, 2)
#>        [,1]  [,2]   [,3]  [,4]
#> [1,]  20.52  1.64 -18.08 -4.09
#> [2,]   1.64 -0.83   2.05 -2.87
#> [3,] -18.08  2.05  11.39  4.63
#> [4,]  -4.09 -2.87   4.63  2.33
f <- cmdsf(D, 2)
round(f$eigen, 2)
#> [1] 35.71  3.27
round(f$coords, 2)
#>       [,1]  [,2]
#> [1,]  4.62  0.07
#> [2,]  0.09 -1.11
#> [3,] -3.63 -0.34
#> [4,] -1.08  1.38
round(eigen(dblctr(D)$B)$values, 2)
#> [1] 35.71  3.27  0.00 -5.57
```

Reproduces section 12.2 to the printed two decimals: B, the eigenvalues
35.71, 3.27, 0 and -5.57 (the negative one shows the data are not
Euclidean distances) and the coordinates up to the sign of each axis.

## SMACOF and ordinal scaling (chapters 8 and 9)

[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
minimises raw stress sum w_ij (delta_ij - d_ij(X))^2 by the Guttman
transform (majorization);
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)
replaces delta by the monotone regression of the distances on the
dissimilarities (Kruskal’s ordinal MDS). Both report Stress-1.

``` r

set.seed(1)
X0 <- cbind(cos(seq(0, 2 * pi, length.out = 13)[-13]),
            sin(seq(0, 2 * pi, length.out = 13)[-13]))
D2 <- as.matrix(dist(X0)) * exp(rnorm(144, 0, 0.05))
D2 <- (D2 + t(D2)) / 2
diag(D2) <- 0
m <- smacf(D2, 2)
o <- nmdsf(D2, 2)
c(metric = m$stress, ordinal = o$stress)
#>     metric    ordinal 
#> 0.05077399 0.31667545
ptmap(m$coords, main = "SMACOF configuration of a circular structure")
```

![](mds-configurations_files/figure-html/smacof-1.png)

The circular (“circumplex”) structure is the figure type of Borg and
Groenen’s colour-similarity example (chapter 4.1), on simulated data.

## Procrustes comparison (chapter 20)

[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md):
the rotation and translation (no scaling, no reflection) that bring a
configuration closest to a target in least squares; `scale` is the sum
of the singular values of the cross-product of the centred
configurations, reported but not applied.

``` r

p <- procrs(o$coords, m$coords)
round(p$scale, 3)
#> [1] 0
p$mse
#> [1] 0.5057486
```

## Individual differences: INDSCAL (chapter 22)

[`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md):
one common space and a weight per dimension per source (judge, city,
year), d_ij,k = sqrt(sum_a w_ka (x_ia - x_ja)^2).

``` r

set.seed(1)
X <- matrix(rnorm(20), 10)
D1 <- as.matrix(dist(X %*% diag(c(1, 0.5))))
D3 <- as.matrix(dist(X %*% diag(c(0.4, 1.2))))
indscl(list(D1, D3))$weights
#>           [,1]       [,2]
#> [1,] 0.2573689 0.54838299
#> [2,] 1.4824451 0.08774128
```

## Bootstrap uncertainty of scaled positions (Jacoby and Armstrong 2014)

[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md):
resample respondents, rescale each replicate, align and report the
standard error and percentile interval of every stimulus position.

``` r

set.seed(1)
Z <- matrix(rnorm(100), 20, 5) + rep(1:5, each = 20)
b <- scboot(Z, nboot = 50)
b
#> scboot:
#>   se    0.07401 0.10490 0.08370 0.10480 0.08882
#>   mean  -1.26200 -0.59900 -0.04571  0.68950  1.21700
#>   lo    -1.3760 -0.7803 -0.1806  0.5012  1.0450
#>   hi    -1.0970 -0.4158  0.1329  0.8618  1.3810
#>   est   -1.24600 -0.64600 -0.02727  0.65530  1.26400
#>   elo   -1.3920 -0.8516 -0.1913  0.4500  1.0900
#>   ehi   -1.1010 -0.4403  0.1368  0.8607  1.4390
#>   reps  50 x 5 array
#>   nboot 50
```

Jacoby and Armstrong draw a confidence region around each stimulus of a
two-dimensional MDS solution;
[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md)
gives the one-dimensional intervals of Aldrich-McKelvey positions;
[`mdsbt()`](https://rootcoder007.github.io/crimlab/reference/mdsbt.md)
resamples a full MDS solution with Procrustes alignment.

## Weighted Euclidean distances (Greenacre and Groenen 2016)

A weighted Euclidean distance d_ij = sqrt(sum_k w_k (x_ik - x_jk)^2)
with fixed weights, scaled by classical scaling. Greenacre and Groenen
estimate the weights w_k by majorization so the distances fit given
dissimilarities, and draw a biplot;
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md)
estimates the weights and draws the biplot.

``` r

set.seed(2)
Y <- matrix(rnorm(60), 15)
w <- c(1, 0.5, 2, 0.25)
Dw <- as.matrix(dist(sweep(Y, 2, sqrt(w), "*")))
ptmap(cmdsf(Dw, 2)$coords, main = "Classical scaling of weighted distances")
```

![](mds-configurations_files/figure-html/wdist-1.png)
