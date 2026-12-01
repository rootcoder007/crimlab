# Scaling and ideal points

Agreement scores and the scaling methods that place voters, judges or
items on a line or in a plane.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Vote agreement between legislators

[`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md):
The share of the roll calls on which each pair of legislators (judges,
council members) voted the same way, over the roll calls both took part
in (Armstrong et al. 2021, section 3.2.2): the similarity matrix that
metric scaling of a chamber starts from.

``` r

# five judges on eight simulated cases
set.seed(1)
v <- matrix(rbinom(40, 1, 0.5), 5, 8)
v[2, 3] <- NA
votagr(v)$agree
#>           [,1]      [,2]      [,3]      [,4]      [,5]
#> [1,] 1.0000000 0.5714286 0.5000000 0.6250000 0.2500000
#> [2,] 0.5714286 1.0000000 0.4285714 0.4285714 0.7142857
#> [3,] 0.5000000 0.4285714 1.0000000 0.3750000 0.5000000
#> [4,] 0.6250000 0.4285714 0.3750000 1.0000000 0.1250000
#> [5,] 0.2500000 0.7142857 0.5000000 0.1250000 1.0000000
```

## Aldrich-McKelvey scaling

[`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md):
Recovers the positions of stimuli (parties, candidates, courts) on one
scale from respondents’ placements of them, each respondent allowed an
own shift and stretch of the scale: z_ij = a_i + b_i zhat_j +
epsilon_ij. The positions are the least-squares solution of Aldrich and
McKelvey (1977): with X_i = \[1, z_i\] and P_i the projection onto its
columns, z_hat is the eigenvector of sum_i (I - P_i) with the smallest
eigenvalue orthogonal to the constant. Respondents with a missing
placement, or who place every stimulus at the same point, are left out
of that sum. The positions are standardised to mean 0 and standard
deviation 1, the first stimulus on the left. The respondent intercepts
and slopes are each respondent’s least-squares regression of the
placements on those positions (defined with two placements or more; a
slope of zero is set to 1e-10).

``` r

# 40 simulated respondents place five stimuli on a 1-7 scale
set.seed(1)
truth <- c(-1.2, -0.4, 0.1, 0.9, 1.5)
Z <- t(vapply(1:40, function(i) {
  4 + rnorm(1, 0, 0.3) + runif(1, 0.6, 1.4) * truth + rnorm(5, 0, 0.3)
}, numeric(5)))
round(amscal(Z)$zhat, 2)
#> [1] -1.28 -0.59 -0.05  0.67  1.25
round((truth - mean(truth)) / sd(truth), 2)
#> [1] -1.30 -0.55 -0.08  0.68  1.24
```

## Basic Space (blackbox) scaling

[`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md):
Recovers respondents’ positions from a respondent-by-issue matrix of
responses by the decomposition of Poole (1998), X_0 = Psi W’ + J_n c’ +
E_0 over the observed cells. Each dimension starts from the
sign-corrected respondent means (column polarities from the pairwise
correlations) and is refined by four alternating least-squares sweeps on
the residuals of the earlier dimensions; up to five joint sweeps follow,
stopping once the two half-step error sums of squares differ by less
than 0.01; the fitted Psi W’ is then re-expressed by its singular value
decomposition, Psi = U D^(1/2), W = V D^{1/2}. Respondents with fewer
than `minscale` responses are not scaled. The sign of each dimension is
arbitrary.

``` r

# 30 simulated respondents on eight issues, ten answers missing
set.seed(1)
X <- matrix(rnorm(60), 30, 2) %*% matrix(rnorm(16), 2, 8) +
  matrix(rnorm(240, 0, 0.3), 30, 8)
X[sample(240, 10)] <- NA
bbscal(X, ndim = 2)$fit
#> [1] 0.9787813
```

## Ideal points from binary votes by a classification-error heuristic

[`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md):
Places legislators and votes in `ndim` dimensions so that each vote is
split by one cutting plane, and reports the number of votes the planes
misclassify. The criterion is the total classification error defined
below (the criterion of Poole’s (2000) nonparametric unfolding); the
search is a heuristic of averaging steps, not Poole’s algorithm, and it
has no optimality guarantee: on small tables it often stops above the
fewest errors possible (see Details for measured gaps). Each vote’s
cutting direction is the unit-length difference of the mean positions of
its yea and nay voters, each legislator moves to the mean of the
directions of the sides taken, for `maxit` sweeps from each of `nstart`
random starts; the start with the fewest classification errors is kept.
A vote is split at the point of its direction that misclassifies fewest
of its voters, either side voting yea, so no vote has more errors than
voting with the majority.

``` r

# 20 simulated legislators, 30 votes cut along one dimension
set.seed(1)
x <- sort(rnorm(20))
v <- outer(x, rnorm(30), ">") * 1
optcls(v, maxit = 20, nstart = 2)$pre
#> [1] 1
```

## Ordered Optimal Classification

[`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md):
Ordinal responses (a survey’s agree-disagree items, a court’s graded
outcomes) classified by item directions and cutpoints in the spirit of
Hare, Liu and Lupton (2018): respondents and item directions start
normal (seed 42, as [`set.seed()`](https://rdrr.io/r/base/Random.html)
takes it), the cutpoints of each item at equal steps on \[-1, 1\]; each
sweep moves every cutpoint to the median of the midpoints between
neighbouring respondents (in projection order) on either side of it,
until the share classified correctly stops changing.

``` r

set.seed(1)
Y <- matrix(sample(1:4, 60, replace = TRUE), 15, 4)
ordocl(Y, ndim = 1, maxit = 20)$correct
#> [1] 0.2
```

## Double-centre a distance matrix

[`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md):
B = -(1/2) H D^(2) H with H = I - n^{-1} 1 1’ and D^{(2)} the squared
distances: the inner-product matrix of classical scaling (Torgerson
1952).

``` r

D <- as.matrix(dist(cbind(c(0, 1, 3, 4), c(0, 1, 0, 2))))
dblctr(D)$B
#>         [,1]    [,2]    [,3]    [,4]
#> [1,]  4.5625  1.8125 -1.4375 -4.9375
#> [2,]  1.8125  1.0625 -1.1875 -1.6875
#> [3,] -1.4375 -1.1875  1.5625  1.0625
#> [4,] -4.9375 -1.6875  1.0625  5.5625
```

## Classical (metric) multidimensional scaling

[`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md):
Torgerson scaling: the leading eigenvectors of the double-centred
squared distances
([`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md)),
each scaled by the square root of its eigenvalue (negative ones set to
0), as Borg and Groenen (2005, chapter 12, section 12.1, pp. 261-263)
construct it: with D2 the squared dissimilarities and J = I - 11’/n, B =
-(1/2) J D2 J = Q L Q’ and X = Q+ L+^(1/2) on the first `ndim`
eigenvalues. Classical scaling minimises strain, \|\|B - XX’\|\|^2
(Groenen and Borg, “Past, present, and future of multidimensional
scaling”, section 7.3.1), not stress; the two summaries below describe
the result.

``` r

set.seed(1)
D <- as.matrix(dist(matrix(rnorm(40), 10)))
cmdsf(D)$fit
#> [1] 0.7816266
```

## SMACOF stress minimisation

[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md):
Metric scaling by majorisation (de Leeuw 1977): each step is the Guttman
transform X \<- V^(+) B(X) X with V = diag(W 1) - W, until the raw
stress (1 / 2) sum w_ij (d_ij - delta_ij)^2 changes by less than `tol`.

``` r

set.seed(1)
D <- as.matrix(dist(matrix(rnorm(40), 10)))
smacf(D)$stress
#> [1] 6.626513
# confirmatory: coordinates linear in two external scales
E <- matrix(rnorm(20), 10)
smacf(D, cons = E)$C
#>          [,1]        [,2]
#> [1,] 1.227638 -1.67331968
#> [2,] 1.607935 -0.02895852
smacf(D, p = 1, nstart = 3)$starts
#> [1] 21.26900 31.62982 32.65848
smacf(D, p = Inf, smooth = 5)$stress
#> [1] 13.71952
```

## Stress as one point moves, with and without distance smoothing

[`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md):
The (smoothed) raw Stress of a configuration as a function of the
location of point `k`, the other points fixed, on a grid: the surfaces
of Groenen, Heiser and Meulman (1999), Figures 1, 2, 4 and 5. Computed
in the C++ core;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them as
perspective surfaces (`type = "surface"`) or contours.

``` r

X <- rbind(c(0, 0), c(5, 0), c(2, -1), c(3, 1))
D <- matrix(0, 4, 4)
D[4, 1:3] <- D[1:3, 4] <- c(5, 3, 2)
s <- smxsrf(X, D, k = 4, eps = c(2, 5), xlim = c(-2, 8),
            ylim = c(-4, 4), ngrid = 21, root = TRUE)
plot(s)
```

![](scaling_files/figure-html/smxsrf-1.png)

``` r

plot(s)
```

![](scaling_files/figure-html/smxsrf-plot-1.png)

## The smoothers of the absolute value in distance smoothing

[`smxcrv()`](https://rootcoder007.github.io/crimlab/reference/smxcrv.md):
\|t\|, Pliner’s smoother g_e(t) and Huber’s h_e(t), and h_gamma(t) with
gamma = .6922 e: the curves of Groenen, Heiser and Meulman (1999),
Figure 3 (computed in the core).

``` r

plot(smxcrv())
```

![](scaling_files/figure-html/smxcrv-1.png)

## Simulation design of distance smoothing against SMACOF and descent

[`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md):
The simulation studies of Groenen, Heiser and Meulman (1999, sections
5.1 and 5.2): for every number of objects `n`, dimensionality `ndim`,
Minkowski exponent `p` and error level `err` (and `nrep` configurations
each), a configuration is drawn, its (perturbed) distances are scaled by
each method from `nstart` random starts
([`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)),
and the stress-1 values are summarised per cell: the shape of their
Tables 1 and 3 and Figures 6-8. Random numbers come from the package’s
generator, so the paper’s own random data (not published) are not
reproduced and the numbers differ; the design is theirs.

``` r

s <- smxsim(n = 6, p = c(1, 2), nstart = 4, smooth = 4)
s$cells
#>   n ndim p err rep method         mean           sd          min nbest
#> 1 6    2 1   0   1 smooth 1.062148e-02 4.153354e-05 1.056974e-02     0
#> 2 6    2 1   0   1 smacof 1.957069e-01 1.111462e-01 1.301268e-01     0
#> 3 6    2 1   0   1   kyst 6.594665e-02 7.701369e-02 0.000000e+00     2
#> 4 6    2 2   0   1 smooth 5.521200e-04 1.223971e-04 4.503406e-04     0
#> 5 6    2 2   0   1 smacof 6.965251e-05 1.404763e-05 5.664033e-05     4
#> 6 6    2 2   0   1   kyst 0.000000e+00 0.000000e+00 0.000000e+00     4
# Table 2 and Table 4 shapes on a small design
s2 <- smxsim(n = c(6, 8), p = c(1, 2), err = c(0.15, 0.3), nstart = 3,
             smooth = 3, methods = c("smooth", "smacof"))
print(s2, table = "aov")
#>    source      ss df      ms     F
#>         n 0.03876  1 0.03876 23.46
#>       err 0.00171  1 0.00171  1.04
#>    method 0.05017  1 0.05017 30.37
#>         p 0.08792  1 0.08792 53.22
#>  method:p 0.04488  1 0.04488 27.16
#>   (Model) 0.22345  5 0.04469 27.05
#>  Residual 0.06939 42 0.00165    NA
#>   (Total) 0.29284 47 0.00623    NA
s4 <- smxsim(n = 6, p = c(1, 2), err = 0.15, smooth = 3,
             init = "classical")
print(s4, table = "min")
#>  p n    e q=1 smooth q=1 smacof q=1 kyst q=2 smooth q=2 smacof q=2 kyst
#>  2 6 0.15       0.19      0.237    0.237      0.144      0.144    0.144
```

``` r

plot(s4)
```

![](scaling_files/figure-html/smxsim-plot-1.png)

## Compare distance smoothing, SMACOF, descent and tunnelling over starts

[`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md):
Runs each method from the same random starts (or from the classical
scaling start) and reports, per method, the mean, standard deviation,
quantiles and minimum of Kruskal’s stress-1 and how many starts reach
the lowest stress found by any method: the comparison of Groenen, Heiser
and Meulman (1999, section 5). Their Tables 5 (best stress of 10 starts
for several Minkowski exponents: `ptab`) and 6 (quantiles of the stress
over the starts with missing dissimilarities: `qtab`) have this shape;
the tunnelling method of Groenen and Heiser (1996, the algorithm of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md))
is a fourth strategy. Computed in the C++ core.

``` r

set.seed(2)
D <- as.matrix(dist(matrix(runif(20), 10)))
r <- smxcmp(D, nstart = 5, smooth = 5)
r$mean
#> [1] 1.898153e-04 5.741104e-05 0.000000e+00
# Table 5 shape: best of the same starts for several exponents
smxcmp(D, p = c(1, 1.5, 2), nstart = 3, smooth = 3,
       methods = c("smooth", "smacof"))$ptab
#>           smooth       smacof
#> 1.0 0.0692514082 1.998636e-01
#> 1.5 0.0310763130 2.799167e-02
#> 2.0 0.0002122135 5.049954e-05
# tunnelling in one dimension
t1 <- smxcmp(as.matrix(dist(1:6)), ndim = 1, nstart = 3,
             methods = c("smacof", "tunnel"))
t1$min
#> [1] 0.5962848 0.0000000
```

``` r

plot(t1)
```

![](scaling_files/figure-html/smxcmp-plot-1.png)

## Tunnelling method for the global minimum of Minkowski stress

[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md):
Minimises the raw stress of metric multidimensional scaling by the
tunnelling method of Groenen and Heiser (1996): a local search by SMACOF
alternates with a tunnelling step that looks for another configuration
with the same stress as the last local minimum, so that the local minima
found never increase. The tunnelling step minimises their tunnelling
function by their iterative majorization. Computed in the C++ core.

``` r

# their Case 1: four objects, all dissimilarities 1/sqrt(6), from the
# four points on a line (a saddle point in two dimensions)
D <- matrix(1 / sqrt(6), 4, 4)
diag(D) <- 0
X1 <- cbind(c(-3, -1, 1, 3), 0) / 6
r <- smxtnl(D, X = X1, ntun = 3)
r$stress
#> [1] 0.02859548
r$trace
#>      step iter poles       stun       sloc lit ok
#> [1,]    0    0     0         NA 0.16666667   2  1
#> [2,]    1    1     1 0.15787219 0.02859548  10  1
#> [3,]    2  134     1 0.02859548 0.02859548   1  1
#> [4,]    3  241     1 0.02859548 0.02859548   1  1
```

``` r

plot(r)
```

![](scaling_files/figure-html/smxtnl-plot-1.png)

## Tunnelling function, its majorizer and one update

[`smxtau()`](https://rootcoder007.github.io/crimlab/reference/smxtau.md):
Evaluates the tunnelling function of Groenen and Heiser (1996, eq. 12,
with the poles of their Table 1, item 8) at a configuration, the
elements of their Table 1, and, given a supporting configuration Y, the
majorization of their eqs. 24-25 and the update of their eq. 27, exactly
as
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
uses them. Computed in the C++ core.

``` r

set.seed(1)
D <- as.matrix(dist(matrix(runif(12), 6)))
Xs <- smxtnl(D, ntun = 0)$X
Y <- Xs + matrix(rnorm(12, sd = 0.1), 6)
X <- Xs + matrix(rnorm(12, sd = 0.1), 6)
r <- smxtau(D, X, Xs, Y)
c(r$ef, r$dq)
#> [1] -0.7050231 18.8058508
```

## Iterations of a tunnelling step over pole strengths and widths

[`smxtun()`](https://rootcoder007.github.io/crimlab/reference/smxtun.md):
The tuning experiment of Groenen and Heiser (1996, section 5, Figure 3):
SMACOF from `X` gives a local minimum X\*; for every pole strength
lambda and width omega one tunnelling step of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
is made from the same perturbed start (the generator restarted from
`seed` in every cell), and its iterations are counted (`tmax` when it
fails by iterations). Computed in the C++ core.

``` r

g <- as.matrix(expand.grid(1:3, 1:3))
D <- as.matrix(dist(g))
set.seed(3)
r <- smxtun(D, X = matrix(rnorm(18), 9), lambda = 1 / c(2, 3),
            omega = c(1, 2), tmax = 200)
r$z
#>      [,1] [,2]
#> [1,]   29   26
#> [2,]   37   36
```

``` r

plot(r)
```

![](scaling_files/figure-html/smxtun-plot-1.png)

## Local minima of SMACOF from random starts

[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md):
Runs SMACOF from `nstart` random starts and groups the solutions into
distinct local minima, as Groenen and Heiser (1996, section 6 and Case
4) do: the number of local minima, how many starts end in each, and the
configuration of each (placed as their Figure 5). Computed in the C++
core.

``` r

set.seed(4)
D <- as.matrix(dist(matrix(runif(16), 8))) * exp(rnorm(64, sd = 0.3))
D <- (D + t(D)) / 2
r <- smxloc(D, nstart = 20, anchor = 1:3)
r
#> 1 local minima of 20 starts
#>        stress starts pct
#> 1 0.032618718     20 100
```

``` r

plot(r)
```

![](scaling_files/figure-html/smxloc-plot-1.png)

## Simulation of the number of local minima of SMACOF

[`smxlsm()`](https://rootcoder007.github.io/crimlab/reference/smxlsm.md):
The experiment of Groenen and Heiser (1996, section 6, Tables 2 and 3):
for every dimensionality, number of objects and error level a gauge is
generated and SMACOF is run from `nstart` random starts; the table
reports the number of distinct local minima and, in parentheses, the
starts that ended in the lowest. Computed in the C++ core.

``` r

s <- smxlsm(n = c(5, 6), ndim = 1:2, err = c(0, 50), nstart = 10)
s
#> Local minima (starts in the lowest), Minkowski p = 2 
#>  ndim n     0%    50%
#>     1 5  8 (2)  6 (1)
#>     1 6  8 (2) 10 (1)
#>     2 5 1 (10) 1 (10)
#>     2 6  2 (7) 1 (10)
```

## Gravity-model dissimilarities from a table of counts

[`smxgrv()`](https://rootcoder007.github.io/crimlab/reference/smxgrv.md):
Turns a square table of counts n_ij (for example citations of journal i
by journal j) into dissimilarities and weights for metric scaling by the
gravity model of Groenen and Heiser (1996, eqs. 29-30, Case 4). Computed
in the C++ core.

``` r

set.seed(5)
N <- matrix(rpois(36, 8), 6)
g <- smxgrv(N)
smxloc(g$D, w = g$w, nstart = 10, anchor = 1:3)
#> 8 local minima of 10 starts
#>        stress starts pct
#> 1 0.044541179      1  10
#> 2 0.048289969      1  10
#> 3 0.060913398      1  10
#> 4 0.062219607      1  10
#> 5 0.064456735      2  20
#> 6 0.069835365      1  10
#> 7 0.080362252      2  20
#> 8 0.081607254      1  10
```

``` r

res <- smxloc(g$D, w = g$w, nstart = 10, anchor = 1:3)
plot(res)
```

![](scaling_files/figure-html/smxgrv-plot-1.png)

## Drawing geometry of a surface seen in perspective

[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md):
Computes, in the package’s C++ core, everything needed to draw the
surface z(x, y) given on a grid as a perspective view with the contour
lines of z on the floor of the box below it, the way the surface figures
of Groenen, Heiser and Meulman (1999) and Van Deun and Groenen (2005)
are drawn. Every binding (R, the command line, Python) draws these same
polygons, segments and labels;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
draws them in R.

``` r

g <- seq(-2, 2, length.out = 21)
s <- srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2))
length(s$fs)
#> [1] 400
```

``` r

plot(s)
```

![](scaling_files/figure-html/srf3d-plot-1.png)

## Fit a circle, ellipse, square, rectangle or rhombus to points

[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md):
Finds the centre (and, optionally, dimension weights and a rotation) of
the l_p ball that passes closest to the given points, by the iterative
majorisation of Van Deun and Groenen (2005): the variance of the l_p
distances from the centre to the points is minimised. `p = 2` fits a
circle, `p = 1` a diamond, `p = Inf` a square; with `weight = TRUE` an
ellipse, rhombus or rectangle; with `rotate = TRUE` rotated shapes.

``` r

z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
f <- shpfit(z)
f$center
#> [1] -0.05219741 -0.10643384
f$var
#> [1] 0.1988332
shpfit(z, p = Inf, rotate = TRUE)$angle
#> [1] 359.6144
```

## Variance of l_p distances over the centre, and its majoriser

[`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md):
The loss L(x) / n of
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
the variance of the l_p distances from a centre x to the points, on a
grid of centres (Van Deun and Groenen 2005, Figure 2); with `x0`, also
the quadratic majorising function at the supporting point `x0` (their
Figure 3). Computed in the core;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
surfaces.

``` r

z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
plot(shpsrf(z, xlim = c(-20, 20), ylim = c(-20, 20), ngrid = 31))
```

![](scaling_files/figure-html/shpsrf-1.png)

## Newton-Raphson against majorisation for the best-fitting circle

[`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md):
The comparison of Van Deun and Groenen (2005, section 3) for the circle
fit of
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
(`p = 2`): from every start of a grid, the final value of L / n reached
by a Newton-Raphson iteration and by the majorisation (their Figure 4);
from `nstart` starts uniform on the disc of radius `rad` round the
optimum, the smallest final value, the range of the final values and the
fewest and most iterations (their Table 2, without computing times).
Computed in the core.

``` r

z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
r <- shpnr(z, step = 4, nstart = 50)
r$table
#> $method
#> [1] "newton" "major" 
#> 
#> $minfit
#> [1] 0.1988332 0.1988332
#> 
#> $range
#> [1] 5.828671e-16 5.988543e-13
#> 
#> $miniter
#> [1] 3 3
#> 
#> $maxiter
#> [1] 4 7
```

``` r

plot(r)
```

![](scaling_files/figure-html/shpnr-plot-1.png)

## Simulation of circle fits to points on an arc

[`shpsim()`](https://rootcoder007.github.io/crimlab/reference/shpsim.md):
The simulation of Van Deun and Groenen (2005, section 3): for each
number of points `n`, error level `err` and coverage angle `angle`,
`nrep` times, `n` points at angles uniform on \[0, a\] degrees and
radius 1 + e Z (Z standard normal) round the origin, a start uniform on
the unit disc, the majorisation of
[`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md)
to `tol`, and the distance of the centre found to the true centre (0,
0). The table is the analysis of variance of the log distances with n
random (their Table 3). The paper’s random data are not published: the
numbers differ, the design is theirs. The paper does not say how “radius
one plus e” draws the error; a normal radial error with standard
deviation `err` is assumed.

``` r

s <- shpsim(n = c(3, 6), angle = c(90, 360), nrep = 5)
as.data.frame(s$table)
#>      source          SS df          MS            F       effect
#> 1         e 387.4717256  1 387.4717256 2.321302e+05 5.377122e-01
#> 2         a 114.4109617  1 114.4109617 2.381448e+01 1.587733e-01
#> 3         n   9.4669931  1   9.4669931 2.156309e+00 1.313778e-02
#> 4     e x a  50.5047975  1  50.5047975 3.757557e+00 7.008782e-02
#> 5     e x n   0.0016692  1   0.0016692 3.801958e-04 2.316425e-06
#> 6     a x n   4.8042595  1   4.8042595 1.094272e+00 6.667091e-03
#> 7 e x a x n  13.4408599  1  13.4408599 3.061441e+00 1.865250e-02
#> 8  Residual 140.4918317 32   4.3903697           NA           NA
#> 9     Total 720.5930982 39          NA           NA           NA
```

``` r

plot(s)
```

![](scaling_files/figure-html/shpsim-plot-1.png)

## Line-of-sight ordering of object pairs from preference ratings

[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md):
Rabinowitz’s (1976) procedure: from each individual’s numerical rating
of each object it ranks the object pairs from most to least similar in a
way consistent with the multidimensional unfolding model. The result is
an ORDERING of the pairs (with ties), not a set of distances: it is the
input of a nonmetric scaling such as
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)
(`nmdsf(f$diss)`), which uses only the order.

``` r

R <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
           c(20, 60, 60, 60, 20))
f <- losord(R)
f$rank
#>      [,1] [,2] [,3]
#> [1,]    0    3    2
#> [2,]    3    0    1
#> [3,]    2    1    0
```

``` r

plot(f)
```

![](scaling_files/figure-html/losord-plot-1.png)

## Line-of-sight geometry of a pair of objects

[`losgeo()`](https://rootcoder007.github.io/crimlab/reference/losgeo.md):
For ideal points V_i of individuals and objects C_j in the plane, with
ratings r_ij = d(V_i, C_j) (Euclidean), computes in the core what
Rabinowitz (1976, Figures 1-3) draws for a pair (a, b): the line through
C_a and C_b, and per individual the difference \|r_ia - r_ib\| and the
sum r_ia + r_ib; and
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
of the ratings beside the true distances of all pairs.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws both.

``` r

set.seed(4)
V <- matrix(runif(400, -2, 2), 200)
C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
g <- losgeo(V, C, pair = c(1, 2))
c(g$dab, max(g$dif), min(g$sum))
#> [1] 2.061553 2.060800 2.061673
plot(g)
```

![](scaling_files/figure-html/losgeo-1.png)

``` r

plot(g)
```

![](scaling_files/figure-html/losgeo-plot-1.png)

## Monte Carlo design of the line-of-sight method

[`lossim()`](https://rootcoder007.github.io/crimlab/reference/lossim.md):
The simulation of Rabinowitz (1976, pp. 361-364): ratings of `nobj`
objects by `nind` individuals generated from distances in the plane
under three distributions, scored by three ways of ordering object pairs
(line of sight, sums of squared differences, Pearson correlations), each
followed by nonmetric scaling: his Tables 2 and 3, and the densities of
his Figure 5. Computed in the C++ core.

``` r

s <- lossim(nind = 150, nobj = 8)
s
#>                    los_rho los_det ssd_rho ssd_det cor_rho cor_det dsrho
#> Overlapping          0.984   0.986   0.927   0.841   0.878   0.860 0.893
#> Shifted              0.982   0.983   0.900   0.790   0.947   0.919 0.945
#> Stretched            0.962   0.963   0.923   0.873   0.839   0.719 0.840
#> LN Overlapping       0.978   0.981   0.873   0.711   0.852   0.793 0.887
#> LN Shifted           0.984   0.975   0.779   0.578   0.916   0.896 0.902
#> LN Stretched         0.986   0.977   0.858   0.674   0.809   0.664 0.728
#> Overlapping + E      0.904   0.833   0.898   0.782   0.826   0.680 0.625
#> Shifted + E          0.942   0.730   0.907   0.793   0.863   0.764 0.634
#> Stretched + E        0.804   0.732   0.941   0.946   0.761   0.644 0.607
#> LN Overlapping + E   0.806   0.777   0.802   0.550   0.791   0.612 0.342
#> LN Shifted + E       0.846   0.880   0.776   0.536   0.846   0.794 0.332
#> LN Stretched + E     0.838   0.704   0.776   0.644   0.788   0.586 0.400
plot(s)
```

![](scaling_files/figure-html/lossim-1.png)

``` r

plot(s)
```

![](scaling_files/figure-html/lossim-plot-1.png)

## Joint space of individuals and objects from line-of-sight ratings

[`losjnt()`](https://rootcoder007.github.io/crimlab/reference/losjnt.md):
The empirical analysis of Rabinowitz (1976, pp. 364-371) for any
ratings: the objects’ configuration from the line-of-sight order and
nonmetric scaling (his Figure 7), the individuals placed in it by
external unfolding (Figure 8), the regions of a vote with boundaries
parallel to the bisectors placed for the most correct predictions
(Figures 9-12), and the mean positions of groups with the correlation of
their mean ratings and distances (Table 4, Figure 13). Computed in the
C++ core.

``` r

set.seed(7)
C <- cbind(cos(1:6), sin(1:6)) * 2
V <- matrix(rnorm(200), 100)
D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
vote <- apply(D[, 1:3], 1, which.min)
j <- losjnt(R, vote = vote, grp = 1 + (V[, 1] > 0))
j$pcor
#> [1] 0.57
plot(j, which = "joint")
```

![](scaling_files/figure-html/losjnt-1.png)

``` r

plot(j)
```

![](scaling_files/figure-html/losjnt-plot-1.png)

## Nonmetric multidimensional scaling

[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md):
Kruskal’s nonmetric scaling: at each step the distances of the current
configuration are fitted by a monotone (isotonic, pool-adjacent-
violators) regression on the order of the dissimilarities, and one
SMACOF step
([`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md))
is taken towards the fitted disparities, until no coordinate moves by
`tol`. The stress is Kruskal’s stress-1 of the last step. The start is
normal from seed 42, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

``` r

set.seed(1)
D <- as.matrix(dist(matrix(rnorm(40), 10)))
nmdsf(D, maxit = 50)$stress
#> [1] 0.1259758
```

## Fit of a scaling by its eigenvalues

[`mdsfit()`](https://rootcoder007.github.io/crimlab/reference/mdsfit.md):
Fit of a scaling by its eigenvalues

``` r

mdsfit(c(4, 2, 1, 0.5))
#> mdsfit:
#>   fit    0.53330 0.26670 0.13330 0.06667
#>   cumfit 0.5333 0.8000 0.9333 1.0000
#>   ev     4.0 2.0 1.0 0.5
```

## INDSCAL: scaling with individual differences

[`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md):
The weighted Euclidean model of Carroll and Chang (1970), fitted as they
fit it: the double-centred scalar products of each individual are
decomposed by CANDECOMP (three-way alternating least squares) into a
common stimulus space and one weight per individual and dimension. The
loss of the alternating steps never increases.

``` r

set.seed(1)
X <- matrix(rnorm(20), 10)
D1 <- as.matrix(dist(X %*% diag(c(1, 0.5))))
D2 <- as.matrix(dist(X %*% diag(c(0.4, 1.2))))
indscl(list(D1, D2))$weights
#>           [,1]       [,2]
#> [1,] 0.2573689 0.54838299
#> [2,] 1.4824451 0.08774128
```

## Stress of an unfolding

[`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md):
Stress of an unfolding

``` r

set.seed(1)
unfstr(matrix(rnorm(6), 3), matrix(rnorm(8), 4), matrix(runif(12), 3))
#> unfstr:
#>   stress 32.263
```

## Least-squares metric unfolding

[`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md):
Metric unfolding of a respondent-by-stimulus matrix by alternating least
squares in the manner of Poole (1984): the stimuli are held fixed while
every respondent point moves, then the respondents are held fixed while
every stimulus point moves. Each move is one majorisation step towards
the point’s conditional least-squares position, so the stress
([`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md))
never increases. Missing cells are left out of the stress. Of `nstart`
normal starts (seed 42, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it) the lowest
stress is kept.

``` r

set.seed(1)
D <- matrix(runif(120), 20, 6)
D[3, 2] <- NA
mlsmu(D, nstart = 1, maxit = 50)$stress
#> [1] 4.238048
```

## SMACOF unfolding

[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md):
Unfolding by SMACOF (Borg and Groenen 2005, chapter 14): respondents and
stimuli are embedded in one space by Guttman transforms of the joint
configuration, with weight 1 between a respondent and a stimulus whose
dissimilarity is observed and 0 otherwise (within each set and for
missing cells). The stress never increases. The start is normal from
seed 42, as [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

``` r

set.seed(1)
smunf(matrix(runif(12), 3), maxit = 20)$stress
#> [1] 0.1938131
```

## Ideal points from an unfolding

[`ipsrec()`](https://rootcoder007.github.io/crimlab/reference/ipsrec.md):
In an unfolding the respondents’ coordinates are their ideal points
(Armstrong et al. 2021, section 4.5): the respondent coordinates as a
matrix.

``` r

set.seed(1)
u <- smunf(matrix(runif(12), 3), maxit = 20)
ipsrec(u$xr, u$xs)$ideal
#>             [,1]        [,2]
#> [1,]  0.20751956  0.07499894
#> [2,] -0.16793296  0.09178161
#> [3,] -0.02071292 -0.20733700
```

## Procrustes rotation

[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md):
The orthogonal rotation (a proper rotation: no reflection) that best
carries the centred configuration `X` onto the centred `target` in least
squares, the target’s centre added back (Gower and Dijksterhuis 2004).

``` r

set.seed(1)
A <- matrix(rnorm(20), 10)
procrs(A, A %*% matrix(c(0, 1, -1, 0), 2))$rotation
#>      [,1]          [,2]
#> [1,]    0 -1.000000e+00
#> [2,]    1 -1.110223e-16
```

## NOMINATE utilities and vote probabilities

[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md):
The Gaussian utility of Poole and Rosenthal (1985): legislator i gains U
= beta exp(-(1/2) sum_k w_k^2 (x_ik - z_jk)^2) from the outcome z_j; the
probability of a yea is the logistic function of the yea utility minus
the nay utility.

``` r

set.seed(1)
nomutl(matrix(rnorm(8), 4), matrix(rnorm(6), 3), matrix(rnorm(6), 3))$prob
#>             [,1]       [,2]         [,3]
#> [1,] 0.989937668 0.10357690 6.370307e-06
#> [2,] 0.990493247 0.99990393 4.484893e-02
#> [3,] 0.971693451 0.03457389 2.401618e-05
#> [4,] 0.008546933 0.05135459 2.061332e-02
```

## One NOMINATE vote probability

[`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md):
The probability of a yea of
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md)
for one legislator and one vote.

``` r

nompr(0.1, 0.3, -0.3)$prob
#> [1] 0.7018734
```

## NOMINATE log-likelihood and classification

[`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md):
NOMINATE log-likelihood and classification

``` r

set.seed(1)
v <- matrix(rbinom(20, 1, 0.5), 4, 5)
nomll(v, matrix(rnorm(4)), matrix(rnorm(5)), matrix(rnorm(5)))
#> nomll:
#>   loglik  -48.178
#>   gmp     0.6
#>   correct 12
#>   total   20
```

## DW-NOMINATE-style ideal points

[`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md):
A deterministic fixed-point fit in the Gaussian-utility family of Poole
and Rosenthal (1997): from normal starts (seed 42, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it), each
vote’s normal vector and midpoint follow the mean positions of its two
sides, and each legislator moves to the mean of the outcome locations
(midpoint plus or minus half the normal) of the sides taken, the cloud
shrunk into the unit ball, for `maxit` sweeps. The log-likelihood and
the share classified correctly use the probit of the Gaussian utility
difference with beta = 15 and equal dimension weights.

``` r

set.seed(1)
v <- matrix(rbinom(600, 1, 0.5), 20, 30)
dwnom(v, maxit = 20)$gmp
#> [1] 0.7033333
```

## Parametric bootstrap of ideal points

[`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md):
Standard errors of ideal points by the parametric bootstrap of Lewis and
Poole (2004): votes are simulated from the fitted logistic probabilities
(beta = 15 times the projection minus the cutpoint), absences kept, and
each legislator re-estimated by 20 gradient steps from the fitted point
plus normal noise of standard deviation 0.1. Draws come from `seed`, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

``` r

set.seed(1)
v <- matrix(rbinom(40, 1, 0.5), 5, 8)
f <- dwnom(v, maxit = 5)
nombt(v, f$ideal, f$normals, f$cuts, nboot = 5)$se
#>            [,1]       [,2]
#> [1,] 0.03927144 0.08696910
#> [2,] 0.07038480 0.10135607
#> [3,] 0.08214763 0.11470586
#> [4,] 0.06887660 0.13162676
#> [5,] 0.13492223 0.07540698
```

## Binary IRT likelihood

[`irtlik()`](https://rootcoder007.github.io/crimlab/reference/irtlik.md):
The log-likelihood of the votes under the probit item response model of
Clinton, Jackman and Rivers (2004), P(y_ij = 1) = Phi(beta_j’ x_i -
alpha_j) (clamped to \[10^{-10}, 1 - 10^{-10}\]), with the share of
votes classified correctly.

``` r

set.seed(1)
v <- matrix(rbinom(20, 1, 0.5), 4, 5)
irtlik(v, matrix(rnorm(4)), rep(0, 5), matrix(rnorm(5)))$loglik
#> [1] -22.8751
```

## EM estimation of binary IRT ideal points

[`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md):
The EM algorithm of Imai, Lo and Olmsted (2016) for the probit model
y^(\*)\_ij = alpha_j + beta_j’ x_i + e_ij, yea when y^\*\_{ij} \> 0,
with priors x_i ~ N(mu_x, s^2_x I) and (alpha_j, beta_j) ~ N(mu_b, s^2_b
I). The E-step replaces y^\* by its truncated-normal mean (untruncated
when absent); the M-step is the pair of ridge regressions; the fixed
point is the posterior mode. The default start is alpha = beta = 0 and x
from 50 steps of orthogonal iteration on the cross-product of the
column-centred +1/-1 votes.

``` r

set.seed(1)
x <- rnorm(20)
v <- matrix(rbinom(600, 1, pnorm(outer(x, rnorm(30)))), 20)
cor(irtem(v)$ideal[, 1], x)
#> [1] 0.8854776
```

## Posterior summaries of ideal-point draws

[`irtpst()`](https://rootcoder007.github.io/crimlab/reference/irtpst.md):
Means, standard deviations and central 95% intervals (R’s default
quantile, type 7) of a chain of ideal points, each draw first
standardised dimension by dimension when `std` is `TRUE` (location and
scale are not identified in IRT models; Jackman 2009).

``` r

set.seed(1)
irtpst(array(rnorm(100 * 5 * 2), c(100, 5, 2)))$mean
#>             [,1]         [,2]
#> [1,]  0.06747061 -0.008652293
#> [2,] -0.06792212 -0.144214340
#> [3,]  0.01295946  0.064296854
#> [4,]  0.07157441  0.079645425
#> [5,] -0.08408237  0.008924354
```

## Clinton-Jackman-Rivers Bayesian IRT

[`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md):
The probit ideal-point model P(y_ij = 1) = Phi(beta_j’ x_i - alpha_j)
with priors x_i ~ N(0, I) and (alpha_j, beta_j) ~ N(0, v I) (Clinton,
Jackman and Rivers 2004), by the Gibbs sampler of Albert and Chib
(1993): latent utilities from truncated normals, then every (alpha_j,
beta_j) and every x_i from its normal full conditional. Every draw is an
inverse normal of a uniform of Philox4x32-10 (Salmon et al. 2011), sweep
t on stream t of key `seed`, so a chain is the same on every platform.
The default start is the posterior mode of
[`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md).

``` r

votes <- rbind(c(1, 1, 0, 0), c(1, 1, 1, 0), c(0, 1, 1, 1),
               c(0, 0, 1, 1), c(1, 0, 0, 0))
round(cjrirt(votes, nsamp = 50, burn = 10)$ideal, 3)
#>        [,1]
#> [1,] -1.209
#> [2,] -0.508
#> [3,]  0.358
#> [4,]  0.859
#> [5,] -0.904
```

## Bayesian Aldrich-McKelvey scaling

[`bamscl()`](https://rootcoder007.github.io/crimlab/reference/bamscl.md):
Respondent i places stimulus j at z_ij ~ N(a_i + b_i zhat_j, 1 / (tau_i
tau_j)): a respondent’s shift and stretch of the common positions z_hat,
with noise whose precision factors into a respondent and a stimulus part
(Hare et al. 2015). Priors: a_i, b_i ~ U(-100, 100), tau_j ~ G(0.1,
0.1), tau_i ~ G(g_a, g_b) with g_a, g_b ~ G(0.1, 0.1), and z_hat the
standardised z^(*) ~ N(0, 1), the `polarity` stimulus restricted to the
left. Gibbs sampling: a_i and b_i from truncated normals, the precisions
and g_b from conjugate gammas, g_a and each z^*\_j by slice sampling
(Neal 2003). Draws come from `seed`, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it; rows with
no placement are dropped.

``` r

# 40 simulated respondents place four stimuli
set.seed(1)
zt <- c(-1, -0.3, 0.4, 1.2)
Z <- rnorm(40, 0, 0.5) + outer(runif(40, 0.5, 1.5), zt) +
  matrix(rnorm(160, 0, 0.3), 40, 4)
round(bamscl(Z, nsamp = 100, burn = 50)$zeta, 2)
#> [1] -1.14 -0.42  0.40  1.16
```

## Bayesian metric multidimensional scaling

[`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md):
Each observed dissimilarity is lognormal about the distance between the
two objects’ coordinates, log delta_ij ~ N(log d_ij, 1 / tau), with x_ik
~ N(0, 10^2) and tau ~ U(0, 10) (Bakker and Poole 2013). Coordinates are
slice sampled one at a time (Neal 2003), tau drawn from its truncated
gamma; the chain starts from classical scaling plus small normal noise.
The likelihood is unchanged by translation, rotation and reflection, so
every draw is aligned (translation and rotation) onto the posterior
mean. Zero, negative or missing dissimilarities are left out. Draws come
from `seed`, as [`set.seed()`](https://rdrr.io/r/base/Random.html) takes
it.

``` r

set.seed(1)
D <- as.matrix(dist(matrix(rnorm(16), 8)))
f <- bmdsf(D, nsamp = 50, burn = 50)
cor(f$dist[upper.tri(D)], D[upper.tri(D)])
#> [1] 0.9757443
```

## Bayesian unfolding

[`bunfld()`](https://rootcoder007.github.io/crimlab/reference/bunfld.md):
The lognormal model of
[`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md)
for a respondent-by-stimulus matrix: log delta_ij ~ N(log \|\|x_i -
z_j\|\|, 1 / tau), N(0, 10^2) priors on every coordinate and tau ~ U(0,
10) (Bakker and Poole 2013). Feeling thermometers T on 0-100 enter as
delta = (100 - T) / 50. Given the stimuli the respondents are
independent, and the other way round, so each block is slice sampled at
once, dimension by dimension; draws are aligned on the stimuli. The
chain starts from the singular value decomposition of the centred
matrix. Draws come from `seed`, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

``` r

set.seed(1)
S <- matrix(runif(8, -0.5, 0.5), 4)
R <- matrix(runif(60, -0.5, 0.5), 30)
D <- sqrt(outer(R[, 1], S[, 1], "-")^2 + outer(R[, 2], S[, 2], "-")^2)
f <- bunfld(D, nsamp = 50, burn = 50)
cor(as.numeric(f$dist), as.numeric(D))
#> [1] 0.9766247
```

## Alpha-NOMINATE

[`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md):
Legislator i votes yea on roll call j with probability Phi(u_ij), u_ij =
Q_ij + alpha (G_ij - Q_ij), where Q is the quadratic and G the Gaussian
utility difference of the distances to the yea and nay outcomes, with
weight 0.5 (Carroll et al. 2013): alpha = 1 is Gaussian utility, alpha =
0 quadratic. beta has a flat prior on (0, Inf), alpha on \[0, 1\];
coordinates carry the hierarchical penalty -x’Sx/2 with S redrawn each
sweep from an inverse Wishart. Every coordinate, beta and alpha are
slice sampled (Neal 2003: width 8, at most 3 steps out); starts are
uniform on (-1, 1), beta = 10, alpha = 0.7. Each draw is then centred on
its legislators and rotated onto the posterior mean, the `polarity`
legislator positive. Roll calls whose minority side is below `lop` and
legislators with fewer than `minvotes` votes are dropped first. Draws
come from `seed`, as [`set.seed()`](https://rdrr.io/r/base/Random.html)
takes it.

``` r

# 20 simulated legislators on a line, 30 roll calls, some votes flipped
set.seed(1)
x <- seq(-1, 1, length.out = 20)
V <- outer(x, runif(30, -0.7, 0.7), ">") * 1
flip <- sample(length(V), 30)
V[flip] <- 1 - V[flip]
f <- anomin(V, nsamp = 20, burn = 10, minvotes = 10, polarity = 20)
f$alpha
#> [1] 0.9071232
```

## Ordinal IRT (ordinal factor model)

[`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md):
Each ordinal response is a thresholded latent normal, y^(*)*ij =
lambda_j0 + lambda_j’ phi_i + e_ij, y*{ij} = c when gamma\_(j,c-1) \<
y^(*)*ij \<= gamma*(j,c), with gamma_j1 = 0, phi_i ~ N(0, I), loadings
lambda_j ~ N(0, I / L_0) and a flat prior on the free cutpoints (Quinn
2004). Each sweep updates the free cutpoints of every item by the
Metropolis-Hastings step of Cowles (1996) with y^\* integrated out (step
sizes tuned during the burn-in only), then draws y^\*, the loadings and
the ideal points from their full conditionals. The chain starts from the
leading principal components of the mean-filled responses. Each draw is
reflected so the first item loads positively (rotated onto the first
draw with several dimensions). Draws come from `seed`, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

``` r

set.seed(1)
th <- rnorm(60)
Y <- matrix(cut(outer(th, runif(6, 0.8, 1.5)) + rnorm(360),
                c(-Inf, -0.5, 0.5, Inf), labels = FALSE), 60, 6)
f <- ordirt(Y, nsamp = 50, burn = 50)
cor(f$ideal[, 1], th)
#> [1] 0.8995402
```

## Dynamic IRT (ideal points that drift)

[`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md):
The one-dimensional dynamic item response model of Martin and Quinn
(2002), made for courts: a vote is cast when z_jk = -alpha_k + beta_k
theta\_(j,t(k)) + epsilon_jk \> 0; the ideal points follow a random
walk, theta\_(j,0) ~ N(e_0, E_0), theta\_(j,t) ~ N(theta\_(j,t-1),
tau^2_j); alpha_k ~ N(a_0, 1/A_0), beta_k ~ N(b_0, 1/B_0). Each sweep
draws the latent utilities, every case’s (alpha, beta), every justice’s
path by forward filtering and backward sampling and, when `c0` and `d0`
are positive, the evolution variances from IG((c_0 + T)/2, (d_0 +
SS)/2). A draw is reflected whenever the `anchor` member’s mean ideal
point is negative. The chain starts from the first principal component
of the votes. Draws come from `seed`, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

``` r

# 12 simulated justices over three terms of 15 cases
set.seed(7)
period <- rep(1:3, each = 15)
walk <- function(s) s + cumsum(c(0, rnorm(2, 0, 0.3)))
truth <- t(vapply(rnorm(12), walk, numeric(3)))
p <- pnorm(-rep(rnorm(45, 0, 0.5), each = 12) +
  rep(rnorm(45, 1.5, 0.5), each = 12) * truth[, period])
V <- matrix(rbinom(length(p), 1, p), 12)
f <- dynirt(V, period, nsamp = 100, burn = 50)
cor(as.numeric(f$theta), as.numeric(truth))
#> [1] 0.9013526
```

## Anchoring vignettes

[`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md):
The nonparametric DIF-corrected self-assessment C of King et al. (2004):
each respondent’s self-rating is placed relative to that respondent’s
own ratings of the vignettes, taken in the order the researcher assumes
(the columns of `V`, lowest first). Ties and order violations among the
vignette ratings make C an interval \[Cs, Ce\], as defined by Wand, King
and Lau (2011).

``` r

set.seed(1)
a <- anchv(sample(1:5, 30, TRUE), matrix(sample(1:5, 90, TRUE), 30))
table(a$cs, a$ce)
#>    
#>     1 2 4 5 6 7
#>   1 8 0 1 1 4 1
#>   2 0 2 0 0 0 2
#>   3 0 0 0 0 0 1
#>   4 0 0 0 0 1 0
#>   5 0 0 0 3 0 0
#>   7 0 0 0 0 0 6
```

## Bootstrap of scaling positions

[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md):
Standard errors and percentile intervals of Aldrich-McKelvey stimulus
positions
([`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md))
or Basic Space weights
([`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md),
first dimension, of the matrix or of its transpose) by resampling
respondents with replacement (Efron and Tibshirani 1993). Draws come
from `seed`, as [`set.seed()`](https://rdrr.io/r/base/Random.html) takes
it.

``` r

set.seed(1)
Z <- matrix(rnorm(100), 20, 5) + rep(1:5, each = 20)
scboot(Z, nboot = 10)$se
#> [1] 0.09608788 0.13468426 0.07181819 0.09641240 0.07822528
```

## Normal vector of an outside measure

[`nrmvec()`](https://rootcoder007.github.io/crimlab/reference/nrmvec.md):
Projects an outside measure (a judge’s party, a legislator’s vote share)
into an ideal-point space: the least-squares regression of the measure
on the coordinates, its slopes scaled to unit length give the direction
along which the measure rises, with its angle and the R^2 (Armstrong et
al. 2021, section 2.6).

``` r

set.seed(1)
nrmvec(matrix(rnorm(20), 10), rnorm(10))$degrees
#> [1] 153.4453
```

## Cutting lines of votes in two dimensions

[`cutlns()`](https://rootcoder007.github.io/crimlab/reference/cutlns.md):
The ends of each vote’s cutting line n_1 x + n_2 y = c across the
horizontal range `xlim` (or from -10 to 10 vertically when the line is
vertical), its midpoint and the angle of its normal: the lines of a
Coombs mesh (Poole 2005). The plot itself is not drawn here.

``` r

set.seed(1)
cutlns(matrix(rnorm(6), 3), c(0.1, -0.2, 0))$ends
#>      [,1]        [,2] [,3]       [,4]
#> [1,]   -1 -0.33000699    1  0.4553768
#> [2,]   -1 -0.04963973    1 -1.1642922
#> [3,]   -1  1.01847753    1 -1.0184775
```

## Wordfish: positions from word counts

[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md):
The Poisson scaling model of Slapin and Proksch (2008), y_ij ~
Poisson(exp(psi_i + alpha_j + beta_j omega_i)), for documents
(judgments, briefs, platforms) by their word counts: alternating Newton
steps on the document positions omega (standardised after each sweep,
the word parameters adjusted to keep the linear predictor) and on the
word parameters, from normal starts (seed 42, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it), until the
positions change by a relative `tol`. The sign of the scale is
arbitrary.

``` r

set.seed(1)
wrdfsh(matrix(rpois(600, 5), 20), maxit = 20)$pos
#>  [1]  1.15570659  0.25111445  0.01650556 -1.49106129  0.13088144 -1.07365520  1.05617759
#>  [8] -0.83530154 -0.99936159  0.25353260 -0.31732379 -1.84826884 -0.20769336  1.06437931
#> [15]  1.98755859  0.68871590  0.01462927 -0.99868738  1.10180015  0.05035155
```

## Additive constant for Euclidean dissimilarities

[`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md):
The smallest constant c that, added to every dissimilarity off the
diagonal, makes the matrix Euclidean: the distances of points in at most
n - 2 dimensions (Cailliez 1983; Borg and Groenen 2005, section 19.3);
or, with `type = "ma"`, the statistical constant of Messick and Abelson
(1956) for fallible data in `ndim` dimensions (Borg and Groenen 2005,
section 19.4).

``` r

# Borg and Groenen (2005), Table 19.1: arcs on a unit circle
D <- matrix(c(0, pi, pi / 4, pi / 2, pi, 0, 3 * pi / 4, pi / 2,
              pi / 4, 3 * pi / 4, 0, 3 * pi / 4,
              pi / 2, pi / 2, 3 * pi / 4, 0), 4)
addcst(D)$c
#> [1] 1.290844
# section 19.4: a grid of nine points, distances minus 1
X <- expand.grid(1:3, 1:3)
G <- as.matrix(dist(X)) - 1
diag(G) <- 0
addcst(G, type = "ma", c0 = 4, maxit = 1)$roots
#> [1] -0.5506340  0.9969431
```

## Models of asymmetric proximities

[`asymds()`](https://rootcoder007.github.io/crimlab/reference/asymds.md):
Two models of Borg and Groenen (2005, chapter 23) for a square table of
proximities that is not symmetric (calls from one district to another,
offenders moving between areas, transfers between units). `"gower"`
splits the table into its symmetric and skew-symmetric parts and
decomposes the skew-symmetric part into bimensions (Gower 1977);
`"slide"` fits the slide-vector model (De Leeuw and Heiser 1982, Zielman
and Heiser 1993): distances in one configuration plus a common shift.

``` r

# Borg and Groenen (2005), eq. 23.4: four Morse codes
P <- matrix(c(92, 5, 4, 8, 4, 84, 38, 62, 6, 37, 87, 17, 13, 31, 17, 88),
            4)
asymds(P)$sv
#> [1] 15.7219108  0.9063784
set.seed(1)
x <- matrix(rnorm(12), 6)
P2 <- as.matrix(dist(rbind(x + rep(c(0.5, 0), each = 6), x)))[1:6, 7:12]
asymds(P2, model = "slide")$slide
#> [1] 0.4770512 0.1493577
```

## Correspondence analysis

[`corran()`](https://rootcoder007.github.io/crimlab/reference/corran.md):
Correspondence analysis of a two-way table of counts (offences by area,
charges by court) or other non-negative numbers: the rows and columns as
points whose distances are chi-square distances between profiles, with
the inertia of each axis and the contributions of each point (Borg and
Groenen 2005, section 24.2; Greenacre 1984).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the map.

``` r

# Borg and Groenen (2005), Table 24.3: seats by country and faction
tbl <- matrix(c(8, 39, 25, 3, 13, 9, 30, 11, 2, 10, 7, 6, 39, 1, 2), 5,
              dimnames = list(c("BE", "DE", "IT", "LU", "NL"),
                              c("CD", "Soc", "Other")))
ca <- corran(tbl)
ca$share
#> [1] 0.97529295 0.02470705
plot(ca)
```

![](scaling_files/figure-html/corran-1.png)

``` r

plot(ca)
```

![](scaling_files/figure-html/corran-plot-1.png)

## Generalised Procrustes analysis

[`gproc()`](https://rootcoder007.github.io/crimlab/reference/gproc.md):
Fits K configurations of the same n points (one MDS per respondent, per
year, per city) to each other by rotations and reflections, dilations
and translations, so that each is as close as possible to the others;
the centroid is their common configuration (Borg and Groenen 2005,
section 21.3).

``` r

set.seed(1)
Z <- matrix(rnorm(20), 10)
r <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
X <- lapply(1:3, function(k) {
  2 * k * Z %*% r(k) + k + matrix(rnorm(20, sd = 0.05), 10)
})
g <- gproc(X)
g$scale
#> [1] 2.149806 1.081520 0.720082
plot(g)
```

![](scaling_files/figure-html/gproc-1.png)

``` r

plot(g)
```

![](scaling_files/figure-html/gproc-plot-1.png)

## Bootstrap confidence regions for an MDS solution

[`mdsbt()`](https://rootcoder007.github.io/crimlab/reference/mdsbt.md):
The procedure of Jacoby and Armstrong (2014): the respondents (rows of
`V`) are resampled with replacement, the dissimilarities between the
stimuli (columns) are computed again from each resample, the MDS is
refitted, each replicate is brought onto the full-data configuration by
a Procrustean similarity transformation, and each stimulus gets a
confidence ellipsoid from the covariance of its replicates.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
ellipses.

``` r

set.seed(1)
V <- matrix(rnorm(300, rep(c(0, 1, 3, 4, 6), each = 60)), 60)
b <- mdsbt(V, nboot = 30)
b$se
#>            [,1]      [,2]
#> [1,] 0.08310959 0.2042893
#> [2,] 0.07889022 0.2777323
#> [3,] 0.10509602 0.3943397
#> [4,] 0.10989894 0.1801641
#> [5,] 0.08622679 0.1640870
plot(b)
```

![](scaling_files/figure-html/mdsbt-1.png)

``` r

plot(b)
```

![](scaling_files/figure-html/mdsbt-plot-1.png)

## Unidimensional scaling

[`udscl()`](https://rootcoder007.github.io/crimlab/reference/udscl.md):
Metric scaling in one dimension (Borg and Groenen 2005, section 13.5):
with m = 1 stress depends on the order of the points, so the problem is
combinatorial, and SMACOF stops at one of many local minima. The order
is searched by local pairwise interchange from the order of the first
classical-scaling dimension and from `nstart` random orders;
`exact = TRUE` tries every order (at most 10 objects).

``` r

x <- c(0, 1, 3, 6, 10)
D <- abs(outer(x, x, "-")) + 0.1 * (1 - diag(5))
udscl(D)$coords
#> [1] -4.08 -3.04 -1.00  2.04  6.08
udscl(D, exact = TRUE)$order
#> [1] 1 2 3 4 5
```

## Vector model of unfolding

[`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md):
Tucker’s vector model for preferences or ratings of objects by
individuals: the objects are points and each individual a direction, so
that the projections of the points on an individual’s direction
reproduce that individual’s preferences (Borg and Groenen 2005, section
16.2). With `xs` the object configuration is given and only the
directions are fitted (external analysis).

``` r

set.seed(1)
P <- matrix(rnorm(40), 8)
v <- vecunf(P, ctr = TRUE)
v$fit
#> [1] 0.6595001
plot(v)
```

![](scaling_files/figure-html/vecunf-1.png)

``` r

u <- vecunf(P, ctr = TRUE, unit = TRUE)
c(u$rss0, u$rss)
#> [1] 21.32937 10.84277
```

``` r

plot(u)
```

![](scaling_files/figure-html/vecunf-plot-1.png)

## Weighted Euclidean biplot

[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md):
Approximates any dissimilarity between the rows (cases) of a data matrix
by a weighted Euclidean distance, estimating one weight per variable,
and then draws the biplot of the weighted data with the decomposition of
its inertia into axes, cases and variables (Greenacre and Groenen 2016).
The weights show how much each variable counts in the dissimilarity
chosen.

``` r

set.seed(1)
P <- prop.table(matrix(rpois(60, 20), 12), 1)
D <- acos(pmin(sqrt(P) %*% t(sqrt(P)), 1))  # Bhattacharyya distance
b <- webip(P, D)
b$w
#> [1] 1.104009 1.129687 1.193149 1.172844 1.089624
plot(b)
```

![](scaling_files/figure-html/webip-1.png)

``` r

plot(b)
```

![](scaling_files/figure-html/webip-plot-1.png)

## Plot a comparison of minimisation methods

[`?plot.smxcmp`](https://rootcoder007.github.io/crimlab/reference/plot.smxcmp.md):
Box plots of the stress-1 of the random starts, one box per method
(`smxcmp`), or per Minkowski exponent in one panel per method for one
dimensionality (`smxsim`; the layout of Groenen, Heiser and Meulman
1999, Figures 6-8), from the box statistics the core computed.

``` r

set.seed(2)
D <- as.matrix(dist(matrix(runif(20), 10)))
plot(smxcmp(D, nstart = 5, smooth = 5))
```

![](scaling_files/figure-html/plot-smxcmp-1.png)

## Plot the tunnelling function and iterative majorization on a line

[`?plot.smxtnl`](https://rootcoder007.github.io/crimlab/reference/plot.smxtnl.md):
Draws, from the numbers
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
computed in the core, the shapes of Groenen and Heiser (1996):
`which = "slice"`, their Figure 2, the logarithm of the tunnelling
function on the line from the first local minimum X\* (t = 0, the pole)
through the end Xo of the first tunnelling step (t = 1, a zero) and
beyond (towards the horizon); `which = "major"`, their Figure 1, the
stress on that line with two SMACOF majorizing functions, touching at t0
and at the minimum t1 of the first.

``` r

D <- matrix(1 / sqrt(6), 4, 4)
diag(D) <- 0
r <- smxtnl(D, X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 1)
plot(r, which = "slice")
```

![](scaling_files/figure-html/plot-smxtnl-1.png)

``` r

plot(r, which = "major")
```

![](scaling_files/figure-html/plot-smxtnl-2.png)

``` r

plot(r)
```

![](scaling_files/figure-html/plot-smxtnl-plot-1.png)

## Plot the tuning experiment of the tunnelling step

[`?plot.smxtun`](https://rootcoder007.github.io/crimlab/reference/plot.smxtun.md):
A perspective plot of the iterations against 1/lambda and omega, as
Groenen and Heiser (1996), Figure 3.

``` r

g <- as.matrix(expand.grid(1:3, 1:3))
set.seed(3)
r <- smxtun(as.matrix(dist(g)), X = matrix(rnorm(18), 9),
            lambda = 1 / c(2, 3, 4), omega = c(1, 2), tmax = 200)
plot(r)
```

![](scaling_files/figure-html/plot-smxtun-1.png)

``` r

plot(r)
```

![](scaling_files/figure-html/plot-smxtun-plot-1.png)

## Plot the local minima of random starts

[`?plot.smxloc`](https://rootcoder007.github.io/crimlab/reference/plot.smxloc.md):
From the numbers
[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md)
computed in the core: `which = "hist"`, a histogram of the stress of the
distinct local minima (Groenen and Heiser 1996, Figure 4); `"minima"`,
the nine best configurations with their stress and percentage of starts
(Figure 5); `"config"`, the best one with labels (Figure 6).

``` r

set.seed(4)
D <- as.matrix(dist(matrix(runif(16), 8))) * exp(rnorm(64, sd = 0.3))
r <- smxloc((D + t(D)) / 2, nstart = 20, anchor = 1:3)
plot(r, which = "hist")
```

![](scaling_files/figure-html/plot-smxloc-1.png)

``` r

plot(r, which = "minima")
```

![](scaling_files/figure-html/plot-smxloc-2.png)

``` r

plot(r)
```

![](scaling_files/figure-html/plot-smxloc-plot-1.png)

## Print a simulation of minimisation methods in the paper’s layout

[`?print.smxsim`](https://rootcoder007.github.io/crimlab/reference/print.smxsim.md):
Print a simulation of minimisation methods in the paper’s layout

``` r

print(smxsim(n = 6, p = c(1, 2), nstart = 3, smooth = 3), table = "min")
#>  p n e q=1 smooth q=1 smacof q=1 kyst q=2 smooth q=2 smacof q=2 kyst
#>  2 6 0      0.011       0.13        0          0          0        0
```

## Print the local-minimum simulation in the paper’s layout

[`?print.smxlsm`](https://rootcoder007.github.io/crimlab/reference/print.smxlsm.md):
Print the local-minimum simulation in the paper’s layout

``` r

print(smxlsm(n = 5, ndim = 1:2, err = c(0, 50), nstart = 5))
#> Local minima (starts in the lowest), Minkowski p = 2 
#>  ndim n    0%   50%
#>     1 5 5 (1) 5 (1)
#>     2 5 1 (5) 1 (5)
```

## Plot a perspective surface

[`?plot.srf3d`](https://rootcoder007.github.io/crimlab/reference/plot.srf3d.md):
Draws the geometry of
[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
(or, through the methods below, of the surfaces of
[`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md)
and
[`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md))
with base graphics: the same facets, edges, contours, ticks and labels
the command line’s `plotsvg` draws. `type = "contour"` draws the contour
lines in the plane instead.

``` r

g <- seq(-2, 2, length.out = 21)
plot(srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2)))
```

![](scaling_files/figure-html/plot-srf3d-1.png)

## Plot a shape fit

[`?plot.shpfit`](https://rootcoder007.github.io/crimlab/reference/plot.shpfit.md):
`which = "fit"` draws the points with the fitted circle, ellipse,
square, rectangle or rhombus and its centre (as in Figures 7 and 8 of
Van Deun and Groenen 2005); `"contour"` draws the contours of the
variance of the distances, L(x) / n, over the centre with the weights
and rotation held at the fit; `"surface"` the same as a shaded
perspective surface with the contours on the floor and the points as
stars (their Figure 2), and with `x0` also the quadratic majoriser at
`x0` (their Figure 3); both through
[`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md).

``` r

z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
plot(shpfit(z), z)
```

![](scaling_files/figure-html/plot-shpfit-1.png)

## Plot the circle-fit comparisons

[`?plot.shpnr`](https://rootcoder007.github.io/crimlab/reference/plot.shpnr.md):
`shpnr`: the final L / n by start as two shaded surfaces, Newton-Raphson
above and majorisation below, the points as stars (Van Deun and Groenen
2005, Figure 4). `shpsim`: per coverage angle, box plots of the distance
to the true centre by number of points on a log scale, for one error
level (their Figures 5 and 6).

``` r

z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
plot(shpnr(z, step = 4, nstart = 50))
```

![](scaling_files/figure-html/plot-shpnr-1.png)

## Plot a line-of-sight ordering

[`?plot.losord`](https://rootcoder007.github.io/crimlab/reference/plot.losord.md):
Left: the adequacy DISCRIM \* DENSE^EXPO of each row of Bhat examined,
the row used marked. Right: the ranks of the pairs by the cumulative
sums against those by the cumulative differences at that row, whose
Spearman correlation is `rho` (Rabinowitz 1976, “Goodness of fit”). The
paper has no figure of these.

``` r

R <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
           c(20, 60, 60, 60, 20))
plot(losord(R))
```

![](scaling_files/figure-html/plot-losord-1.png)

## Plot a line-of-sight geometry

[`?plot.losgeo`](https://rootcoder007.github.io/crimlab/reference/plot.losgeo.md):
Panel 1: the ideal points (dots, labelled with `vlab`), the objects
(labelled circles) and, with `line`, the line through the pair (dashed),
its segment (solid) and, filled, the individuals with the largest
difference and the smallest sum: the drawing of Rabinowitz (1976),
Figures 1-3, on data (his Figures 2 and 3 have no line: `line = FALSE`).
Panel 2:
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)’s
order of the pairs against their true distances. Every position comes
from the core result (`lx`, `ly`, `lv`, `box`).

``` r

set.seed(4)
V <- matrix(runif(400, -2, 2), 200)
C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
plot(losgeo(V, C))
```

![](scaling_files/figure-html/plot-losgeo-1.png)

``` r

# Rabinowitz's Figure 1: X, Y on the line through A and B
g <- losgeo(rbind(c(-3, 3), c(-2.3, 2.6), c(1.2, 0.6), c(1, -1)),
            rbind(c(-2, 2), c(2, -2)))
plot(g, which = 1, vlab = c("X", "X'", "Y'", "Y"), clab = c("A", "B"))
```

![](scaling_files/figure-html/plot-losgeo-2.png)

## Plot the distributions of the line-of-sight simulation

[`?plot.lossim`](https://rootcoder007.github.io/crimlab/reference/plot.lossim.md):
Rabinowitz (1976), Figure 5: one panel per distribution, the ellipses
holding probability 1/2 of the objects (solid) and the individuals
(dashed), from the core result.

``` r

plot(lossim(nind = 50, nobj = 6))
```

![](scaling_files/figure-html/plot-lossim-1.png)

## Plot a line-of-sight joint space

[`?plot.losjnt`](https://rootcoder007.github.io/crimlab/reference/plot.losjnt.md):
`which = "config"`: the objects (Rabinowitz 1976, Figure 7); `"joint"`:
individuals and objects with the boundaries of the vote’s regions
(Figures 8 and 12; `sub` one vote’s individuals, Figures 9-11);
`"groups"`: the mean positions of the groups (Figure 13), labelled by
`glab`. Every position comes from the core result.

``` r

set.seed(7)
C <- cbind(cos(1:6), sin(1:6)) * 2
V <- matrix(rnorm(200), 100)
D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
j <- losjnt(R, vote = apply(D[, 1:3], 1, which.min))
plot(j, which = "config")
```

![](scaling_files/figure-html/plot-losjnt-1.png)

``` r

plot(j)
```

![](scaling_files/figure-html/plot-losjnt-plot-1.png)
