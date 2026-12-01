# Multiscale geographically weighted regression

Geographically weighted regression in which each covariate has its own
bandwidth (MGWR): an effect that varies only at the scale of the whole
city gets a wide kernel, one that changes from block to block a narrow
one, instead of one bandwidth for all as in
[`gtwreg()`](https://rootcoder007.github.io/crimlab/reference/gtwreg.md).

## Usage

``` r
mgwreg(y, x, u, v, cons = TRUE, bw = NULL, nmin = 10, tol = 1e-05, maxit = 200)

# S3 method for class 'mgwreg'
plot(x, ..., which = ncol(x$coef), main = NULL, pal = NULL)
```

## Arguments

- y:

  The response: finite numbers.

- x:

  The covariates: a numeric matrix or data frame, one row per value of
  `y`.

- u, v:

  The planar coordinates of the observations.

- cons:

  `TRUE` to add a column of ones (named `(Intercept)`).

- bw:

  `NULL` to search, or one whole number of neighbours per column
  (intercept first).

- nmin:

  The smallest number of neighbours searched. Default 10.

- tol, maxit:

  The convergence tolerance and the most rounds of each backfitting run:
  `1e-5` and 200 by default.

- ...:

  Passed on to
  [`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md).

- which:

  The covariate whose local coefficients are drawn: a name or number; by
  default the last.

- main, pal:

  Title and palette as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md).
  `NULL`, the defaults, give the default title and the session palette.

## Value

A list of class `mgwreg`: `coef`, `se` (matrices, one row per
observation and one column per covariate), `bw`, `enp` (named by
covariate), `fitted`, `resid`, `trs`, `sigma2`, `rss`, `r2`, `aicc`,
`iter` (rounds of the two runs), `conv`, and `u`, `v` (the coordinates,
for the map).

[`plot()`](https://rdrr.io/r/graphics/plot.default.html): what
[`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
returns, invisibly.

## Setting and notation

Observations \\i = 1, \dots, n\\ at planar locations \\(u_i, v_i)\\ with
response \\y_i\\ and covariates \\x\_{ij}\\, \\j = 1, \dots, p\\ (the
first a column of ones with `cons = TRUE`). The model is \$\$y_i =
\sum\_{j=1}^p \beta\_{j}(u_i, v_i)\\ x\_{ij} + \varepsilon_i, \qquad
\varepsilon_i \sim (0, \sigma^2)\\ \text{independent},\$\$ each surface
\\\beta_j\\ smooth at its own scale. The kernel is the adaptive bisquare
with \\b_j\\ nearest neighbours (the point itself included): with
\\d\_{i(b)}\\ the distance from \\i\\ to its \\b\\-th nearest point,
\\w\_{ik} = (1 - (d\_{ik}/d\_{i(b)})^2)^2\\ for \\d\_{ik} \< d\_{i(b)}\\
and 0 otherwise.

## Estimator

Backfitting (Fotheringham, Yang and Kang 2017): from the least-squares
fit, for each \\j\\ in turn the partial residual \\r^{(j)} = y -
\sum\_{k \ne j} f_k\\ (\\f_k = x_k \circ \hat\beta_k\\) is smoothed by
the univariate GWR \$\$\hat\beta_j(i) = \frac{\sum_k w\_{ik} x\_{kj}
r^{(j)}\_k}{\sum_k w\_{ik} x\_{kj}^2},\$\$ with \\b_j\\ chosen (unless
`bw` is given) by a golden-section search over whole numbers in
\\\[n\_{\min}, n\]\\ minimising the AICc of that univariate fit, until
the score of change \\\sqrt{\sum_j \lVert f_j^{new} - f_j^{old} \rVert^2
/ \lVert \sum_j f_j^{new} \rVert^2}\\ is below `tol`. With these
bandwidths fixed the backfitting is run again from the least-squares fit
tracking the operators \\C_j\\ with \\\hat\beta_j = C_j y\\: \\C_j
\leftarrow A_j (I - S + R_j)\\, \\R_j = \mathrm{diag}(x_j) C_j\\, \\S =
\sum_j R_j\\, \\A_j\\ the univariate smoother (Yu et al. 2020); `coef`
is \\C_j y\\ from this second run.

## Variance and criteria

\\\mathrm{tr}(S)\\ is the effective number of parameters,
\\\mathrm{ENP}\_j = \mathrm{tr}(R_j)\\ that of covariate \\j\\;
\\\hat\sigma^2 = RSS / (n - \mathrm{tr}(S))\\;
\\\mathrm{se}(\hat\beta_j(i)) = \hat\sigma \sqrt{\sum_k C_j\[i,k\]^2}\\
(the bandwidths taken as fixed); \$\$AICc = n \log(RSS/n) + n
\log(2\pi) + n \frac{n + \mathrm{tr}(S)}{n - 2 - \mathrm{tr}(S)}.\$\$
The local t values `coef / se` are many correlated tests: Yu et al.
(2020) suggest the level \\\alpha p / \mathrm{ENP}\_j\\ for covariate
\\j\\ (not applied here).

## Algorithm

Distances are sorted once per point (\\O(n^2 \log n)\\); a univariate
fit costs \\O(n b)\\, a search about 20 fits; the tracking run \\O(p n^2
b)\\ per round and \\p n^2\\ doubles of memory, so \\n\\ is capped near
a few thousand. `conv` is `FALSE` when either run stops at `maxit`.

## Assumptions and failure cases

The bandwidths are estimated, but the standard errors treat them as
known. The search finds a local minimum of the AICc. Rescaling a
covariate rescales its coefficients and leaves the fit and its bandwidth
unchanged. Collinear columns, and a covariate that is 0 in a whole
neighbourhood, are refused. Missing values are refused. No Gaussian or
fixed-distance kernel; planar coordinates only.

## Relation to other software

Same model, kernel and criterion as `mgwr` (Python, Oshan et al. 2019)
with `fixed = False`, `kernel = "bisquare"`, `criterion = "AICc"`,
`init` the least-squares fit and unstandardised variables (mgwr's
examples standardise them first), and as `GWmodel::gwr.multiscale()`
with adaptive bisquare kernels.

## References

Fotheringham, A. S., Yang, W. and Kang, W. (2017). Multiscale
geographically weighted regression (MGWR). *Annals of the American
Association of Geographers*, 107(6), 1247-1265.
[doi:10.1080/24694452.2017.1352480](https://doi.org/10.1080/24694452.2017.1352480)

Yu, H., Fotheringham, A. S., Li, Z., Oshan, T., Kang, W. and Wolf, L. J.
(2020). Inference in multiscale geographically weighted regression.
*Geographical Analysis*, 52(1), 87-106.
[doi:10.1111/gean.12189](https://doi.org/10.1111/gean.12189)

Oshan, T. M., Li, Z., Kang, W., Wolf, L. J. and Fotheringham, A. S.
(2019). mgwr: a Python implementation of multiscale geographically
weighted regression. *ISPRS International Journal of Geo-Information*,
8(6), 269.
[doi:10.3390/ijgi8060269](https://doi.org/10.3390/ijgi8060269)

## See also

[`gtwreg()`](https://rootcoder007.github.io/crimlab/reference/gtwreg.md)

## Examples

``` r
set.seed(1)
u <- runif(80)
v <- runif(80)
x1 <- rnorm(80)
y <- 1 + 2 * u * x1 + rnorm(80, sd = 0.3)
m <- mgwreg(y, cbind(x1 = x1), u, v)
m$bw
#> (Intercept)          x1 
#>          32          19 
plot(m)
```
