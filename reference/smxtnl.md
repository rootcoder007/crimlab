# Tunnelling method for the global minimum of Minkowski stress

Minimises the raw stress of metric multidimensional scaling by the
tunnelling method of Groenen and Heiser (1996): a local search by SMACOF
alternates with a tunnelling step that looks for another configuration
with the same stress as the last local minimum, so that the local minima
found never increase. The tunnelling step minimises their tunnelling
function by their iterative majorization. Computed in the C++ core.

## Usage

``` r
smxtnl(
  D,
  ndim = 2,
  p = 2,
  X = NULL,
  init = "random",
  lambda = 1/3,
  omega = NULL,
  ntun = 100,
  maxit = 1000,
  seed = 42,
  relax = TRUE,
  tmax = 1000,
  npole = 10,
  w = NULL
)
```

## Arguments

- D:

  An \\n \times n\\ symmetric matrix of dissimilarities
  \\\delta\_{ij}\\; `NA` for a missing one (weight 0).

- ndim:

  The dimensionality (their \\p\\). Default 2.

- p:

  The Minkowski exponent (their \\q\\), from 1 to 2 (default 2).

- X:

  `NULL` (the default) to start as `init` says, or a start configuration
  (\\n\\ rows; its columns fix the dimensionality).

- init:

  Without `X`: `"random"` (standard normal coordinates) or `"classical"`
  (classical scaling of `D`). Default `"random"`.

- lambda:

  The pole strength \\\lambda\\, in (0, 1\]; 1/3 as the paper recommends
  (default `1/3`).

- omega:

  The pole width \\\omega\\ on the normalised scale below; `NULL` (the
  default) for \\n/4\\, as the paper recommends.

- ntun:

  The most tunnelling steps (a safeguard: the method stops at its first
  failed step). Default 100.

- maxit:

  The most iterations of each SMACOF local search (default 1000).

- seed:

  The seed of the random start and the perturbations (default 42).

- relax:

  The relaxed SMACOF update (De Leeuw and Heiser 1980) when it gives the
  lower stress (default `TRUE`).

- tmax:

  The most iterations of one tunnelling step (1000 in the paper, section
  5). Default 1000.

- npole:

  The most poles of one tunnelling step (10: Groenen 1993, p. 79).
  Default 10.

- w:

  `NULL` (the default) for weight 1 on every pair whose dissimilarity is
  not `NA`, or a symmetric matrix of non-negative weights \\w\_{ij}\\
  (0: missing).

## Value

A list of class `smxtnl`: `X` (the candidate global minimum), `stress`
(\\s\\), `stress1`, `trace` (a matrix: `step`, `iter`, `poles`, `stun`
(stress where the step ended), `sloc` (stress of the local minimum after
it), `lit` (its SMACOF iterations), `ok`; step 0 is the first local
search), `x1` (the first local minimum), `y0`, `xo` (start and end of
the first tunnelling step; `xo` only after a success), `elements` (Table
1), `slice` (columns `t`, `ltau`, `s`, `mu0`, `mu1`), `tsup` (\\t_0,
t_1\\), `lambda`, `omega` and `scale`.

## Details

**Notation.** Objects \\i, j = 1, \dots, n\\; \\X\\ an \\n \times\\
`ndim` configuration; \\d\_{ij}(X) = (\sum_s \|x\_{is} -
x\_{js}\|^q)^{1/q}\\ with \\q\\ = `p`. The paper's \\p\\
(dimensionality) is `ndim` here and its \\q\\ is `p`. The raw stress
\$\$\sigma(X) = \sum\_{i\<j} w\_{ij}(\delta\_{ij} - d\_{ij}(X))^2\$\$
(their eq. 1) is reported as \\\sigma(X)/\eta\_\delta^2\\,
\\\eta\_\delta^2 = \sum\_{i\<j} w\_{ij} \delta\_{ij}^2\\ (`stress`; the
paper's STRESS), with Kruskal's stress-1 as
[`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)
(`stress1`). Internally \\\delta\\ and \\X\\ are multiplied by \\c =
(\sum\_{i\<j} w\_{ij}/\eta\_\delta^2)^{1/2}\\ (`scale`), so that
\\\eta\_\delta^2 = \sum\_{i\<j} w\_{ij}\\ (\\n(n-1)/2\\ for unit
weights, the normalisation of Groenen 1993, p. 79); \\\omega\\ and the
poles below are on this scale; the stress ratio is unchanged.

**Tunnelling function** (their eq. 12 with \\r\\ poles, Table 1 item 8).
With the local minimum \\X^\*\_1 = X^\*\\, further poles \\X^\*\_2,
\dots, X^\*\_r\\, \\s(X) = \sigma(X)/\eta\_\delta^2\\ and \\P_k(X) =
\sum\_{i\<j} w\_{ij}(d\_{ij}(X^\*\_k) - d\_{ij}(X))^2\\, \$\$\tau(X) =
\|s(X) - s(X^\*)\|^\lambda \prod\_{k=1}^r \Big(1 +
\frac{\omega}{P_k(X)}\Big)^{1/r}.\$\$ Its zeros are the configurations
with the stress of \\X^\*\\; it is infinite on the poles (also at
rotations, reflections and translations of them, as \\P_k\\ uses
distances only) and tends to \\\|s - s^\*\|^\lambda\\ for large
configurations.
[`smxtau()`](https://rootcoder007.github.io/crimlab/reference/smxtau.md)
evaluates it and the elements of their Table 1.

**Majorization** (their section 4). With \\N(X) = \|s(X) -
s^\*\|^\lambda\\, \\\tau\\ is the ratio \\M(X)/P(X)\\, and
\\\tau^{1/2}\\ is decreased by decreasing \\F(q, X) = M(X)^{1/2} - q
P(X)^{1/2}\\ below 0 for \\q = \tau(Y)^{1/2}\\ (their eqs. 13-14,
Dinkelbach's fractional programming). For \\s(X) \> s^\*\\ it is
majorized at \\Y\\ by a quadratic (their eqs. 15-25), and the update
(their eq. 27), for every dimension \\s\\, is \$\$x_s = A_s(T, Y)^{-}
B_s(U, Y)\\ y_s,\$\$ with the SMACOF matrices of their eq. 5 (weights
\\w\_{ij}t\_{ij}\\ and dissimilarities \\u\_{ij}/t\_{ij}\\) and
\$\$t\_{ij} = \alpha + \sum_k \Big\[\beta_k + \phi_k + \tilde\phi_k
\frac{d\_{ij}(X^\*\_k)}{d\_{ij}(Y)}\Big\],\quad u\_{ij} =
\alpha\delta\_{ij} + \sum_k \big\[(\beta_k + \phi_k) d\_{ij}(X^\*\_k) +
\tilde\phi_k d\_{ij}(Y)\big\],\$\$ \\\alpha = \lambda / ((s(Y) -
s^\*)\eta\_\delta^2)\\, \\\beta_k = 1/(r(\omega + P_k(Y)))\\, \\\phi_k =
2(1 - 1/r)/P_k(Y)\\, \\\tilde\phi_k = (2 - 1/r)/P_k(Y)\\; \\A^- = (A +
11'/n)^{-1}\\ on centred right-hand sides. Two printed slips were
corrected by re-deriving eq. 24: the factor \\e\\ has \\\omega +
P_k(Y)\\ (printed \\1 + P_k(Y)\\) and \\\tilde\phi_k\\ has no sum over
\\k\\. \\d\_{ij}(Y) = 0\\ is replaced by \\10^{-8}\\ in \\t\_{ij}\\
(Heiser 1991, as the paper says). For \\q \< 2\\, a zero coordinate
difference uses the bound of
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
(the difference raised to \\\max(\|y\_{is} - y\_{js}\|, \epsilon)\\).

**Algorithm.** (1) SMACOF
([`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
updates for \\1 \le q \le 2\\) from the start until \\s\\ changes by
less than \\10^{-8}\\ or `maxit` iterations: \\X^\*\\. (2) A tunnelling
step starts at \\X^\*\\ plus independent \\N(0, h^2)\\ noise, \\h\\ one
tenth of the root mean square coordinate of \\X^\*\\ (the paper adds "a
small random perturbation" of unstated size: this size is the package's
choice), and iterates the update. It succeeds as soon as \\s(X) \le
s^\*\\ (their step 3b). When \\\|F(q, X)\| \< 10^{-7}\\ with \\s(X) \>
s^\*\\ (a stationary point of \\\tau\\ that is not a zero) a pole is
added there and the step goes on from it plus a new perturbation (their
Table 1 item 8; the threshold is Groenen 1993, p. 79). It fails after
`tmax` iterations, when more than `npole` poles would be needed or when
the majorization system of an update is singular. (3) After a success,
SMACOF from the step's end gives the next \\X^\*\\, whose stress is not
higher. (4) The method stops at the first failed step (the last \\X^\*\\
is the candidate global minimum), at zero stress or after `ntun` steps.
Each update costs \\O(n^2 r\\\\ `ndim`\\)\\ plus a linear system of
order \\n\\ per dimension. The acceleration of Groenen (1993, section
3.2.5) is not part of the paper and is not used.

**Assumptions and limits.** Metric scaling, \\1 \le q \le 2\\, an
irreducible weight matrix. The result is a local minimum not above the
first; it is not guaranteed to be global, and the paper shows that
success depends on \\\omega\\ and the data (their Cases 2-4). Nonmetric
scaling is not done.

**Figures and tables.** `trace` reports the paper's case studies
(iterations of each tunnelling step, the stress where it ended and the
stress of the local minimum after it); `elements` is their Table 1 at
the start \\Y_0\\ of the first tunnelling step: \\s - s^\*\\, \\\|s -
s^\*\|\\, \\\|s - s^\*\|/P\\, \\P\\, \\\|s - s^\*\|^\lambda/P\\, \\\|s -
s^\*\|^\lambda(1 + 1/P)\\, \\\|s - s^\*\|^\lambda(1 + \omega/P)\\ and
\\\tau\\ (\\P = P_1(Y_0)\\); `slice` holds, on the line \\X(t) = X^\* +
t(X^o - X^\*)\\ from the first local minimum to the end \\X^o\\ of the
first successful step (or to \\Y_0\\), \\t \in \[-0.5, 2.5\]\\:
\\\log\tau\\ (their Figure 2), \\s\\ and the SMACOF majorizers \\s(Y) +
\mu(X, Y) - \mu(Y, Y)\\ at \\Y = X(t_0)\\, \\t_0 = 2\\, and at
\\X(t_1)\\, \\t_1\\ the minimum of the first on the line (their Figure
1); see
[`plot.smxtnl()`](https://rootcoder007.github.io/crimlab/reference/plot.smxtnl.md).
Reproduces Groenen and Heiser (1996), Case 1 (de Leeuw's four objects:
the square, stress .02859548, from the line, .16666667).

## References

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)

Groenen, P. J. F. (1993). The Majorization Approach to Multidimensional
Scaling: Some Problems and Extensions. DSWO Press, Leiden, chapter 3.

Heiser, W. J. (1991). A generalized majorization method for least
squares multidimensional scaling of pseudodistances that may be
negative. Psychometrika, 56(1), 7-27.
[doi:10.1007/BF02294582](https://doi.org/10.1007/BF02294582)

Groenen, P. J. F., Mathar, R. and Heiser, W. J. (1995). The majorization
approach to multidimensional scaling for Minkowski distances. Journal of
Classification, 12(1), 3-19.
[doi:10.1007/BF01202265](https://doi.org/10.1007/BF01202265)

## See also

[`smxtau()`](https://rootcoder007.github.io/crimlab/reference/smxtau.md),
[`smxtun()`](https://rootcoder007.github.io/crimlab/reference/smxtun.md),
[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md),
[`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md),
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)

## Examples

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
