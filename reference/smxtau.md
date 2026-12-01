# Tunnelling function, its majorizer and one update

Evaluates the tunnelling function of Groenen and Heiser (1996, eq. 12,
with the poles of their Table 1, item 8) at a configuration, the
elements of their Table 1, and, given a supporting configuration \\Y\\,
the majorization of their eqs. 24-25 and the update of their eq. 27,
exactly as
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
uses them. Computed in the C++ core.

## Usage

``` r
smxtau(D, X, Xs, Y = NULL, p = 2, lambda = 1/3, omega = NULL, w = NULL)
```

## Arguments

- D, w, p:

  As for
  [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md).

- X:

  The configuration where the function is evaluated.

- Xs:

  The poles: one configuration (the local minimum \\X^\*\\, which also
  gives \\s^\*\\) or several stacked by rows (\\rn\\ rows, \\X^\*\\
  first).

- Y:

  `NULL` (the default) for the function and Table 1 only, or a
  supporting configuration with a stress above \\s^\*\\.

- lambda, omega:

  Pole strength (default 1/3) and width (`NULL`, the default, for
  \\n/4\\).

## Value

A list: `s`, `sstar`, `P` (one per pole), `tau`, `ltau`, `elements`
(their Table 1 at `X`, as `elements` of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md));
with `Y` also `ef`, `dq`, `tauy`, `taun` and `upd` (the update, on the
input scale).

## Details

All quantities are on the normalised scale of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
(\\\delta\\ and the configurations multiplied by \\c = (\sum w\_{ij} /
\eta\_\delta^2)^{1/2}\\). With \\N = \|s - s^\*\|^\lambda\\, \\G =
\prod_k(\omega + P_k)^{1/r}\\ and \\H = \prod_k P_k^{1/r}\\, \$\$eF(q,
X) = 2\Big\[\Big(\frac{N(X)G(X)}{N(Y)G(Y)}\Big)^{1/2} -
\Big(\frac{H(X)}{H(Y)}\Big)^{1/2}\Big\]\$\$ (their \\F(q, X)\\ for
\\\tau^{1/2}\\, \\q = \tau(Y)^{1/2}\\, times \\e = 2 N(Y)^{-1/2}
G(Y)^{-1/2}\\); it is 0 at \\X = Y\\ and negative exactly when \\\tau(X)
\< \tau(Y)\\. `dq` is \\Q(X) - Q(Y)\\ for the quadratic \\Q(X) = \sum_s
\[x_s' A_s(T, Y) x_s - 2 x_s' B_s(U, Y) y_s\]\\ of their eq. 25; the
majorization says \\eF(q, X) \le Q(X) - Q(Y)\\ whenever \\s(X) \>
s^\*\\. `upd` minimises \\Q\\ (eq. 27), so `taun` is at most `tauy`.

## References

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)

## See also

[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)

## Examples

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
