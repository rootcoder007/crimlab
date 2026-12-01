# Open Jackson network of service stages

Throughput and queue at each stage of an open network of M/M/c nodes
(for example intake, investigation and court), with probabilistic
routing between stages: the traffic equations, then each node as an
independent M/M/c queue (Jackson's theorem).

## Usage

``` r
jacknw(gam, rt, mu, c = 1)
```

## Arguments

- gam:

  The external arrival rate of each node: numbers from 0, not all 0.

- rt:

  The routing matrix: `length(gam)` square, entries from 0, rows summing
  to at most 1.

- mu:

  The service rate of one server at each node: numbers above 0.

- c:

  The servers of each node: whole numbers from 1 (default 1).

## Value

A list of class `jacknw`: `tab`, a data frame with a row per node
(`node`, `gam`, `lam`, `c`, `mu`, `r`, `rho`, `pw`, `lq`, `l`, `wq`,
`w`); `l` the mean number in the network; `w` the mean time a customer
spends in it; `rt` the routing matrix.

## Setting and notation

\\k\\ nodes; node \\i\\ has \\c_i\\ servers of rate \\\mu_i\\ and
receives external Poisson arrivals at rate \\\gamma_i\\; a customer
leaving node \\i\\ goes to node \\j\\ with probability \\r\_{ij}\\ and
leaves with \\1 - \sum_j r\_{ij}\\.

## Estimator

The total arrival rates solve the traffic equations \$\$\lambda_j =
\gamma_j + \sum_i \lambda_i r\_{ij},\qquad \lambda = \gamma (I -
R)^{-1}.\$\$ With \\r_i = \lambda_i/\mu_i\\ and \\\rho_i = r_i/c_i \<
1\\, node \\i\\ is an M/M/\\c_i\\ queue: \\L\_{q,i} = C(c_i,
r_i)\rho_i/(1-\rho_i)\\, \\L_i = L\_{q,i} + r_i\\, \\W_i =
L_i/\lambda_i\\; the network holds \\L = \sum L_i\\ and a customer
spends \\W = L / \sum_i \gamma_i\\ in it (Little's law).

## Algorithm

One linear solve of \\(I - R)^\top \lambda = \gamma\\ (LU,
[`solve()`](https://rdrr.io/r/base/solve.html)), then the Erlang C
probability \\C(c, r)\\ of each node from the Erlang B recursion.
\\O(k^3 + \sum c_i)\\.

## Assumptions

Poisson external arrivals, exponential service, first-come first-served,
unlimited waiting room, routing independent of the past; every customer
eventually leaves (\\I - R\\ invertible, refused otherwise) and every
node is stable (refused otherwise, naming the node). Only means are
returned; the nodes are independent in stationarity, so the variance of
the number present is the sum of the node variances, which is not
computed.

## Relation to other software

Each node agrees with `bdq(lam_i, mu_i, c_i)`. Reproduces Shortle et al.
(2018) Example 5.2.

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 5.2 (open Jackson networks, equation 5.10b,
Example 5.2).

Jackson, J. R. (195(4)7). Networks of waiting lines. *Operations
Research* 5, 518-521.
[doi:10.1287/opre.5.4.518](https://doi.org/10.1287/opre.5.4.518)

## See also

[`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md),
[`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md).

## Examples

``` r
# Example 5.2: menu, claims and policy service of a call centre (per h)
rt <- rbind(c(0, 0.55, 0.45), c(0, 0, 0.02), c(0, 0.01, 0))
jacknw(gam = c(35, 0, 0), rt = rt, mu = c(120, 10, 3), c = c(1, 3, 7))
#> jacknw: open Jackson network of 3 nodes; L = 9.899, W = 0.2828
#>  node gam   lam c  mu      r    rho     pw     lq      l       wq       w
#>     1  35 35.00 1 120 0.2917 0.2917 0.2917 0.1201 0.4118 0.003431 0.01176
#>     2   0 19.41 3  10 1.9411 0.6470 0.4172 0.7648 2.7059 0.039399 0.13940
#>     3   0 16.14 7   3 5.3794 0.7685 0.4222 1.4015 6.7809 0.086845 0.42018
```
