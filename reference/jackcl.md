# Closed Jackson network: a fixed population cycling through stages

The stationary law of a closed network of M/M/c nodes holding a fixed
number of customers (units that fail and are repaired, cars that patrol
and return to the depot), by Buzen's convolution algorithm: the
distribution of the number at each node, throughputs, mean numbers and
times at each node.

## Usage

``` r
jackcl(rt, mu, c = 1, n)
```

## Arguments

- rt:

  The routing matrix: square, entries from 0, rows summing to 1.

- mu:

  The service rate of one server at each node: numbers above 0.

- c:

  The servers of each node: whole numbers from 1 (default 1).

- n:

  The customers in the network: one whole number from 1.

## Value

A list of class `jackcl`: `tab`, a data frame with a row per node
(`node`, `v`, `c`, `mu`, `x`, `l`, `w`, `util`); `marg`, a matrix of the
law of each node (rows nodes, columns 0 to `n`); `n`; `rt`.

## Setting and notation

\\k\\ nodes, \\N\\ customers that never leave; node \\i\\ has \\c_i\\
servers of rate \\\mu_i\\; a customer leaving node \\i\\ goes to \\j\\
with probability \\r\_{ij}\\, \\\sum_j r\_{ij} = 1\\. A node whose
servers are the units at work (a node of operating machines) has \\c_i\\
= the units wanted at work and \\\mu_i\\ = their failure rate.

## Estimator

Visit ratios \\v = vR\\, \\v_1 = 1\\; \\\rho_i = v_i/\mu_i\\; \\f_i(n) =
\rho_i^n / a_i(n)\\, \\a_i(n) = n!\\ for \\n \< c_i\\, \\c_i^{n-c_i}
c_i!\\ otherwise; then (Shortle et al. 2018, equations 5.17-5.20)
\$\$p(n_1, \dots, n_k) = \frac{1}{G(N)} \prod_i f_i(n_i),\qquad G(N) =
\sum\_{n_1 + \dots + n_k = N} \prod_i f_i(n_i).\$\$ The law of node
\\i\\ is \\p_i(n) = f_i(n)\\ G\_{-i}(N - n) / G(N)\\ with \\G\_{-i}\\
the constant of the network without node \\i\\; its throughput \\X_i =
\mu_i \sum_n \min(n, c_i) p_i(n)\\, \\L_i = \sum_n n p_i(n)\\, \\W_i =
L_i/X_i\\.

## Algorithm

Buzen's recursion \\g_m(n) = \sum\_{j=0}^{n} f_m(j)\\ g\_{m-1}(n - j)\\,
once over all nodes and once leaving out each node in turn; the
\\\rho_i\\ are scaled by their largest (which leaves every probability
unchanged) and the \\f_i\\ computed in logarithms, so large \\N\\ does
not overflow. \\O(k^2 N^2)\\.

## Assumptions

Exponential service, routing independent of the past, every node
reachable from every other (\\R\\ irreducible: refused otherwise).

## Relation to other software

Reproduces Shortle et al. (2018) Example 5.4 (\\G(2) = 2.3086\\) and the
availabilities of Table 7.2 (Example 7.6).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 5.3 (closed Jackson networks, Buzen's algorithm,
Example 5.4) and Section 7.6.1 (Example 7.6, Table 7.2).

Buzen, J. P. (1973). Computational algorithms for closed queueing
networks with exponential servers. *Communications of the ACM* 16(9),
527-531.
[doi:10.1145/362342.362345](https://doi.org/10.1145/362342.362345)

Gordon, W. J. and Newell, G. F. (1967). Closed queuing systems with
exponential servers. *Operations Research* 15(2), 254-265.
[doi:10.1287/opre.15.2.254](https://doi.org/10.1287/opre.15.2.254)

## See also

[`jacknw()`](https://rootcoder007.github.io/crimlab/reference/jacknw.md)
for the open network.

## Examples

``` r
# Example 5.4: two machines, local and specialist repair
rt <- rbind(c(0, 3 / 4, 1 / 4), c(2 / 3, 0, 1 / 3), c(1, 0, 0))
jackcl(rt, mu = c(2, 1, 3), c = c(2, 1, 1), n = 2)
#> jackcl: closed Jackson network of 3 nodes and 2 customers
#>  node    v c mu      x      l      w   util
#>     1 1.00 2  2 1.0909 0.5455 0.5000 0.2727
#>     2 0.75 1  1 0.8182 1.2513 1.5294 0.8182
#>     3 0.50 1  3 0.5455 0.2032 0.3725 0.1818
```
