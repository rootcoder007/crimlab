# Waiting by priority class in an M/M/c queue

The mean wait of each priority class of calls (emergency, urgent,
routine) when free units always take the waiting call of the highest
class first and do not interrupt a call in service (non-preemptive
priority), all classes needing the same mean service time: the closed
form of Cobham (1954).

## Usage

``` r
erlpri(lam, mu, c)
```

## Arguments

- lam:

  The arrival rate of each class, highest priority first.

- mu:

  The service rate, the same for all classes.

- c:

  The servers.

## Value

A list of class `erlpri`: `tab`, a data frame with a row per class
(`cls`, the names of `lam` or the class numbers; `lam`; `sig`,
\\\sigma_k\\; `wq`); `pw`, the Erlang C probability of waiting; `wfcfs`,
the first-come first-served mean wait.

## Formulas

Classes \\k = 1, \dots, K\\ in order of priority (1 first), Poisson
arrivals \\\lambda_k\\, one exponential service rate \\\mu\\ for all,
\\c\\ servers, \\\sigma_k = \sum\_{j \le k} \lambda_j / (c\mu)\\
(\\\sigma_0 = 0\\), and \\C\\ the Erlang C probability of waiting at the
total load \\a = \sum_k \lambda_k/\mu\\
([`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md)):
\$\$W_k = \frac{C}{c\mu\\(1 - \sigma\_{k-1})(1 - \sigma_k)},\$\$ the
mean wait in queue of class \\k\\, finite while \\\sigma_K \< 1\\. The
arrival-weighted mean of the \\W_k\\ is the first-come first-served mean
wait \\C/(c\mu - \lambda)\\ (the conservation of work, which the tests
check).

## Algorithm

Erlang C at the total load, the cumulative loads \\\sigma_k\\, then
\\W_k\\ for each class. Closed form.

## Assumptions

Those of Erlang C, with one service rate for every class; with different
service times by class there is no such closed form for \\c \> 1\\ and
the function does not approximate one. Preemption (a unit leaving a
routine call for an emergency) is not modelled.

Errors: `lam` not numbers from 0 with a positive total; `mu` not one
positive number; `c` not one whole number from 1; a total load not below
`c`.

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
[doi:10.1002/9781119453765](https://doi.org/10.1002/9781119453765)
(section 4.4.2.3, multiple servers, pp. 186-187).

Cobham, A. (1954). Priority assignment in waiting line problems.
*Journal of the Operations Research Society of America*, 2(1), 70-76.
[doi:10.1287/opre.2.1.70](https://doi.org/10.1287/opre.2.1.70)

## See also

[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md).

## Examples

``` r
erlpri(c(emergency = 2, urgent = 5, routine = 8), mu = 1.5, c = 12)
#> erlpri: non-preemptive priority, P(wait) = 0.4494; first-come first-served wait 0.1498
#>        cls lam    sig      wq
#>  emergency   2 0.1111 0.02809
#>     urgent   5 0.3889 0.04596
#>    routine   8 0.8333 0.24512
```
