# Preemptive-resume priority queue with one server

Mean numbers present and times in system by class when a call of a
higher class interrupts the service of a lower one, which later resumes
where it stopped: exponential, Erlang-k or any service with a given
squared coefficient of variation.

## Usage

``` r
prepri(lam, mu, cs2 = 1)
```

## Arguments

- lam:

  The arrival rate of each class, highest priority first: numbers from
  0, at least one above 0.

- mu:

  The service rate of each class: numbers above 0 (recycled).

- cs2:

  The squared coefficient of variation of service of each class: numbers
  from 0 (recycled; 1, the default, exponential; `1/k` Erlang-k).

## Value

A list of class `prepri`: `tab`, a data frame with a row per class
(`cls`, `lam`, `mu`, `cs2`, `rho`, `sig`, `l`, `w`, `wq`); `l` the total
number present; `w` the mean time in system over all arrivals.

## Setting and notation

Classes \\i = 1, \dots, r\\ in order of priority (1 highest), Poisson
arrivals \\\lambda_i\\, service times \\S_i\\ with mean \\1/\mu_i\\ and
squared coefficient of variation \\C_i^2\\, so \\E\[S_i^2\] = (1 +
C_i^2)/\mu_i^2\\ (Erlang-\\k\\: \\C^2 = 1/k\\); \\\rho_i =
\lambda_i/\mu_i\\, \\\sigma_i = \sum\_{j \le i}\rho_j\\, \\\sigma_0 =
0\\.

## Estimator

(Shortle et al. 2018, section 4.4.3; Avi-Itzhak and Naor 1963)
\$\$L^{(i)} = \frac{\rho_i}{1-\sigma\_{i-1}} + \frac{\lambda_i \sum\_{j
\le i}\lambda_j E\[S_j^2\]}{2(1-\sigma\_{i-1})(1-\sigma_i)},\$\$
\\W^{(i)} = L^{(i)}/\lambda_i\\, and the delay beyond the class's own
service \\W^{(i)} - 1/\mu_i\\ (`wq`: time waiting or interrupted). Class
1 is an M/G/1 queue on its own. For two exponential classes this is the
White and Christie (1958) result \\L^{(2)} = \[\rho_2 - \rho_1\rho_2 +
\rho_1\rho_2\mu_2/\mu_1\]/\[(1-\rho_1)(1-\rho_1-\rho_2)\]\\.

## Algorithm

Closed form, \\O(r)\\.

## Assumptions

Poisson arrivals, independent service times, preemptive resume (with
exponential service, resume and repeat are the same), one server,
stability \\\sigma_r \< 1\\ (refused otherwise). Means only.

## Relation to other software

[`erlpri()`](https://rootcoder007.github.io/crimlab/reference/erlpri.md)
gives the non-preemptive discipline. The book prints no worked numbers
for this case; the tests check the White-Christie form and the M/G/1
limit.

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 4.4.3 (preemptive priorities).

Avi-Itzhak, B. and Naor, P. (1963). Some queuing problems with the
service station subject to breakdown. *Operations Research* 11(3),
303-320.
[doi:10.1287/opre.11.3.303](https://doi.org/10.1287/opre.11.3.303)

White, H. and Christie, L. S. (1958). Queuing with preemptive priorities
or with breakdown. *Operations Research* 6(1), 79-95.
[doi:10.1287/opre.6.1.79](https://doi.org/10.1287/opre.6.1.79)

## See also

[`erlpri()`](https://rootcoder007.github.io/crimlab/reference/erlpri.md),
[`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md).

## Examples

``` r
# trims (5 min) interrupt full cuts (12.5 min), 5 customers an hour
prepri(lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5))
#> prepri: preemptive-resume priority, 2 classes; L = 4.597, W = 0.9194
#>  cls   lam   mu cs2    rho    sig      l       w      wq
#>    1 1.667 12.0   1 0.1389 0.1389 0.1613 0.09677 0.01344
#>    2 3.333  4.8   1 0.6944 0.8333 4.4355 1.33065 1.12231
# Erlang-3 service for the lower class
prepri(lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5), cs2 = c(1, 1 / 3))
#> prepri: preemptive-resume priority, 2 classes; L = 3.477, W = 0.6953
#>  cls   lam   mu    cs2    rho    sig      l       w      wq
#>    1 1.667 12.0 1.0000 0.1389 0.1389 0.1613 0.09677 0.01344
#>    2 3.333  4.8 0.3333 0.6944 0.8333 3.3154 0.99462 0.78629
```
