# Specific-source likelihood ratio of a normal measurement

The weight of a trace measurement (a fingerprint feature vector, a glass
refractive index, an elemental profile) for "the trace comes from this
known source" against "it comes from another source of the population",
when the known source is measured by control replicates and sources and
measurements are normal. Unlike the common-source ratio of
[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md),
the known source is fixed, not a random member of the population.

## Usage

``` r
sslr(eu, es, mu, cb, cu, cs = cu)
```

## Arguments

- eu:

  The trace measurement: \\p\\ finite numbers.

- es:

  The control measurements: a numeric vector (\\p = 1\\) or a matrix
  with one row per control and \\p\\ columns.

- mu:

  The population mean: \\p\\ numbers.

- cb:

  The between-source covariance \\C\\: a positive number (\\p = 1\\) or
  a \\p \times p\\ positive definite matrix.

- cu:

  The covariance \\U\\ of a trace measurement, same form.

- cs:

  The covariance \\S\\ of a control measurement, same form; by default
  `cu`.

## Value

A list: `lr`, `log10lr`; `ln0` and `ln1`, the natural log densities of
the trace under the two propositions; `m`, the number of controls.

Errors: non-finite measurements; dimensions that disagree; a covariance
that is not symmetric positive definite.

## Setting and notation

A trace measurement \\e_u\\, a vector of \\p\\ features, and \\m\\
control measurements \\e\_{s1}, \dots, e\_{sm}\\ of the known source,
with mean \\\bar e_s\\. The model is that of equation 13.2 of Neumann,
Hendricks and Ausdemore (2020): under \\H_0\\ (the known source left the
trace) \\e_u = \mu_d + u\\ and \\e\_{sj} = \mu_d + s_j\\; under \\H_1\\
(another source did) \\e_u = \mu + d + u\\, with \\d \sim N(0, C)\\ the
between-source variation, \\u \sim N(0, U)\\ the variation of a trace,
\\s_j \sim N(0, S)\\ that of a control measurement, all independent;
\\\mu\\, \\C\\, \\U\\ and \\S\\ are known (estimated from background
data, by
[`tlvc()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md) for
example) and \\\mu_d\\, the known source's mean, is not.

## Estimator

Equation 13.4 there, \\\mathrm{LR} = f(e_u \mid H_0) / f(e_u \mid H_1)\\
(the controls have the same density under both and cancel). With a flat
prior on \\\mu_d\\, its posterior given the controls is \\N(\bar e_s,
S/m)\\, so the predictive density of the trace under \\H_0\\ is normal
and \$\$\mathrm{LR} = \frac{\phi_p(e_u;\\ \bar e_s,\\ U +
S/m)}{\phi_p(e_u;\\ \mu,\\ C + U)},\$\$ with \\\phi_p(x; a, V) =
(2\pi)^{-p/2} \|V\|^{-1/2} \exp\\-\tfrac12 (x - a)^\top V^{-1} (x -
a)\\\\. As \\m \to \infty\\ the numerator tends to the density at a
known \\\mu_d\\. The integration over \\\mu_d\\ is the derivation of
this function, not a formula printed in the handbook.

## Variance and intervals

None: \\\mu\\, \\C\\, \\U\\, \\S\\ are taken as known; their estimation
error is not carried.

## Algorithm

Log densities by the Cholesky factor of each covariance (refused when
not positive definite); \\O(p^3)\\.

## Assumptions

Normal measurements; the background parameters describe the relevant
population and the conditions of the trace; the control measurements are
independent replicates of the known source.

## References

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In Banks, D., Kafadar, K.,
Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
chapter 13, section 13.3, equations 13.2 and 13.4. Chapman and Hall/CRC,
Boca Raton.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

## See also

[`tlvlr()`](https://rootcoder007.github.io/crimlab/reference/tlvc.md)
for the common-source ratio,
[`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)
for scores.

## Examples

``` r
sslr(eu = 9.5, es = c(9.2, 8.8, 9.1), mu = 10, cb = 10, cu = 2, cs = 1)
#> $lr
#> [1] 2.187052
#> 
#> $log10lr
#> [1] 0.3398591
#> 
#> $ln0
#> [1] -1.389254
#> 
#> $ln1
#> [1] -2.171809
#> 
#> $m
#> [1] 3
#> 
```
