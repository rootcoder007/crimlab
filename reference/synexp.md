# Synthetic exposure of areas from a survey

A small-area synthetic estimate (Gonzalez and Hoza 1978): the prevalence
of a trait (serious mental illness, say, for the benchmark of a
disparity in police use of force) is modelled on survey microdata by
logistic regression
([`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md));
applied to each area's covariates it gives the area's rate, and times
its population the number of people with the trait, the exposure a rate
per person needs. The area covariates must be on the scale of the
survey's (shares of an area for indicators read as the probability of
the indicator, a plug-in that assumes the model holds within areas).

## Usage

``` r
synexp(y, x, ax, pop)
```

## Arguments

- y:

  The trait of each survey respondent: 0 or 1, both present.

- x:

  The respondents' covariates: a numeric matrix or data frame, one row
  per respondent, more rows than columns plus one.

- ax:

  The areas' covariates: a numeric matrix or data frame with the columns
  of `x`, one row per area.

- pop:

  The population of each area: numbers from 0.

## Value

A list: `coef`, the logistic fit (`term`, `est`, `se`); `areas`, a data
frame with one row per area (`rate`, `pop`, `expo`); `total`, the summed
exposure; `dev`, the fit's deviance.

## Details

With \\\hat\beta\\ the logistic fit and \\a_k\\ the covariates of area
\\k\\, \$\$rate_k = \frac{1}{1 + \exp(-\hat\beta_0 - a_k'\hat\beta)},
\quad expo_k = rate_k \\ pop_k.\$\$ Putting area shares into a model
fitted to individuals ignores the spread of the covariates within an
area (\\E\[g(x)\] \ne g(E\[x\])\\ for the logistic \\g\\), so the rates
are a plug-in approximation; `se` describes the survey fit, not the area
rates.

**Notation.** Respondents \\i\\ with trait \\y_i\\ and covariates
\\x_i\\; areas \\k\\ with covariates \\a_k\\ (means or shares) and
population \\pop_k\\.

**Algorithm.** The logistic fit by iteratively reweighted least squares,
then the plug-in rates; `se` from the inverse information of the fit.

**Assumptions.** The individual-level model holds in every area
(synthetic assumption); the survey is unweighted or its design ignored;
the plug-in approximation above.

## References

Gonzalez, M. E. and Hoza, C. (1978). Small-area estimation with
application to unemployment and housing estimates. *Journal of the
American Statistical Association*, 73(361), 7-15.
[doi:10.1080/01621459.1978.10479991](https://doi.org/10.1080/01621459.1978.10479991)

Laniyonu, A. and Goff, P. A. (2021). Measuring disparities in police use
of force and injury among persons with serious mental illness. *BMC
Psychiatry*, 21, 500.
[doi:10.1186/s12888-021-03510-w](https://doi.org/10.1186/s12888-021-03510-w)
(this estimate of the adults with serious mental illness, from the
National Comorbidity Survey Replication and the American Community
Survey, as the benchmark of force and injury).

## Examples

``` r
set.seed(1)
s <- data.frame(age = runif(400, 18, 80), male = rbinom(400, 1, 0.5))
y <- rbinom(400, 1, plogis(-3 + 0.02 * s$age + 0.4 * s$male))
areas <- data.frame(age = c(35, 52), male = c(0.48, 0.51))
synexp(y, s, areas, pop = c(12000, 8000))$areas
#>         rate   pop     expo
#> 1 0.09284222 12000 1114.107
#> 2 0.14551661  8000 1164.133
```
