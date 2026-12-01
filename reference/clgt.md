# Conditional logit of crime location choice

McFadden's conditional logit for a choice among alternatives described
by their own attributes: which neighbourhood an offender chooses to
offend in, given its distance from home, its targets and its guardians
(Bernasco and Nieuwbeerta 2005), as in the discrete choice chapters of
CrimeStat IV. Each case (an offence) has one chosen alternative among
its alternatives (all areas, or a sample of them).

## Usage

``` r
clgt(data, y, x, case, level = 0.95, tol = 1e-10, maxit = 100)
```

## Arguments

- data:

  A data frame in long form: one row per case and alternative.

- y:

  The name of the column that is 1 for the chosen alternative, 0
  otherwise.

- x:

  The names of the numeric attribute columns.

- case:

  The name of the column identifying the case.

- level:

  The confidence level of the intervals. Default `0.95`.

- tol, maxit:

  The convergence tolerance and the most Newton steps. Defaults
  `tol = 1e-10`, `maxit = 100`.

## Value

A list of class `clgt`: `coef` (a data frame: `term`, `est`, `se`, `z`,
`p`, `or`, `lo`, `hi`), `vcov`, `ll`, `ll0`, `rho2`, `aic`, `ncase`,
`nobs` (rows), `iter`, `conv`, `level`.

## Setting and notation

Cases \\n = 1, \dots, N\\, each with a set \\C_n\\ of at least two
alternatives; \\x\_{nj}\\ the \\p\\ attributes of alternative \\j\\ for
case \\n\\ (they may depend on the case, as distance from the offender's
home does); \\y\_{nj} = 1\\ for the chosen alternative. With utilities
\\U\_{nj} = x\_{nj}^\top\beta + \varepsilon\_{nj}\\ and independent type
I extreme value errors, \$\$P(y\_{nj} = 1) =
\frac{\exp(x\_{nj}^\top\beta)}{\sum\_{k \in C_n}
\exp(x\_{nk}^\top\beta)}\$\$ (Train 2009, ch. 3). There is no intercept:
a term constant over the alternatives of every case cancels and is
refused. `or` is \\e^{\beta_j}\\, the factor by which the odds of
choosing an alternative change when its attribute is one unit higher,
the others fixed.

## Estimator and variance

\\\hat\beta\\ maximises \\\ell(\beta) = \sum_n \[x\_{nc_n}^\top \beta -
\log \sum\_{k \in C_n} \exp(x\_{nk}^\top\beta)\]\\, \\c_n\\ the chosen
alternative. The gradient is \\\sum_n (x\_{nc_n} - \bar x_n)\\ with
\\\bar x_n = \sum_k P\_{nk} x\_{nk}\\, and the information \$\$\mathcal
I(\beta) = \sum_n \sum\_{k \in C_n} P\_{nk} (x\_{nk} - \bar
x_n)(x\_{nk} - \bar x_n)^\top.\$\$ `se` are the square roots of the
diagonal of \\\mathcal I(\hat\beta)^{-1}\\ (model based); `z` the Wald
statistics with two-sided normal `p`; `lo`, `hi` the Wald interval of
level `level` for \\\beta\\, exponentiated. `ll0` \\= -\sum_n \log
\|C_n\|\\ is the log likelihood at \\\beta = 0\\ (equal shares), `rho2`
\\= 1 - \ell(\hat\beta)/\ell_0\\ McFadden's pseudo R-squared, `aic` \\=
-2\ell + 2p\\.

## Algorithm

Newton-Raphson from \\\beta = 0\\ with the step halved (up to 40 times)
until the log likelihood does not fall; stops when the change in the log
likelihood is at most `tol` times its size, or after `maxit` steps
(`conv` FALSE, with a warning in R). The log-sum-exp is computed with
the largest term factored out. Each step is \\O(\mathrm{rows} \cdot
p^2 + p^3)\\.

## Assumptions and failure cases

Independence of irrelevant alternatives: the odds between two
alternatives do not depend on the others; with a random sample of
non-chosen alternatives per case the estimates stay consistent (McFadden
1978), which is how large choice sets of areas are made small. Cases are
independent (an offender with several offences gives correlated cases:
the model-based standard errors are then too small; no cluster-robust
variance is computed here). Refused: a case with no or several chosen
alternatives or a single alternative; an attribute constant within every
case (named); collinear attributes; perfect prediction (separation).
Missing values are refused: drop the rows first. No nested or mixed
logit.

## Relation to other software

Agrees with `survival::clogit(y ~ x + strata(case))` (exact likelihood,
which is this one when each stratum has one event) and with
`mlogit::mlogit()` on alternative-specific variables without alternative
constants.

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 21-22. Ned Levine & Associates, Houston, and the National
Institute of Justice, Washington, DC.

McFadden, D. (1974). Conditional logit analysis of qualitative choice
behavior. In P. Zarembka (ed.), *Frontiers in Econometrics*, 105-142.
Academic Press, New York.

McFadden, D. (1978). Modelling the choice of residential location. In A.
Karlqvist et al. (eds.), *Spatial Interaction Theory and Planning
Models*, 75-96. North-Holland, Amsterdam.

Bernasco, W. and Nieuwbeerta, P. (2005). How do residential burglars
select target areas? *British Journal of Criminology*, 45(3), 296-315.
[doi:10.1093/bjc/azh070](https://doi.org/10.1093/bjc/azh070)

Train, K. E. (2009). *Discrete Choice Methods with Simulation*, 2nd ed.,
ch. 3. Cambridge University Press.
[doi:10.1017/CBO9780511805271](https://doi.org/10.1017/CBO9780511805271)

## See also

[`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md)
(attributes of the chooser, not the alternatives)

## Examples

``` r
set.seed(1)
d <- expand.grid(alt = 1:6, case = 1:150)
d$dist <- runif(nrow(d), 0, 5)
d$targets <- rpois(nrow(d), 20)
u <- -0.8 * d$dist + 0.05 * d$targets + -log(-log(runif(nrow(d))))
d$y <- as.numeric(ave(u, d$case, FUN = function(v) v == max(v)))
clgt(d, "y", c("dist", "targets"), "case")$coef
#>      term         est         se         z            p        or        lo
#> 1    dist -0.73039911 0.08319431 -8.779435 1.642972e-18 0.4817167 0.4092386
#> 2 targets  0.04423091 0.02085520  2.120858 3.393377e-02 1.0452237 1.0033611
#>         hi
#> 1 0.567031
#> 2 1.088833
```
