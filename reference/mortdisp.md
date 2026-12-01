# Deaths avoided under a counterfactual exposure reduction

The expected number of deaths (or cases) a year that a given drop in
exposure would avoid in a population, from the baseline rate and a
log-linear concentration-response coefficient. This is the health-impact
function used in regulatory benefit assessments.

## Usage

``` r
mortdisp(expdel, pop, brate, betaperunit, rare = FALSE, hirate = FALSE)
```

## Arguments

- expdel:

  Counterfactual reduction in exposure, in the unit of `betaperunit`
  (positive means the exposure goes down).

- pop:

  At-risk population, a non-negative number of persons.

- brate:

  Baseline rate in cases per person-year (0.008 is 800 per 100,000).

- betaperunit:

  Log relative risk per unit of exposure (per unit, not per 10), a
  single finite number.

- rare, hirate:

  `TRUE` to admit a baseline rate below 1e-5 or above 0.1 per
  person-year. Defaults `rare = FALSE`, `hirate = FALSE`.

## Value

A single number: the expected cases avoided per year (negative for an
increase in exposure).

## Details

The BenMAP-CE health-impact function (US EPA 2018; Anenberg et al.
2010): \$\$\Delta Y = y_0 N (1 - e^{-\beta \Delta x}),\$\$ with \\y_0\\
the baseline rate per person-year, \\N\\ the population, \\\beta\\ the
log relative risk per unit of exposure and \\\Delta x\\ the reduction. A
negative `expdel` (an increase) gives a negative number, the extra
cases. A coefficient published per 10 units must be divided by 10 first
(for example `log(1.08) / 10` for the PM2.5 all-cause RR of 1.08 per
10).

The baseline rate is per person-year, not per 100,000: 800 deaths per
100,000 a year is 0.008. A rate below 1e-5 or above 0.1 is refused
unless `rare` or `hirate` says it is meant, because it is also what a
rate in the wrong unit looks like; a rate above 1, or below 1e-11, is
always refused. Every input must be a single finite number, and the
population and rate non-negative.

## Setting and notation

\\y_0\\ the baseline rate per person-year (`brate`), \\N\\ the
population (`pop`), \\\beta\\ the log relative risk per unit
(`betaperunit`), \\\Delta x\\ the reduction (`expdel`). With the
log-linear function the rate after the change is \\y_0 e^{-\beta \Delta
x}\\, so the cases avoided are the formula above.

## Algorithm

The checks (finite scalars, the rate band), then the closed form; no
iteration.

## Assumptions

The rate \\y_0\\ is that at the current exposure and the relative risk
is log-linear and causal over the change; the population is fixed (no
change in its size or age structure) and the effect is immediate. No
interval is given: for one, call the function at the limits of
\\\beta\\.

## References

US Environmental Protection Agency (2018). *Environmental Benefits
Mapping and Analysis Program - Community Edition (BenMAP-CE): User's
Manual and Appendices*. Research Triangle Park, NC: US EPA.

Anenberg, S. C., Horowitz, L. W., Tong, D. Q. and West, J. J. (2010). An
estimate of the global burden of anthropogenic ozone and fine
particulate matter on premature human mortality using atmospheric
modeling. *Environmental Health Perspectives*, 118(9), 1189-1195.
[doi:10.1289/ehp.0901220](https://doi.org/10.1289/ehp.0901220)

## See also

[`polbrdn`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md).

## Examples

``` r
# a 10-unit cut, a million people, 800 deaths per 100,000 a year
mortdisp(10, 1e6, 0.008, 0.0039)
#> [1] 305.9943
# the PM2.5 all-cause coefficient is published per 10 micrograms
mortdisp(5, 2.8e6, 0.0075, log(1.08) / 10)
#> [1] 792.7406
# a rare outcome must be declared
mortdisp(5, 1e6, 5e-6, 0.01, rare = TRUE)
#> [1] 0.2438529
# a rate per 100,000 passed as a rate per person is refused
try(mortdisp(10, 1e6, 800, 0.0039))
#> Error : mortdisp: `brate` is a rate per person-year, between 0 and 1 (0.008 is 800 per 100,000); 800 looks like a rate per 100,000.
```
