# End-to-end pollution burden

Chains the concentration-response function, the attributable fraction
and the baseline case count into annual attributable cases, as the GBD
risk factor estimates do (GBD 2019 Risk Factors Collaborators 2020). It
serves a single population (a city, a region) whose mean exposure,
baseline rate and size are known; for many areas at once see
[`polbrdarea`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md).

## Usage

``` r
polbrdn(
  expomean,
  expoprev,
  brate,
  pop,
  poll = "NO2",
  y = "allcause",
  refconc = NULL,
  rare = FALSE,
  hirate = FALSE
)

# S3 method for class 'polbrdn'
print(x, ...)
```

## Arguments

- expomean:

  The mean exposure among the exposed, in micrograms per cubic metre.
  With `expoprev = 1` that is the population mean.

- expoprev:

  Proportion of the population at that level (1 for ambient air), in
  `[0, 1]`.

- brate:

  Cases per person-year at the current exposure (0.008 is 800 per
  100,000); the attributable cases are a share of these.

- pop:

  At-risk population (persons).

- poll:

  `"PM2.5"` (also written `"PM25"`) or `"NO2"`, in either case. Default
  `"NO2"`.

- y:

  Outcome key passed to the concentration-response function. Default
  `"allcause"`.

- refconc:

  Counterfactual concentration; `NULL` takes the pollutant's default
  (PM2.5 5.8, NO2 10).

- rare, hirate:

  As in
  [`mortdisp`](https://rootcoder007.github.io/crimlab/reference/mortdisp.md).
  Defaults `rare = FALSE`, `hirate = FALSE`.

- x:

  An object of class `polbrdn`.

- ...:

  Not used here.

## Value

A list of class `polbrdn` with: `paf`, `attrcases` and `basecases` (per
year), `population`, `brate` (per person-year), `expomean`, `refconc`
(the one used), `pollutant`, `citation`, and `extra`, a list with `rr`,
`logrr`, `outcome` and `unit` (`"deaths"` or `"incident cases"`).

## Details

The steps are: the relative risk at `expomean` from
[`crfpm25`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
or
[`crfno2`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
(with the reference concentration given or the pollutant's default); the
attributable fraction from
[`attrfrac`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md)
with `expoprev`; the baseline cases \\y_0 N\\; and the attributable
cases, their product: \$\$A = PAF(RR(\bar z), p) \\ y_0 N,\$\$ \\\bar
z\\ the `expomean`, \\p\\ the `expoprev`, \\y_0\\ the `brate` and \\N\\
the `pop`. The result is a yearly count of deaths (or incident cases for
`"chiast"`). It rests on the relative risk being causal and transferable
to this population; a burden is a modelled count, not a count of
recorded deaths.

Refusals: an unknown pollutant, an outcome the pollutant's CRF does not
have, any input that is not a single finite non-negative number, and a
baseline rate outside the band described in
[`mortdisp`](https://rootcoder007.github.io/crimlab/reference/mortdisp.md)
unless `rare` or `hirate` admits it.

## Setting and notation

\\\bar z\\ the mean exposure of the exposed (`expomean`), \\p\\ the
share exposed (`expoprev`), \\y_0\\ the baseline rate (`brate`), \\N\\
the population (`pop`), \\RR(\cdot)\\ the concentration-response
function of
[`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
or
[`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
with the reference \\z\_{cf}\\, and \\PAF(r, p) = p (r - 1) / \\1 + p
(r - 1)\\\\ the fraction of
[`attrfrac()`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md).
`paf` is \\PAF(RR(\bar z), p)\\, `basecases` \\y_0 N\\, `attrcases`
their product.

## Algorithm

The relative risk at \\\bar z\\, Levin's formula, two products. No
interval is computed (the limits of the coefficient are not carried into
the burden here;
[`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
gives the relative risks at them).

## Assumptions

The relative risk is evaluated at the mean exposure: with exposures
spread around the mean and a convex (log-linear) curve this understates
the burden, a concave IER curve overstates it; give areas separately
([`polbrdarea()`](https://rootcoder007.github.io/crimlab/reference/polbrdarea.md))
when exposures differ. The baseline rate \\y_0\\ is treated as the rate
at the current exposure, so \\y_0 N\\ are the cases now and the
attributable ones are a share of them. The rest is as in
[`attrfrac()`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md)
and
[`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md).

## References

GBD 2019 Risk Factors Collaborators (2020). Global burden of 87 risk
factors in 204 countries and territories, 1990-2019: a systematic
analysis for the Global Burden of Disease Study 2019. *The Lancet*,
396(10258), 1223-1249.
[doi:10.1016/S0140-6736(20)30752-2](https://doi.org/10.1016/S0140-6736%2820%2930752-2)

## Examples

``` r
# ambient NO2 of 25 micrograms per cubic metre over a million people
b <- polbrdn(25, 1, 0.008, 1e6, poll = "NO2")
b$attrcases
#> [1] 234.1369
# PM2.5 and ischaemic heart disease deaths, against the WHO guideline
polbrdn(12, 1, 0.0012, 2.8e6, poll = "PM2.5", y = "ihd",
        refconc = 5)$attrcases
#> [1] 1235.817
# childhood asthma counts incident cases, not deaths
polbrdn(30, 1, 0.012, 5e5, y = "chiast")$extra$unit
#> [1] "incident cases"
try(polbrdn(40, 1, 0.008, 1e6, poll = "O3"))
#> Error : polbrdn: Unknown pollutant 'O3'. Use 'PM2.5' or 'NO2'.
```
