# Run the pollution-to-health pipeline and report it

Resolves the exposure (simulated demo data, a CSV with an `exposure`
column and an optional `income` column, a NAPS-style pull with a `value`
column and a `unit`, or scalar arguments), logs the assumptions, and
when they all hold runs the concentration-response,
attributable-fraction, displaced-mortality, burden and equity stages.
`polrpttxt()` renders the result as plain text. It is the one-call
version of the air pollution functions, made for scripts: for bad data
or a value it cannot use it does not stop with an R error, but returns a
report whose status says what went wrong. Only `poll`, which names the
report, is checked first and refused with an R error (as the command
line refuses it) when it is not one pollutant name: missing, not text,
`NULL`, several names, or text that is not valid UTF-8.

## Usage

``` r
vrfpol(
  poll,
  y = "allcause",
  reg = NULL,
  years = NULL,
  demo = FALSE,
  expcsv = NULL,
  expomean = NULL,
  expoprev = NULL,
  ref = NULL,
  brate = 500,
  basrateper = 1e+05,
  pop = 1e+06,
  rare = FALSE,
  hirate = FALSE
)

polrpttxt(report)

# S3 method for class 'vrfpol'
print(x, ...)
```

## Arguments

- poll:

  `"no2"` or `"pm25"` (also `"PM2.5"`), in either case: one name
  (another name gives a report whose assumption on the pollutant fails;
  anything but one name is an R error).

- y:

  Outcome key for the concentration-response function; the mortality
  outcomes count deaths, `"chiast"` incident cases (default
  `"allcause"`).

- reg, years:

  Labels for the report; `NULL` (default) leaves the line out of the
  printed report.

- demo:

  Use simulated demo data (`TRUE` or `FALSE`). Default `FALSE`.

- expcsv:

  `NULL` (default; no file) or the path of a CSV with an `exposure`
  column in micrograms per cubic metre, or a NAPS pull with a `value`
  column and a `unit` column (required with `value`): each row is
  converted by its own unit, NO2 in ppb at 1.88 micrograms per cubic
  metre per ppb (the WHO 2021 conversion at 25 C and 1 atm), and any
  other unit is an error. With a CSV or the demo data the exposed are
  the rows above `ref`: `expoprev` is their share and `expomean` their
  mean, so Levin's formula is not diluted twice.

- expomean, expoprev:

  Scalar inputs used when neither `demo` nor `expcsv` is given: the mean
  exposure among the exposed and the share of the population exposed.
  They are required together: a prevalence of zero silently zeroes the
  burden. Default `NULL` (not given).

- ref:

  Counterfactual reference concentration; `NULL` takes the pollutant's
  default (PM2.5 5.8, NO2 10; see
  [`crfpm25`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)).

- brate:

  Baseline outcome rate per 100,000 per year (unlike
  [`polbrdn`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md),
  which takes a rate per person-year). Default 500.

- basrateper:

  The denominator `brate` is quoted per: 100,000 (the default), or 1 for
  a rate per person-year such as a crude death rate of 0.012.

- pop:

  Population at risk (persons). Default 1e6.

- rare:

  `TRUE` when the outcome really is rarer than one case per 100,000 per
  year. Without it a rate that converts to less than that is an
  assumption failure, because it is also what a rate per person-year
  passed as per 100,000 looks like (0.008 per person-year is 800 per
  100,000; as 0.008 per 100,000 the burden is 100,000 times too small).
  Default `FALSE`.

- hirate:

  `TRUE` when the outcome really is more common than 10,000 per 100,000
  a year (no population's all-cause death rate is); without it such a
  rate is an assumption failure (default `FALSE`).

- report:

  A result of `vrfpol()` (or a list with the same parts); anything else
  is refused with an R error.

- x:

  A result of `vrfpol()`.

- ...:

  Not used here.

## Value

`vrfpol()`: the report as a list of class `vrfpol`; its `status` is
`"ok"`, `"assumption_failure"` or `"error"`, and the attribute
`exitstat` carries a command-line exit code (0, 1 or 2). An argument the
pipeline cannot use (no exposure data at all, a vector where a single
number is expected, an unknown outcome, a missing reference, a directory
as `expcsv`) is an `"error"` report with exit status 2, not an R error
(`poll` aside, see the description); an exposure at or below the
reference is a valid run with zero attributable cases. An `"error"`
report holds only `status` and `error` (the message). The others hold
`command`, `pollutant`, `outcome`, `region`, `years`, `dsou` (the data
source), `inputs` (the resolved exposure mean and prevalence, the rate
per 100,000, the population, the reference and the rows dropped),
`assumptions` (a list of `assumption`, `ok`, `note`) and `pipeline`
(`crf`, `paf`, `pafci`, `displaced`, `burden` and `equity`, which is
`NULL` without income data); with `"assumption_failure"` `pipeline` is
`list(skipped = TRUE, reason = "assumptions")`. `polrpttxt()`: a single
character string with embedded newlines, ending in a `STATUS:` line (or
`"ERROR:"` and the message for an error report).
[`print()`](https://rdrr.io/r/base/print.html) writes that text and
returns `x` invisibly.

## Details

In environmental criminology the report is the burden side of green
criminology: the harm a pollutant does to a population and how it falls
by income, from monitoring data an agency or a court can be given.

The assumption log checks that the exposure mean is finite and
non-negative and at most 10,000 micrograms per cubic metre, the
prevalence is in \\\[0, 1\]\\, the baseline rate (converted to per
100,000) is zero or between 1 and 10,000 per 100,000 a year (from 1e-6
with `rare`, up to 100,000 with `hirate`), the population is positive
and at most 10 billion, the reference is finite and non-negative, and
the pollutant has a concentration-response function. Any failure gives
status `"assumption_failure"` and skips the stages.

With data (a CSV or the demo), the `"exposed"` are the rows above the
reference: their mean is `expomean` and their share `expoprev`. Empty
cells and missing-value tokens (`NA`, `n/a`, `null`, `-` ...) are
dropped with a message; text that is not a number (a detection-limit
flag such as `"<2"`) and negative values stop the run with an error
report. A gzip, bzip2 or xz file is decompressed (to at most 1 GiB, and
at most 200 times its size or 64 MiB, whichever is more); UTF-16 and
Latin-1 files are decoded. An `income` column, when present and numeric,
gives the equity stage
([`expconcidx`](https://rootcoder007.github.io/crimlab/reference/expconcidx.md)).

The stages:
[`crfpm25`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
or
[`crfno2`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md),
which give the relative risk \\RR\\ at the exposure mean \\\bar x\\;
[`attrfrac`](https://rootcoder007.github.io/crimlab/reference/attrfrac.md),
Levin's attributable fraction \$\$PAF = \frac{p (RR - 1)}{1 + p (RR -
1)},\$\$ with \\p\\ the share exposed (`expoprev`), and its interval
from the curve's interval of \\RR\\;
[`mortdisp`](https://rootcoder007.github.io/crimlab/reference/mortdisp.md)
for removing the excess exposure \\\Delta = \max(0, \bar x - x\_{ref})\\
over the exposed population, the cases \$\$y_0 \\ N p \\ (1 - e^{-\beta
\Delta}), \qquad \beta = \frac{\log RR}{\max(\Delta, 10^{-9})},\$\$ with
\\x\_{ref}\\ the reference concentration (`ref`), \\y_0\\ the baseline
rate per person-year (`brate` divided by 100,000) and \\N\\ the
population (`pop`); and
[`polbrdn`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md).
The results are estimates of a burden in a population under the curve's
assumptions, never a count of identified deaths or cases, and say
nothing about any one person. The demo data are 1,000 simulated units
with lognormal exposures at the scale of Toronto NO2 or PM2.5 levels and
five income groups, drawn from R's generator with a fixed seed (R's own
random stream is restored).

**Notation.** The exposure \\x_i\\ of unit \\i\\ (or the given mean),
the reference level, the baseline rate and the population; the symbols
of the stages are those of their pages
([`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md),
[`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
and the burden functions).

**Algorithm.** The stages run in the fixed order above, each a closed
form; the assumption log is built before them, and a failed assumption
stops the report with `status` `"assumption_failure"`.

**Assumptions.** Those of the stages: the concentration-response curve
of
[`crfpm25()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
or
[`crfno2()`](https://rootcoder007.github.io/crimlab/reference/crfpm25.md)
holds for this population; every exposed unit is taken at the mean
exposure of the exposed, so the relative risk at that mean stands for
the group; the baseline rate holds for the whole population; and Levin's
fraction treats the exposed and the unexposed as alike apart from the
exposure. The assumption log checks the ranges of the inputs, not these.

## References

Levin, M. L. (19(3)53). The occurrence of lung cancer in man. *Acta Unio
Internationalis Contra Cancrum*, 9, 531-541.

World Health Organization (2021). *WHO global air quality guidelines:
particulate matter (PM2.5 and PM10), ozone, nitrogen dioxide, sulfur
dioxide and carbon monoxide*. World Health Organization, Geneva.

South, N. (1998). A green field for criminology? *Theoretical
Criminology*, 2(2), 211-233.
[doi:10.1177/1362480698002002004](https://doi.org/10.1177/1362480698002002004)

## See also

[`polbrdn`](https://rootcoder007.github.io/crimlab/reference/polbrdn.md)
and the other stage functions to run one step on its own.

## Examples

``` r
r <- vrfpol("no2", demo = TRUE)
r$status
#> [1] "ok"
r$pipeline$paf
#> [1] 0.02733115
cat(polrpttxt(r))
#> ==================================================================
#>   verify-pollution -- NO2 -> allcause
#>   data:   demo (synthetic)
#> ==================================================================
#> 
#> Inputs
#>   exposure mean:      24.261
#>   exposure prevalence:0.981
#>   baseline rate/100k: 500.00
#>   population:         1,000,000
#>   reference conc:     10
#> 
#> Assumption log
#>   [PASS] exposure finite and non-negative -- mean 24.26113743 vs ref 10
#>   [PASS] exposure within the concentration-response range (at most 10,000 ug/m3) -- exposure_mean=24.26114
#>   [PASS] prevalence in [0,1] -- exposure_prevalence=0.981
#>   [PASS] brate finite: zero, or between 1 and 10,000 per 100k -- brate=500 per 100k per year
#>   [PASS] population finite, positive and at most 10 billion -- population=1,000,000
#>   [PASS] reference finite and non-negative -- reference=10
#>   [PASS] pollutant supported by the CRFs -- Current CRFs: NO2 (log-linear), PM2.5 (log-linear all-cause; Burnett IER for IHD and stroke). Other pollutants reject.
#> 
#> Concentration-response
#>   RR:       1.0286
#>   source:   Huangfu & Atkinson (2020) Environ Int 144:105998; WHO (2021) Global AQ Guidelines
#> 
#> Attributable fraction (PAF): 0.0273  (95% CI 0.0138 to 0.0534, from the risk's limits)
#> 
#> Mortality displaced
#>   expected avoided deaths: 136.6
#> 
#> Burden of pollution
#>   attributable deaths:   136.7
#> 
#> Equity analysis
#>   concentration index: -0.0647
#> 
#> STATUS: ok

# Scalar inputs: a city of 2.8 million at a PM2.5 mean of 9.
s <- vrfpol("pm25", expomean = 9, expoprev = 1, brate = 750, pop = 2.8e6,
            reg = "Toronto")
s$pipeline$burden$attrcases
#> [1] 510.8617
attr(s, "exitstat")
#> [1] 0

# A CSV of simulated measurements with an income column.
f <- tempfile(fileext = ".csv")
utils::write.csv(data.frame(exposure = c(12, 18, 25, 31, 9), income = 1:5),
                 f, row.names = FALSE)
vrfpol("no2", expcsv = f)$pipeline$equity$concidx
#> [1] 0.02947368
unlink(f)

# A rate per person-year passed as per 100,000 fails an assumption ...
bad <- vrfpol("no2", expomean = 20, expoprev = 1, brate = 0.008)
bad$status
#> [1] "assumption_failure"
# ... and an argument it cannot use is an error report, not an R error.
vrfpol("no2")$error
#> [1] "no exposure data: pass expcsv, or expomean and expoprev, or demo = TRUE"
```
