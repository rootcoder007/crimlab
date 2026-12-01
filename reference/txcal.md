# Calibration line of an assay

Fits the calibration line of a quantitative assay (the response, an
analyte to internal standard peak-area ratio say, against the known
concentration of each calibrator) by weighted least squares, and reads
unknown samples off it. Weights `1/x^2` or `1/x` keep the precise low
calibrators from being swamped by the high ones, as is usual when the
error grows with the concentration. The limits of detection and of
quantitation follow the rule of ICH Q2(R2), section 3.2.3.3 (based on
the standard deviation of a linear response and a slope):
\$\$\mathrm{lod} = \frac{k_1 \sigma_0}{\|b\|}, \qquad \mathrm{loq} =
\frac{k_2 \sigma_0}{\|b\|}, \qquad \sigma_0 =
\frac{s}{\sqrt{w(x_0)}},\$\$ with \\b\\ the slope, \\s\\ the weighted
residual standard error and \\\sigma_0\\ the standard deviation of the
response that the weighted line gives at the lowest calibrator \\x_0\\,
where the guideline asks for it (calibrators "in the range of the DL and
QL"). Without weights \\\sigma_0 = s\\. The limits are then
concentrations under every weighting: they scale with the unit of
`conc`.

## Usage

``` r
txcal(conc, resp, w = "1/x^2", unk = NULL, k = c(3.3, 10))
```

## Arguments

- conc:

  The concentrations of the calibrators: positive numbers, at least
  three.

- resp:

  The response of each calibrator: finite numbers.

- w:

  The weights: `"1/x^2"`, `"1/x"`, `"none"`, or positive numbers, one
  per calibrator (default `"1/x^2"`).

- unk:

  `NULL` (default; no unknowns), or the responses of unknown samples:
  numbers or `NA`.

- k:

  The multipliers of the limits of detection and quantitation: two
  positive numbers (default `c(3.3, 10)`).

## Value

A list: `fit`, a named vector (`int` and `slope` of the line, `r2` the
weighted R squared, `sigma` the weighted residual standard error on
`n - 2` degrees of freedom, `lod` and `loq` the limits, in the unit of
`conc`); `unk`, `NULL` or a data frame with one row per unknown (`resp`,
`conc` the concentration read off the line, `flag`: `below_lod`,
`below_loq` or `quantifiable`); `w`, the weighting.

## Details

With calibrators \\(x_i, y_i)\\, weights \\w_i\\ and weighted means
\\\bar x_w\\, \\\bar y_w\\: \$\$b = \frac{\sum_i w_i (x_i - \bar
x_w)(y_i - \bar y_w)}{\sum_i w_i (x_i - \bar x_w)^2}, \qquad a = \bar
y_w - b \bar x_w, \qquad s = \sqrt{\frac{\sum_i w_i (y_i - a - b
x_i)^2}{n - 2}},\$\$ \$\$R^2 = 1 - \frac{\sum_i w_i (y_i - a - b
x_i)^2}{\sum_i w_i (y_i - \bar y_w)^2}, \qquad \mathrm{LOD} = \frac{k_1
\sigma_0}{\|b\|}, \qquad \mathrm{LOQ} = \frac{k_2 \sigma_0}{\|b\|},
\qquad \hat x = \frac{y - a}{b},\$\$ \\\sigma_0 = s / \sqrt{w\_{i_0}}\\
with \\i_0\\ the lowest calibrator (the first of equal ones). An unknown
is `below_lod` when \\\hat x \<\\ LOD, `below_loq` when below LOQ, and
`quantifiable` otherwise.

With weights, \\s\\ is in units of the response only where \\w = 1\\, so
the limits use \\\sigma_0\\. They rest on the weighted model's variance
function being right near the low end. A concentration read off the line
is an estimate with its own error; a flag is a screen to be confirmed by
the laboratory.

Errors: fewer than three calibrators; `conc` not positive, `resp` not
finite or of another length; weights not positive; `k` not two positive
numbers; calibrators that give no line (`conc` constant or a slope of
0).

**Notation.** Calibrators \\i = 1, \dots, n\\ with concentration
\\x_i\\, response \\y_i\\ and weight \\w_i\\ (\\1 / x_i^2\\, \\1 /
x_i\\, 1, or as given); unknowns with response \\y\\.

**Algorithm.** Closed-form weighted least squares; each unknown is read
off by inverting the line.

**Assumptions.** A straight line over the calibrated range with
independent errors whose variance is proportional to \\1 / w_i\\; no
interval is attached to a concentration read off the line, and a value
outside the calibrated range is an extrapolation.

## References

ICH (2023). *ICH Harmonised Guideline Q2(R2): Validation of Analytical
Procedures*, final version adopted 1 November 2023, section 3.2.3.3.
International Council for Harmonisation of Technical Requirements for
Pharmaceuticals for Human Use.
<https://database.ich.org/sites/default/files/ICH_Q2%28R2%29_Guideline_2023_1130.pdf>

## Examples

``` r
conc <- c(5, 10, 25, 50, 100, 250)
resp <- c(0.051, 0.098, 0.26, 0.49, 1.02, 2.47)
txcal(conc, resp, unk = c(0.03, 0.6))
#> $fit
#>          int        slope           r2        sigma          lod          loq 
#> 0.0005578058 0.0100118968 0.9990611257 0.0002794509 0.4605461069 1.3955942634 
#> 
#> $unk
#>   resp      conc         flag
#> 1 0.03  2.940721 quantifiable
#> 2 0.60 59.872990 quantifiable
#> 
#> $w
#> [1] "1/x^2"
#> 
```
