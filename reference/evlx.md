# E-values: how strong an unmeasured confounder must be

The E-value of VanderWeele and Ding (2017): the smallest strength of
association, on the risk-ratio scale, that an unmeasured confounder
would need with both the treatment and the outcome to explain away an
estimate; and that of the confidence limit nearer the null.

## Usage

``` r
evlx(
  est,
  lo = NULL,
  hi = NULL,
  type = "rr",
  rare = FALSE,
  sd = NULL,
  true = NULL
)
```

## Arguments

- est:

  The estimate: one positive ratio, or one standardised difference.

- lo, hi:

  `NULL` or the confidence limits of a ratio.

- type:

  `"rr"`, `"or"`, `"hr"` or `"smd"`. Default `"rr"`.

- rare:

  `TRUE` when the outcome is rare (an odds or hazard ratio is then read
  as a risk ratio). Default `FALSE`.

- sd:

  `NULL` or the standard error of a standardised difference.

- true:

  `NULL` for the null (a ratio of 1, a difference of 0), or the true
  value to set the estimate against: one positive ratio, or one
  standardised difference.

## Value

A named numeric vector: `rr` (the estimate as a risk ratio), `evalue`
and `evlim` (the limit's E-value; `NA` without limits).

## Details

For a risk ratio \\RR \ge 1\\ the E-value is \$\$E = RR + \sqrt{RR (RR -
1)};\$\$ a ratio below 1 is inverted first. An odds or hazard ratio is a
risk ratio when the outcome is rare (`rare = TRUE`); otherwise an odds
ratio is taken to \\\sqrt{OR}\\ and a hazard ratio to \\(1 -
0.5^{\sqrt{HR}}) / (1 - 0.5^{\sqrt{1 / HR}})\\. A standardised mean
difference \\d\\ is taken to \\\exp(0.91 d)\\, its limits to \\\exp(0.91
d \mp 1.78\\ \mathrm{sd})\\ from its standard error `sd`. A large
E-value says only a strong confounder could explain the estimate away;
it does not show that none exists. The limit's E-value is 1 when the
interval holds the null. These are the conversions of the 'EValue'
package.

Against a true value other than the null (`true`, on the scale of `est`
and converted as it is), the estimate and its limits are divided by it
first: the strength a confounder would need to move the estimate to
`true`, as the `true` argument of the 'EValue' package.

Such an analysis assumes a range for what is not observed; as Kleinberg
et al. (2018, sec. I, note 11) point out, the true size of an unmeasured
influence is not known, so a conclusion that holds over the range
considered may fail outside it.

## Setting and notation

\\\theta\\ the estimate (`est`) on its scale, \\(L, U)\\ its limits,
\\\theta_0\\ = `true`; \\RR\\ the risk ratio it is converted to by
`type` (and `rare`), and \\RR^\* = RR / RR_0\\ against the converted
`true`; \\E(RR) = RR + \sqrt{RR (RR - 1)}\\ for \\RR \ge 1\\ and \\E(1 /
RR)\\ below 1.

## Algorithm

Convert, divide by the converted `true`, invert below 1, apply \\E\\;
for the limits, the one nearer 1 (\\L\\ when \\RR^\* \> 1\\, \\U\\ when
below) is treated the same way, and is 1 when the interval contains 1.
Closed forms.

## Assumptions

The bound of VanderWeele and Ding holds for any unmeasured confounder
(or set of them), on the risk-ratio scale, without assumptions on its
distribution; the conversions of odds ratios, hazard ratios and mean
differences are approximations (good for a common outcome with
\\\sqrt{OR}\\, for a normal outcome with \\e^{0.91 d}\\). Bias from
selection or measurement is not covered.

## References

VanderWeele, T. J. and Ding, P. (2017). Sensitivity analysis in
observational research: introducing the E-value. *Annals of Internal
Medicine*, 167(4), 268-274.
[doi:10.7326/M16-2607](https://doi.org/10.7326/M16-2607)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## Examples

``` r
evlx(3.9, 1.8, 8.7)
#>       rr   evalue    evlim 
#> 3.900000 7.263034 3.000000 
evlx(0.8, 0.71, 0.91, type = "hr")
#>        rr    evalue     evlim 
#> 0.8567726 1.6088913 1.3360826 
evlx(0.5, type = "smd", sd = 0.1)
#>       rr   evalue    evlim 
#> 1.576173 2.529142 1.968037 
# how strong a confounder must be to move a ratio of 3.9 down to 2
evlx(3.9, 1.8, 8.7, true = 2)
#>       rr   evalue    evlim 
#> 3.900000 3.311066 1.000000 
```
