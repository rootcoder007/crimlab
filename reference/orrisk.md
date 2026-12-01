# Risks behind an odds ratio

An odds ratio is not a relative risk: it lies further from 1, and by
more the more common the outcome. Given the odds ratio, the overall rate
of the outcome and the share exposed, this returns the two risks and the
relative risk they imply. See `proof("orrisk")`.

## Usage

``` r
orrisk(or, rate, share)
```

## Arguments

- or:

  The odds ratio: one positive number.

- rate:

  The overall rate of the outcome, strictly between 0 and 1.

- share:

  The exposed share of the population, strictly between 0 and 1.

## Value

A named numeric vector: `exposed` and `unexposed` (the two risks), `rr`
(their ratio) and `or`. A risk closer to 1 than a double can hold is
returned as 1.

## Details

With \\OR\\ = `or`, \\q\\ = `rate` and \\s\\ = `share`, the risks \\a\\
(exposed) and \\b\\ (unexposed) solve \$\$s a + (1 - s) b = q, \qquad
\frac{a / (1 - a)}{b / (1 - b)} = OR,\$\$ and `rr` is \\a / b\\.

## Setting and notation

\\OR\\, \\q\\, \\s\\, \\a\\, \\b\\ as above; \\c = OR - 1\\, \\t = 1 -
s\\.

## Algorithm

With \\a = OR\\ b / (1 + c b)\\, the rate equation becomes the quadratic
\\t c b^2 + (1 + s c - q c) b - q = 0\\, negative at 0 and positive at
1, so it has one root in (0, 1), taken in a form free of cancellation;
an \\OR \< 1\\ is solved as \\1 / OR\\ with the groups exchanged. Closed
form.

## Assumptions

The odds ratio is the marginal (unadjusted) one of this population and
the rate and share are exact; an odds ratio adjusted for covariates
converts only approximately.

## Examples

``` r
orrisk(or = 3, rate = 0.4, share = 0.5)
#>   exposed unexposed        rr        or 
#> 0.5282202 0.2717798 1.9435596 3.0000000 
```
