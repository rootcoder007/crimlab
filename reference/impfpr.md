# The false positive rate the other rates imply

Chouldechova's (2017) identity: in any confusion table, the false
positive rate is \$\$\mathrm{fpr} = \frac{p}{1 - p} \cdot \frac{1 -
\mathrm{ppv}}{\mathrm{ppv}} \cdot (1 - \mathrm{fnr}),\$\$ from the base
rate \\p\\ (the share with the outcome), the positive predictive value
`ppv` (the share of those flagged who have the outcome) and the false
negative rate `fnr` (the share of those with the outcome who are not
flagged). So two groups whose scores are equally calibrated (the same
`ppv`) and miss equally (the same `fnr`) but whose base rates differ
must have different false positive rates: no score, however it is built,
can equalise all three. The identity is arithmetic, true of any tool on
any data; it says which equalities cannot hold together, not which one
should give way. See `proof("impfpr")`. Notation as above, one triple
\\(p, \mathrm{ppv}, \mathrm{fnr})\\ per group. Algorithm: the closed
form. Assumptions: none beyond the definitions of the rates (population
or sample values alike).

## Usage

``` r
impfpr(p, ppv, fnr)
```

## Arguments

- p:

  Base rates, strictly between 0 and 1.

- ppv:

  Positive predictive values, above 0 and at most 1.

- fnr:

  False negative rates, from 0 and below 1. The three have one length
  (or length 1); named ones are matched by name.

## Value

The false positive rates, one per triple.

## Details

Errors: a base rate not strictly between 0 and 1, a `ppv` not above 0 or
above 1, an `fnr` below 0 or not below 1, lengths that do not match.

Berk (2019, sec. 6.4) gives the practical reading: except in very
improbable settings, equal false positive and false negative rates
across groups and equal forecasting accuracy cannot both hold.

Barocas, Hardt and Narayanan (2023, ch. 3, Proposition 5) prove the
conflict between separation and sufficiency for a binary classifier with
a non-zero false positive rate from \\\mathrm{ppv} = (1 -
\mathrm{fnr})\\ p / ((1 - \mathrm{fnr})\\ p + \mathrm{fpr} (1 - p))\\,
which solved for `fpr` is the identity above.

## References

Chouldechova, A. (2017). Fair prediction with disparate impact: a study
of bias in recidivism prediction instruments. *Big Data*, 5(2), 153-163.
[doi:10.1089/big.2016.0047](https://doi.org/10.1089/big.2016.0047)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
# the same ppv and fnr, different base rates: different fpr
impfpr(p = c(a = 0.3, b = 0.5), ppv = 0.6, fnr = 0.25)
#>         a         b 
#> 0.2142857 0.5000000 
```
