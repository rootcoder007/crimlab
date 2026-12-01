# The TRIPOD checklist for a risk tool

Lists the 37 items of the TRIPOD statement for reporting a multivariable
prediction model (Collins, Reitsma, Altman and Moons 2015) that apply to
a development study, a validation study or both, records where each is
reported, and lists those not yet reported. It is a bookkeeping aid for
a report on a risk tool (Fazel et al. 2016 follow it); it does not judge
whether an item is reported adequately.

## Usage

``` r
tripod(ans = NULL, type = c("D", "V", "DV"))

# S3 method for class 'tripod'
print(x, ...)
```

## Arguments

- ans:

  `NULL`, or where each item is reported: a named character vector or
  list, names the item identifiers.

- type:

  The study: `"D"` (development, the default), `"V"` (validation) or
  `"DV"` (both).

- x:

  A result of `tripod()`.

- ...:

  Not used here.

## Value

A list of class `"tripod"`:

- tab:

  A data frame of 37 rows, one per item in the statement's order:
  `item`, `section`, `topic` and `study` (character, as in the section
  above), `need` (logical: the item applies to `type`), `where`
  (character, the value from `ans`; `NA` when not reported) and `done`
  (logical, `!is.na(where)`, whether or not `need`).

- miss:

  Character: the identifiers of the items needed and not reported, in
  the statement's order.

- type:

  As given (one string).

Worked case: with `type = "D"` and `ans` naming items 1, 10b and 16,
`miss` holds the other 28 of the 31 development items.

## The checklist

Each item has an identifier (`"1"` to `"22"`, some split as `"3a"`,
`"3b"`), a section of the report, a topic (paraphrased here; the wording
of the statement and its explanation and elaboration paper govern), and
the studies it applies to: `"D"` (development only: items 10a, 10b, 14a,
14b, 15a, 15b), `"V"` (validation only: 10c, 10e, 12, 13c, 17, 19a) or
`"DV"` (both). An item is needed when it applies to `type`; a study that
both develops and validates (`"DV"`) needs all 37. An item is reported
when `ans` gives it a value other than `NA`, `""` or `FALSE` (the value,
such as a page or section, is kept as text; `TRUE` is kept as `"yes"`).

## Conventions

Identifiers in `ans` are matched exactly (case does not matter); an
unknown identifier is refused by name. Items in `ans` that do not apply
to `type` are kept and marked as not needed.

## What it does not do

It does not read the report, score its quality, or cover the extensions
of the statement (for clustered data, for machine learning models, or
the 2024 update), whose items differ.

## References

Collins, G. S., Reitsma, J. B., Altman, D. G. and Moons, K. G. M.
(2015). Transparent reporting of a multivariable prediction model for
individual prognosis or diagnosis (TRIPOD): the TRIPOD statement.
*Annals of Internal Medicine*, 162(1), 55-63.
[doi:10.7326/M14-0697](https://doi.org/10.7326/M14-0697)

Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P.,
Larsson, H. and Mallett, S. (2016). Prediction of violent reoffending on
release from prison: derivation and external validation of a scalable
tool. *The Lancet Psychiatry*, 3(6), 535-543.
[doi:10.1016/s2215-0366(16)00103-6](https://doi.org/10.1016/s2215-0366%2816%2900103-6)

## See also

[`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md),
[`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md),
[`rskslm()`](https://rootcoder007.github.io/crimlab/reference/rskslm.md)
for the analyses items 10b, 10d and 16 ask about.

## Examples

``` r
r <- tripod(c("1" = "title", "10b" = "sec. 2.3", "16" = "Table 2"),
            type = "D")
r$miss
#>  [1] "2"   "3a"  "3b"  "4a"  "4b"  "5a"  "5b"  "5c"  "6a"  "6b"  "7a"  "7b" 
#> [13] "8"   "9"   "10a" "10d" "11"  "13a" "13b" "14a" "14b" "15a" "15b" "18" 
#> [25] "19b" "20"  "21"  "22" 
```
