# Doses of classic psychedelics in clinical research

The doses of psilocybin and LSD given in published controlled studies,
with conversions: a dose per kilogram for a body weight, a fixed dose to
milligrams per kilogram, and a mass of dried *Psilocybe* mushrooms to
the range of psilocybin it may hold. An aid for reading research and
case files: it holds no guidance on use, and the effect of a dose
differs between people and settings.

## Usage

``` r
psydose(weight = NULL, dose = NULL, mush = NULL, unit = c("kg", "lb"))
```

## Arguments

- weight:

  `NULL` or a body weight, in `unit`: adds to the table the amount each
  dose comes to for that weight (`atwt`) and per kilogram (`perkg`).

- dose:

  `NULL` or fixed doses to convert to amounts per kilogram (any unit;
  needs `weight`).

- mush:

  `NULL` or masses of dried mushroom in grams.

- unit:

  `"kg"` (the default) or `"lb"`: the unit of `weight`.

## Value

A list: `tab`, the studies' doses (`sub`, `dose`, `unit`, `basis`:
`"fixed"`, `"per kg"` or `"per 70 kg"`; `source`; and with `weight`,
`atwt` and `perkg`); `conv` (with `dose`: `dose`, `perkg`; else `NULL`);
and `mush` (with `mush`: `g`, `lo` and `hi`, milligrams of psilocybin
and psilocin together; else `NULL`).

## Details

The literature checked for this function does not define bands such as
"low", "moderate" and "high" in one agreed table, so none is given: each
row is a dose a named study gave.

- Psilocybin 0.3, 0.45 and 0.6 mg/kg by mouth, and the fixed 25 mg that
  their simulation found to approximate the exposure of 0.3 mg/kg (Brown
  et al. 2017).

- Psilocybin 20 and 30 mg/70 kg (weight-adjusted), and about 25 mg
  fixed, in ten studies of 288 participants, where body weight (49 to
  113 kg) did not change the subjective effects (Garcia-Romeu et al.
  2021).

- Psilocybin 15, 25 and 30 mg fixed (Holze et al. 2023).

- LSD 25, 50, 100 and 200 \\\mu\\g by mouth (Holze et al. 2021) and 100
  and 200 \\\mu\\g (Dolder et al. 2017).

Mushrooms: psilocybin and psilocin together ran from 0.1% to nearly 2%
of the dry weight across collections of the species in use in the
Pacific Northwest (Beug and Bigwood 1982), and in one species varied by
a factor of four between harvests of one culture and over ten between
collections (Bigwood and Beug 1982). `mush` gives the range at 0.1% and
2%, never a point value: the content of a given mushroom is unknown
without analysis.

**Notation.** With \\w\\ the weight in kilograms (pounds times
0.45359237) and \\d\\ a study's dose, `atwt` \\= d\\ (fixed), \\d w\\
(per kg) or \\d w / 70\\ (per 70 kg), and `perkg` \\=\\ `atwt` \\/ w\\;
`conv` is `dose` \\/ w\\; a mass \\g\\ of dried mushroom gives `lo` \\=
0.001 \times 1000 g\\ and `hi` \\= 0.02 \times 1000 g\\ mg. Nothing is
estimated.

**Assumptions.** The table holds what the named studies gave; the
mushroom range assumes a content between the lowest and highest shares
reported (0.1% and 2% of dry weight), which a given sample can fall
outside.

Errors: `weight` not one positive number, or missing where `dose` asks
for it; `dose` or `mush` not positive finite numbers; `unit` not `"kg"`
or `"lb"`.

## References

Brown, R. T., Nicholas, C. R., Cozzi, N. V., Gassman, M. C., Cooper, K.
M., Muller, D., Thomas, C. D., Hetzel, S. J., Henriquez, K. M., Ribaudo,
A. S. and Hutson, P. R. (2017). Pharmacokinetics of escalating doses of
oral psilocybin in healthy adults. *Clinical Pharmacokinetics*, 56(12),
1543-1554.
[doi:10.1007/s40262-017-0540-6](https://doi.org/10.1007/s40262-017-0540-6)

Garcia-Romeu, A., Barrett, F. S., Carbonaro, T. M., Johnson, M. W. and
Griffiths, R. R. (2021). Optimal dosing for psilocybin pharmacotherapy:
considering weight-adjusted and fixed dosing approaches. *Journal of
Psychopharmacology*, 35(4), 353-361.
[doi:10.1177/0269881121991822](https://doi.org/10.1177/0269881121991822)

Holze, F., Becker, A. M., Kolaczynska, K. E., Duthaler, U. and Liechti,
M. E. (2023). Pharmacokinetics and pharmacodynamics of oral psilocybin
administration in healthy participants. *Clinical Pharmacology &
Therapeutics*, 113(4), 822-831.
[doi:10.1002/cpt.2821](https://doi.org/10.1002/cpt.2821)

Holze, F., Vizeli, P., Ley, L., Müller, F., Dolder, P., Stocker, M.,
Duthaler, U., Varghese, N., Eckert, A., Borgwardt, S. and Liechti, M. E.
(2021). Acute dose-dependent effects of lysergic acid diethylamide in a
double-blind placebo-controlled study in healthy subjects.
*Neuropsychopharmacology*, 46(3), 537-544.
[doi:10.1038/s41386-020-00883-6](https://doi.org/10.1038/s41386-020-00883-6)

Dolder, P. C., Schmid, Y., Steuer, A. E., Kraemer, T., Rentsch, K. M.,
Hammann, F. and Liechti, M. E. (2017). Pharmacokinetics and
pharmacodynamics of lysergic acid diethylamide in healthy subjects.
*Clinical Pharmacokinetics*, 56(10), 1219-1230.
[doi:10.1007/s40262-017-0513-9](https://doi.org/10.1007/s40262-017-0513-9)

Beug, M. W. and Bigwood, J. (1982). Psilocybin and psilocin levels in
twenty species from seven genera of wild mushrooms in the Pacific
Northwest, U.S.A. *Journal of Ethnopharmacology*, 5(3), 271-285.
[doi:10.1016/0378-8741(82)90013-7](https://doi.org/10.1016/0378-8741%2882%2990013-7)

Bigwood, J. and Beug, M. W. (1982). Variation of psilocybin and psilocin
levels with repeated flushes (harvests) of mature sporocarps of
*Psilocybe cubensis* (Earle) Singer. *Journal of Ethnopharmacology*,
5(3), 287-291.
[doi:10.1016/0378-8741(82)90014-9](https://doi.org/10.1016/0378-8741%2882%2990014-9)

## See also

[`pkconc()`](https://rootcoder007.github.io/crimlab/reference/pkconc.md)
for the concentration over time.

## Examples

``` r
psydose()$tab
#>           sub   dose unit     basis                   source
#> 1  psilocybin   0.30   mg    per kg        Brown et al. 2017
#> 2  psilocybin   0.45   mg    per kg        Brown et al. 2017
#> 3  psilocybin   0.60   mg    per kg        Brown et al. 2017
#> 4  psilocybin  25.00   mg     fixed        Brown et al. 2017
#> 5  psilocybin  20.00   mg per 70 kg Garcia-Romeu et al. 2021
#> 6  psilocybin  30.00   mg per 70 kg Garcia-Romeu et al. 2021
#> 7  psilocybin  25.00   mg     fixed Garcia-Romeu et al. 2021
#> 8  psilocybin  15.00   mg     fixed        Holze et al. 2023
#> 9  psilocybin  25.00   mg     fixed        Holze et al. 2023
#> 10 psilocybin  30.00   mg     fixed        Holze et al. 2023
#> 11        lsd  25.00   ug     fixed        Holze et al. 2021
#> 12        lsd  50.00   ug     fixed        Holze et al. 2021
#> 13        lsd 100.00   ug     fixed        Holze et al. 2021
#> 14        lsd 200.00   ug     fixed        Holze et al. 2021
#> 15        lsd 100.00   ug     fixed       Dolder et al. 2017
#> 16        lsd 200.00   ug     fixed       Dolder et al. 2017
psydose(weight = 85)$tab[1:7, ]
#>          sub  dose unit     basis                   source     atwt     perkg
#> 1 psilocybin  0.30   mg    per kg        Brown et al. 2017 25.50000 0.3000000
#> 2 psilocybin  0.45   mg    per kg        Brown et al. 2017 38.25000 0.4500000
#> 3 psilocybin  0.60   mg    per kg        Brown et al. 2017 51.00000 0.6000000
#> 4 psilocybin 25.00   mg     fixed        Brown et al. 2017 25.00000 0.2941176
#> 5 psilocybin 20.00   mg per 70 kg Garcia-Romeu et al. 2021 24.28571 0.2857143
#> 6 psilocybin 30.00   mg per 70 kg Garcia-Romeu et al. 2021 36.42857 0.4285714
#> 7 psilocybin 25.00   mg     fixed Garcia-Romeu et al. 2021 25.00000 0.2941176
psydose(weight = 60, dose = 25)$conv
#>   dose     perkg
#> 1   25 0.4166667
psydose(mush = c(1, 3.5))$mush
#>     g  lo hi
#> 1 1.0 1.0 20
#> 2 3.5 3.5 70
try(psydose(dose = 25))
#> Error : psydose: `weight` is needed to convert `dose`.
```
