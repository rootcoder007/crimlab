# Capture-recapture estimates of a hidden population

How many offenders, victims or incidents no list records, from the
overlap of two or three lists (police records, hospital records, a
survey). With \\n_1\\ and \\n_2\\ on the two lists and \\m\\ on both,
the Lincoln-Petersen estimate \\\hat N = n_1 n_2 / m\\ (Lincoln 1930)
assumes the lists are independent; when being on one list changes the
odds of being on the other by at most a factor \\\kappa\\ = `kappa`, the
truth lies within \\\[n_1 n_2 / (\kappa m), \kappa n_1 n_2 / m\]\\
(`lower`, `upper`), and no data can narrow that box. Chapman's estimate
and Seber's standard error are \$\$\tilde N = \frac{(n_1 + 1)(n_2 +
1)}{m + 1} - 1, \qquad \mathrm{se} = \sqrt{\frac{(n_1 + 1)(n_2 +
1)(n_1 - m)(n_2 - m)}{(m + 1)^2 (m + 2)}}.\$\$

## Usage

``` r
crcap(x, kappa = 1, int = NULL)
```

## Arguments

- x:

  `c(n1, n2, m)`, the sizes of two lists and their overlap (named so or
  in that order), or the seven cells of three lists, named by
  membership: `"100"`, `"010"`, `"001"`, `"110"`, `"101"`, `"011"`,
  `"111"`. Counts from 0.

- kappa:

  The largest factor by which being on one list changes the odds of
  being on the other: one number from 1 (two lists). Default `1`.

- int:

  `NULL` (no `sens`), or three-way log interactions at which to give the
  missing cell (three lists).

## Value

An object of class `crcap`, a list: `type` (`"two"` or `"three"`);
`est`, a named vector (two lists: `petersen`, `lower`, `upper`,
`chapman`, `se`, `floor`; three: `observed`, `missing`, `total`);
`pairs` (three lists: `lists`, `n1`, `n2`, `m`, `floor`, `petersen`,
`chapman`) and `sens` (with `int`: `int`, `missing`, `total`), otherwise
`NULL`.

## Details

With three lists the seven observed cells identify the never-listed cell
only under an assumption on the three-way interaction of a log-linear
model: with none, it is \$\$\hat m\_{000} = \frac{m\_{100}\\ m\_{010}\\
m\_{001}\\ m\_{111}}{m\_{110}\\ m\_{101}\\ m\_{011}},\$\$ and a
three-way log interaction \\t\\ multiplies it by \\e^{-t}\\; `int` gives
that sensitivity. The pairwise estimates are given beside it, each at
least the number seen on either of its two lists (`floor`). See
`proof("crcap")`.

Every estimate assumes a closed population (no one joins or leaves
between the lists) and that each person is matched correctly across
them; the dark number it gives is a model's figure, not a count.

## Setting and notation

A closed population of \\N\\ (the estimand); two lists of sizes \\n_1,
n_2\\ with \\m\\ on both; with three lists, \\m\_{abc}\\ the number on
list 1 (\\a = 1\\) or not (\\a = 0\\), and so on, \\m\_{000}\\
unobserved; \\\kappa \ge 1\\ the bound on the odds ratio between the
lists; \\t\\ a three-way log interaction.

## Algorithm

Closed forms: the Lincoln-Petersen and Chapman estimates, Seber's
standard error, the bounds by \\\kappa\\; with three lists the
no-three-way-interaction estimate of \\m\_{000}\\ and its value at each
`int`, the total \\\sum m\_{abc}\\ plus it, and the pairwise
Lincoln-Petersen estimates on the margins (each floored at the number
seen on either list). No model is fitted; the three-list estimate is the
closed form of the log-linear model's MLE.

## References

Lincoln, F. C. (1930). *Calculating Waterfowl Abundance on the Basis of
Banding Returns*. Circular 118. Washington, DC: United States Department
of Agriculture.

Chapman, D. G. (1951). Some properties of the hypergeometric
distribution with applications to zoological sample censuses.
*University of California Publications in Statistics*, 1, 131-160.

Seber, G. A. F. (1970). The effects of trap response on tag recapture
estimates. *Biometrics*, 26(1), 13-22.
[doi:10.2307/2529040](https://doi.org/10.2307/2529040)

Fienberg, S. E. (1972). The multiple recapture census for closed
populations and incomplete 2^k contingency tables. *Biometrika*, 59(3),
591-603.
[doi:10.1093/biomet/59.3.591](https://doi.org/10.1093/biomet/59.3.591)

## Examples

``` r
crcap(c(n1 = 500, n2 = 400, m = 80), kappa = 1.5)
#> crcap: two lists 
#>  petersen     lower     upper   chapman        se     floor 
#> 2500.0000 1666.6667 3750.0000 2479.2593  224.0262  820.0000 
crcap(c("100" = 120, "010" = 90, "001" = 60, "110" = 30, "101" = 20,
        "011" = 15, "111" = 8), int = c(-0.5, 0, 0.5))
#> crcap: three lists 
#> observed  missing    total 
#>      343      576      919 
#>  lists  n1  n2  m floor petersen  chapman
#>    1-2 178 143 38   283 669.8421 659.9231
#>    1-3 178 103 28   253 654.7857 640.9310
#>    2-3 143 103 23   223 640.3913 623.0000
#>   int  missing     total
#>  -0.5 949.6635 1292.6635
#>   0.0 576.0000  919.0000
#>   0.5 349.3617  692.3617
```
