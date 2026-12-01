# Altman Z-score of financial distress

The Z-score is a weighted sum of five ratios of a firm's balance sheet
and income statement; a low score is the profile of the firms that went
bankrupt in Altman's samples. With total assets \\TA\\: \\X_1 = WC /
TA\\ (working capital), \\X_2 = RE / TA\\ (retained earnings), \\X_3 =
EBIT / TA\\ (earnings before interest and taxes), \\X_4 = E / TL\\
(equity over total liabilities) and \\X_5 = S / TA\\ (sales).

## Usage

``` r
altz(
  wc,
  re,
  ebit,
  eq,
  ta,
  tl,
  sales = NULL,
  model = c("public", "private", "nonmfg")
)
```

## Arguments

- wc:

  Working capital: current assets less current liabilities.

- re:

  Retained earnings.

- ebit:

  Earnings before interest and taxes.

- eq:

  Equity: its market value for `"public"`, its book value for the two
  other models.

- ta:

  Total assets.

- tl:

  Total liabilities.

- sales:

  Sales; not used, and `NULL` by default, for `"nonmfg"`.

- model:

  `"public"` (the default), `"private"` or `"nonmfg"`.

## Value

A data frame with a row per firm-year: `z`, the score, and `zone`:
`"distress"`, `"grey"` or `"safe"`. `NA` where an input is missing or a
denominator is not above 0.

## Details

`"public"`, a listed manufacturer, with `eq` the market value of equity
(Altman 1968): \$\$Z = 1.2 X_1 + 1.4 X_2 + 3.3 X_3 + 0.6 X_4 + 1.0
X_5,\$\$ distress below 1.81 and safe above 2.99. `"private"`, an
unlisted manufacturer, with `eq` the book value of equity: \$\$Z' =
0.717 X_1 + 0.847 X_2 + 3.107 X_3 + 0.420 X_4 + 0.998 X_5,\$\$ distress
below 1.23 and safe above 2.90. `"nonmfg"`, a firm that is not a
manufacturer, or one of an emerging market, with book equity and without
the sales ratio: \$\$Z'' = 6.56 X_1 + 3.26 X_2 + 6.72 X_3 + 1.05
X_4,\$\$ distress below 1.10 and safe above 2.60. The three models,
their weights and their zones are set out in Altman et al. (2017).
Between the two cut-offs the score decides nothing: the "grey" zone. A
score equal to either cut-off is grey. The emerging-market score of
Altman (2005) adds a constant 3.25 to \\Z''\\ and has zones of its own;
this function does not add it.

The score is a screen. It was fitted to firms of one country and period,
and a low score is a reason to read the accounts, not a finding about
them.

Errors: an argument that is not numeric; arguments of different lengths
(a length of 1 is repeated); `sales` missing for a model that uses it;
`model` not one of the three.

## Setting and notation

One row per firm-year; \\WC\\, \\RE\\, \\EBIT\\, \\E\\, \\S\\, \\TA\\
and \\TL\\ the arguments `wc`, `re`, `ebit`, `eq`, `sales`, `ta` and
`tl` of that row, in one currency; \\X_1, \dots, X_5\\ the ratios above.
The weights are fixed constants, not estimated here.

## Algorithm

A closed form, row by row: the ratios, the weighted sum, then the zone
\\1 + 1\\Z \ge c_1\\ + 1\\Z \> c_2\\\\ of distress, grey and safe, \\c_1
\< c_2\\ the two cut-offs of the model. \\TA \le 0\\ or \\TL \le 0\\
gives `NA`.

## Assumptions

The weights are those of linear discriminant functions fitted to samples
of bankrupt and surviving firms; using them elsewhere assumes the firm
resembles those samples (country, period, industry) and that its
accounts are stated on comparable principles.

## References

Altman, E. I. (1968). Financial ratios, discriminant analysis and the
prediction of corporate bankruptcy. *The Journal of Finance*, 23(4),
589-609.
[doi:10.1111/j.1540-6261.1968.tb00843.x](https://doi.org/10.1111/j.1540-6261.1968.tb00843.x)

Altman, E. I., Iwanicz-Drozdowska, M., Laitinen, E. K. and Suvas, A.
(2017). Financial distress prediction in an international context: a
review and empirical analysis of Altman's Z-score model. *Journal of
International Financial Management & Accounting*, 28(2), 131-171.
[doi:10.1111/jifm.12053](https://doi.org/10.1111/jifm.12053)

Altman, E. I. (2005). An emerging market credit scoring system for
corporate bonds. *Emerging Markets Review*, 6(4), 311-323.
[doi:10.1016/j.ememar.2005.09.007](https://doi.org/10.1016/j.ememar.2005.09.007)

## See also

[`benm()`](https://rootcoder007.github.io/crimlab/reference/benm.md) for
the score of earnings manipulation.

## Examples

``` r
# two years of one listed manufacturer (millions)
altz(
  wc = c(120, 40), re = c(300, 180), ebit = c(90, -15),
  eq = c(800, 150), ta = c(1000, 950), tl = c(400, 700),
  sales = c(1100, 900)
)
#>          z     zone
#> 1 3.161000     safe
#> 2 1.339624 distress
altz(120, 300, 90, 600, 1000, 400, model = "nonmfg")
#>       z zone
#> 1 3.945 safe
try(altz(120, 300, 90, 600, 1000, 400))
#> Error : altz: `sales` is needed for model "public".
```
