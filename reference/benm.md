# Beneish M-score of earnings manipulation

The M-score is a weighted sum of eight indices, each a ratio of this
year to the year before, that were larger among the firms later found to
have manipulated their earnings than among their peers (Beneish 1999).
Every argument is the series of one firm, a value per year in order of
time; a score comes out for each year from the second.

## Usage

``` r
benm(rec, sales, cogs, ca, ppe, ta, dep, sga, debt, ni, cfo, cut = -1.78)
```

## Arguments

- rec:

  Net receivables.

- sales:

  Sales.

- cogs:

  Cost of goods sold.

- ca:

  Current assets.

- ppe:

  Net property, plant and equipment.

- ta:

  Total assets.

- dep:

  Depreciation of the year.

- sga:

  Selling, general and administrative expense.

- debt:

  Current liabilities plus long-term debt.

- ni:

  Income from continuing operations.

- cfo:

  Cash flow from operations.

- cut:

  The score above which a year is flagged. Default `-1.78`.

## Value

A data frame with a row per year from the second: `m`, the score, `flag`
(`TRUE` above `cut`), and the eight indices `dsri`, `gmi`, `aqi`, `sgi`,
`depi`, `sgai`, `tata` and `lvgi`. `NA` where an input is missing or a
ratio divides by 0.

## Details

With \\t\\ this year and \\t - 1\\ the year before: \\DSRI = (rec_t /
sales_t) / (rec\_{t-1} / sales\_{t-1})\\, days of sales in receivables;
\\GMI = gm\_{t-1} / gm_t\\ with \\gm = (sales - cogs) / sales\\, the
gross margin; \\AQI = q_t / q\_{t-1}\\ with \\q = 1 - (ca + ppe) / ta\\,
the share of assets that are neither current nor plant; \\SGI = sales_t
/ sales\_{t-1}\\; \\DEPI = r\_{t-1} / r_t\\ with \\r = dep / (dep +
ppe)\\, the rate of depreciation; \\SGAI = (sga_t / sales_t) /
(sga\_{t-1} / sales\_{t-1})\\; \\LVGI = (debt_t / ta_t) / (debt\_{t-1} /
ta\_{t-1})\\; and \\TATA = (ni_t - cfo_t) / ta_t\\, total accruals to
total assets, in the form of Beneish, Lee and Nichols (2013).
\$\$\begin{aligned} M = -4.84 &+ 0.920\\DSRI + 0.528\\GMI + 0.404\\AQI +
0.892\\SGI \\ &+ 0.115\\DEPI - 0.172\\SGAI + 4.679\\TATA - 0.327\\LVGI.
\end{aligned}\$\$ A score above `cut`, -1.78 by default (Beneish, Lee
and Nichols 2013), is flagged.

The score is a screen with many false alarms: a firm that grows fast for
honest reasons scores high. It is a reason to read the accounts.

Errors: an argument that is not numeric; fewer than two years; arguments
of different lengths; `cut` not one number.

## Setting and notation

Years \\t = 1, \dots, T\\ of one firm, \\T \ge 2\\; each lower-case name
above is the argument of that name in year \\t\\; a score for each \\t =
2, \dots, T\\. The weights and the constant -4.84 are fixed (Beneish
1999, the unweighted probit), not estimated here.

## Algorithm

A closed form: each index from the two years, then the weighted sum; an
index whose ratio is not finite (a division by 0) is `NA`, and so is the
score.

## Assumptions

The weights are probit coefficients from Beneish's sample of US firms of
1982-1992; the score is a screen under the assumption that the firm
resembles them, and its threshold trades false alarms for misses as in
that sample.

## References

Beneish, M. D. (1999). The detection of earnings manipulation.
*Financial Analysts Journal*, 55(5), 24-36.
[doi:10.2469/faj.v55.n5.2296](https://doi.org/10.2469/faj.v55.n5.2296)

Beneish, M. D., Lee, C. M. C. and Nichols, D. C. (2013). Earnings
manipulation and expected returns. *Financial Analysts Journal*, 69(2),
57-82. [doi:10.2469/faj.v69.n2.1](https://doi.org/10.2469/faj.v69.n2.1)

## See also

[`altz()`](https://rootcoder007.github.io/crimlab/reference/altz.md) for
the score of financial distress;
[`bnft()`](https://rootcoder007.github.io/crimlab/reference/bdig.md) for
the digits of the amounts themselves.

## Examples

``` r
# three years of one firm (millions)
benm(
  rec = c(100, 130, 210), sales = c(1000, 1150, 1500),
  cogs = c(600, 700, 980), ca = c(400, 450, 620),
  ppe = c(300, 320, 330), ta = c(900, 1000, 1300),
  dep = c(30, 31, 28), sga = c(150, 170, 200),
  debt = c(350, 400, 600), ni = c(80, 95, 160), cfo = c(85, 80, 40)
)
#>           m  flag     dsri      gmi      aqi      sgi     depi      sgai
#> 1 -2.133619 FALSE 1.130435 1.022222 1.035000 1.150000 1.029326 0.9855072
#> 2 -1.438917  TRUE 1.238462 1.128763 1.170569 1.304348 1.129223 0.9019608
#>         tata     lvgi
#> 1 0.01500000 1.028571
#> 2 0.09230769 1.153846
try(benm(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1))
#> Error : benm: two years at least are needed.
```
