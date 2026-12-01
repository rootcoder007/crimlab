# Drift of a whole table between two releases

Compares a reference table and a current one column by column, with the
tests of this family: a numeric (or date) column by the two-sample
Kolmogorov-Smirnov test
([`drftks()`](https://rootcoder007.github.io/crimlab/reference/drftks.md))
and the population stability index
([`drftpsi()`](https://rootcoder007.github.io/crimlab/reference/drftpsi.md)),
a text, factor or logical column by the chi-square test of homogeneity
([`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md)).
`drftcal()` then says how often these screens fire on a table that has
not changed at all, which is what a flag has to be read against.

## Usage

``` r
drfttab(
  ref,
  cur,
  alpha = 0.01,
  psithr = 0.25,
  psiminn = 100L,
  bins = 10L,
  seed = 1L
)

drftcal(
  data,
  n = 50L,
  alpha = 0.01,
  seed = 1L,
  psithr = 0.25,
  psiminn = 100L,
  bins = 10L
)
```

## Arguments

- ref, cur:

  The reference and the current table: data frames. Only the columns
  named in both are compared.

- alpha:

  The level of each column's test, in (0, 1). Default `0.01`.

- psithr:

  The population stability index above which a numeric column is
  flagged; 0.25 is the conventional "material shift". Default `0.25`.

- psiminn:

  The fewest values each sample needs for `psithr` to count. Default
  `100`.

- bins:

  The number of quantile bins of the reference, one whole number from 2
  to 1,000,000; fewer are used when quantiles tie. Default `10`.

- seed:

  The seed of the Monte Carlo p-value
  [`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md)
  uses for small expected counts, and in `drftcal()` of the random
  splits too (there a whole number from 0, below \\2^{53}\\:
  [`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
  draws a seed for each split from it, and a split takes the rows of the
  smaller half of the uniforms drawn at its seed, so a seed gives the
  same splits in every language of the package). Default `1`.

- data:

  One table, known not to have drifted (one release).

- n:

  The number of random half-splits, from 1 to 1,000,000. Default `50`.

## Value

`drfttab()` an object of class `drfttab`, a data frame with a row per
shared column: `column`, `type` (`"numeric"`, `"label"` or `"other"`),
`test` (`"ks"`, `"homogeneity"` or `"none"`), `statistic`, `p`, `psi`
(`NA` for a label column), `nref`, `ncur`, `flag` and `note`; the
attributes `only` (the columns in one table alone: a list of `ref` and
`cur`), `alpha`, `psithr` and `psiminn`. `drftcal()` an object of class
`drftcal`, a list: `columns`, a data frame of `column` and `far` (the
share of splits on which it was flagged); `anyflag`, the share of splits
with at least one flag; `alpha`; `n`; and `alphafam`, `alpha` divided by
the number of columns, the level per column that holds the chance of any
false flag at `alpha` (Bonferroni).

## Details

`drfttab()` screens the columns the two tables share. A column is
flagged when its test rejects at `alpha`, or when its population
stability index is above `psithr` and both samples have at least
`psiminn` values (on fewer, binning noise alone crosses the usual
bands). A column that cannot be tested (all missing on one side, one
category, of a type that is neither numbers nor labels) has `flag` `NA`,
and `note` says why. Missing values (and, in a numeric column, infinite
ones) are left out of each test; `nref` and `ncur` are the counts that
entered it. In symbols, column \\c\\ is flagged when \$\$p_c \< \alpha
\quad \mbox{or} \quad \Big(PSI_c \> \psi \\ \mbox{and} \\
\min(n^{ref}\_c, n^{cur}\_c) \ge n\_{min}\Big),\$\$ \\p_c\\ the p-value
of its test, \\PSI_c\\ its population stability index (numeric columns
only), \\\psi\\ the `psithr` and \\n\_{min}\\ the `psiminn`.

Many columns mean many tests: at `alpha` 0.01, one column in a hundred
is flagged on unchanged data by the tests alone. `drftcal()` measures
this for the table at hand: it splits `data` at random into two halves
`n` times, runs `drfttab()` on each pair, and reports the share of
splits on which each column, and any column, was flagged. Each half has
half the rows (\\\lfloor m/2 \rfloor\\ of the \\m\\ rows drawn at
random, the other half the rest), so the rates describe a comparison at
that size. With \\f\_{cb}\\ 1 when column \\c\\ is flagged on split
\\b\\ (an untestable column counts 0), \\B\\ the splits (`n`) and \\C\\
the shared columns, \$\$far_c = \frac{1}{B} \sum\_{b=1}^{B} f\_{cb},
\qquad anyflag = \frac{1}{B} \sum\_{b=1}^{B} 1\Big\\\sum_c f\_{cb} \>
0\Big\\, \qquad alphafam = \frac{\alpha}{C}.\$\$ With independent
columns `anyflag` would be near \\1 - (1 - \alpha)^C\\; positively
correlated columns usually give less. A `far` well above `alpha` says
the column's screen fires on its own noise (a few distinct values, heavy
ties), and its flags on real releases should be discounted. A flag is a
prompt to look at the column, not proof that the data or the process
behind it changed.

Both functions exist in every language of the package. One branch is R's
alone: a column of labels with an expected count below 5 gets its
p-value from a Monte Carlo draw of R's generator
([`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md));
the other languages leave such a column untested (`flag` missing) and
say so in `note`.

Errors: `ref`, `cur` or `data` not a data frame; no shared column;
`alpha` outside (0, 1); `psithr` not a positive number; `psiminn`,
`bins` or `n` not a whole number of at least 1 (`bins` at least 2, `n`
at most 1,000,000); fewer than four rows in `data`; a `seed` that is not
one whole number (`drftcal()`: from 0).

For a risk tool, Berk (2019, sec. 2.2.1) advises tracking its
forecasting accuracy over time and revising it when changes in the law,
or drift in what lies behind the predictors, lower that accuracy enough
to matter: a drift flag is a reason to check accuracy, not a measure of
it.

## Setting and notation

Shared columns \\c = 1, \dots, C\\; for each, the test of its type, its
p-value \\p_c\\ and (numeric columns) \\PSI_c\\; splits \\b = 1, \dots,
B\\ of `data`; the symbols above.

## Algorithm

`drfttab()`: for each shared column, the type, the values used, the test
([`drftks()`](https://rootcoder007.github.io/crimlab/reference/drftks.md)
and
[`drftpsi()`](https://rootcoder007.github.io/crimlab/reference/drftpsi.md),
or
[`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md))
and the flag rule. No adjustment for the \\C\\ tests is made (`alphafam`
is offered for a Bonferroni reading). `drftcal()`: \\B\\ random
half-splits drawn at `seed`, `drfttab()` on each, and the shares above.

## Assumptions

The two releases are compared as two samples of independent rows; rows
that are the same units in both (a revised table) are not independent,
which makes the tests conservative for revisions and liberal for
clustered data. The calibration by half-splits measures the screen's
behaviour at half the table's size.

## References

Dunn, O. J. (1961). Multiple comparisons among means. *Journal of the
American Statistical Association*, 56(293), 52-64.
[doi:10.1080/01621459.1961.10482090](https://doi.org/10.1080/01621459.1961.10482090)

Massey, F. J. (1951). The Kolmogorov-Smirnov test for goodness of fit.
*Journal of the American Statistical Association*, 46(253), 68-78.
[doi:10.1080/01621459.1951.10500769](https://doi.org/10.1080/01621459.1951.10500769)

Wu, D. and Olson, D. L. (2010). Enterprise risk management: coping with
model risk in a large bank. *Journal of the Operational Research
Society*, 61(2), 179-190.
[doi:10.1057/jors.2008.144](https://doi.org/10.1057/jors.2008.144)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

## See also

[`drftks()`](https://rootcoder007.github.io/crimlab/reference/drftks.md),
[`drftpsi()`](https://rootcoder007.github.io/crimlab/reference/drftpsi.md),
[`drfthomog()`](https://rootcoder007.github.io/crimlab/reference/drfthomog.md)
for one column.

## Examples

``` r
set.seed(1)
ref <- data.frame(age = rnorm(300, 35, 9),
                  charge = sample(c("assault", "theft", "drugs"), 300, TRUE))
cur <- data.frame(age = rnorm(300, 39, 9),
                  charge = sample(c("assault", "theft", "drugs"), 300, TRUE))
drfttab(ref, cur)
#> drfttab: 2 columns, 1 flagged, 0 not testable (alpha 0.01, PSI above 0.25)
#>  column    type        test statistic        p   psi nref ncur  flag
#>     age numeric          ks     0.200 1.23e-05 0.309  300  300  TRUE
#>  charge   label homogeneity     2.029 3.63e-01    NA  300  300 FALSE
# how often the screens fire when nothing changed
drftcal(ref, n = 20)
#> drftcal: 20 half-splits of unchanged data at alpha 0.01
#> any column flagged on 5% of splits; per-column level for a family-wise 0.01: 0.005
#>  column  far
#>  charge 0.05
try(drfttab(ref, data.frame(other = 1)))
#> Error : drfttab: `ref` and `cur` share no column.
```
