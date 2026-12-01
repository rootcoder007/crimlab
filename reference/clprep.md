# Presets: a published dataset's columns onto a generic function's arguments

A preset says how the columns of one published dataset (an Ontario
segregation table, the Special Investigations Unit's cases, a
use-of-force file) feed the arguments of one of crimlab's generic
functions, so that `generic(clprep(data, preset))` gives the published
analysis while the same generic runs on anyone's data given as plain
vectors. A preset describes a layout and ships no data: the user
supplies the table. The columns a preset reads (directly, in a filter or
in a recipe) are the layout a table needs (what a zero-row template
would hold);
[`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
checks a table against them.

## Usage

``` r
clprep(data = NULL, preset = NULL)
```

## Arguments

- data:

  The dataset: a data frame with the columns the preset names. `NULL`
  (the default, with `preset` `NULL`) lists the presets.

- preset:

  The preset's name, as `clprep()` lists them, or a preset of one's own:
  a data frame of rows laid out as those of `presets.tsv` (`preset`,
  `generic` and `arg` needed, the other columns optional); `NULL` for
  the list.

## Value

With a preset, an object of class `clpre`: a list of the generic's
arguments, named by argument (a vector, or a data frame when several
rows give one argument), which the generic takes as its first argument,
with attributes `preset`, `generic`, `source`, `units` and `note`
(character) and `drop` (integer, the rows dropped). Without one, a data
frame of the presets, one row each (140 in this release) and four
character columns: `preset`, `generic` (the function it feeds:
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md),
[`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md),
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md),
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
and others), `args` (the arguments it fills, separated by spaces) and
`source` (the publisher and table it lays out).

## Details

The presets are rows of `presets.tsv` (in the installed package's
`presets` folder), one per preset and argument: `preset`, `generic`,
`arg`, `column` (the dataset's column), `recode`, `filter`, `units`,
`note`, `source`. Python reads the same file. A `recode` is one of:
empty (the column as it is); `fac` (a factor, one effect per value);
`num` (numbers; `num:a,b` with the codes a and b missing, as a survey's
998 and 999); `pct` (numbers over 100); `one` (a 1 for every row);
`flag` (1 for yes, y, true, t, 1 or a positive number, 0 otherwise);
`dum` (one 0 or 1 column per value but the first, named by the column
and the value); `sub:a,b` (characters a to b, as a year from an ISO
date); `const:v` (the argument is v, a number when it reads as one, no
column); or a mapping `x|y=1;has:abc=1;*=0` from labels, compared
without case or surrounding space (`has:` a label containing the text),
to values, `*` covering every other label and `*=NA` dropping those
rows. A `filter` `col=value` keeps the rows whose column has that value.
An argument given by several rows (or by `dum`) is a data frame of their
columns, as `adj` always is. An `arg` of `recipe` derives columns first,
in the order of the rows: `keep` drops the rows missing any of the
columns named in `recode`; `long` stacks the two count columns named in
`recode` as `count` with `with` 1 for the first; `acvm` and `pyr` reduce
one row per placement to one per person and year (`acvm`: `ac`, the
number of distinct combinations of the three alert flags over the
person's rows; `vm`, the region changes, within a row and from the
person's previous row; `hiac`, `ac >= 2`; `pyr`: `np`, the placements;
`nreg`, the distinct regions; `ac`), and `acnv` does so the naive way
(`acn`, the most alert flags on one row; `vmany`, 1 when any row changes
region; `hiacn`, `acn >= 2`); `pairb` adds `tb` (two or more of the
three alert flags) and `yb` (`Number_Of_Placements` of 2 or more);
`pairc` adds `tc` (the region at placement differs from the most recent)
and `yc` (`NumberConsecutiveDays_Segregation` capped at its 99th
percentile); `gent` takes the columns `inc,rent,colg,rentg` named in
`recode` (and optionally the two quantiles, `0.5,0.667` by default) and
adds `gent`, a factor: `ineligible` unless baseline income and rent are
both at most their first quantile, then `gentrified` when the growth in
college graduates and in rent both reach their second quantile, else
`eligible`; `pop` takes `count;rate;per` (separated by semicolons, as
column names may hold commas) and adds `pop`, the population
`count / rate * per` that a published rate implies.

## Derived quantities

The few numbers a preset computes, exactly: `pct` gives \\x / 100\\;
`pop` gives \\\mathrm{pop} = \mathrm{count} / \mathrm{rate} \times
\mathrm{per}\\; `pairc` gives \\y^c_i = \min(y_i, q\_{0.99})\\ with
\\q\_{0.99}\\ the type-7 sample quantile
([`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)) of the
segregation days over the rows kept, a day count that is not a number
counting as 0; `gent`, with \\Q_p(v)\\ the type-7 quantile over all rows
(missing values left out) and \\(p_1, p_2)\\ the two quantiles (default
0.5 and 0.667), calls a row eligible when \\\mathrm{inc} \le
Q\_{p_1}(\mathrm{inc})\\ and \\\mathrm{rent} \le
Q\_{p_1}(\mathrm{rent})\\, and gentrified when it is eligible and
\\\mathrm{colg} \ge Q\_{p_2}(\mathrm{colg})\\ and \\\mathrm{rentg} \ge
Q\_{p_2}(\mathrm{rentg})\\ (the quantiles are of every row, not of the
eligible rows only). Every other recode copies, relabels or counts.

Rows with a missing value in any column the preset reads are dropped, as
the source analyses drop them, and so are the rows a `filter` leaves out
and those a mapping sends to `NA`. Their number is the attribute `drop`;
rows a recipe removes are not counted in it.

Outside R, `clab_jrun()` (the command line, Python and the bindings)
gives the same result: `args`, the generic's arguments, beside `preset`,
`generic`, `source`, `units`, `note` and `drop`. Text is ordered there
by its bytes, as R orders it under `LC_COLLATE=C`, so where R runs in
another locale the columns of a `dum` recode and the order of the
person-year recipes can differ for labels that sort differently there.

A preset reproduces the layout of a published analysis; it does not
check that the table given is the published one. Run
[`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
first on a table from another source.

Errors: `data` given without `preset`, or not a data frame; `preset` not
one name, or naming no preset; a preset table without the columns
`preset`, `generic` and `arg`, or holding more than one preset; `data`
missing a column the preset or a recipe reads; an unknown recipe; a
label that a mapping does not cover and no `*` row.

## See also

[`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
to check a table against a preset's layout, and
[`catchk()`](https://rootcoder007.github.io/crimlab/reference/catchk.md)
to audit categorical columns.

## Examples

``` r
head(clprep())
#>         preset generic               args
#> 1 otis-b03-cnt  cntreg y grp adj clus gee
#> 2 otis-b04-cnt  cntreg          y grp adj
#> 3 otis-b06-cnt  cntreg y grp adj clus gee
#> 4 otis-b07-cnt  cntreg   recipe y grp adj
#> 5 otis-b08-cnt  cntreg y grp adj clus gee
#> 6 otis-b09-cnt  cntreg          y grp adj
#>                                                                                                                        source
#> 1 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b03
#> 2 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b04
#> 3 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b06
#> 4 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b07
#> 5 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b08
#> 6 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b09
# a table laid out as the published OTIS c01 table (numbers made up)
d <- data.frame(EndFiscalYear = rep(2020:2022, each = 2),
                Gender = rep(c("Female", "Male"), 3),
                NumberIndividuals_RestrictiveConfinement =
                  c(40, 310, 52, 335, 47, 360))
p <- clprep(d, "otis-c01-cnt")
cntreg(p)
#> cntreg: 6 counts; reference 0
#> rate ratios (95% intervals):
#>   fit term       irr        lo        hi             p   sep
#>  pois    1 0.1383085 0.1158296 0.1651497 6.153279e-106 FALSE
#>    nb    1 0.1383085 0.1158295 0.1651499 6.174130e-106 FALSE
#> negative binomial theta 7656287; AIC Poisson 48.8636, negative binomial 50.86374
# the same model on plain vectors
cntreg(d$NumberIndividuals_RestrictiveConfinement, d$Gender == "Female",
       adj = factor(d$EndFiscalYear))
#> cntreg: 6 counts; reference FALSE
#> rate ratios (95% intervals):
#>   fit term       irr        lo        hi             p   sep
#>  pois TRUE 0.1383085 0.1158296 0.1651497 6.153279e-106 FALSE
#>    nb TRUE 0.1383085 0.1158295 0.1651499 6.174130e-106 FALSE
#> negative binomial theta 7656287; AIC Poisson 48.8636, negative binomial 50.86374
# a preset of one's own, for another agency's columns
mine <- data.frame(preset = "my-cnt", generic = "cntreg",
                   arg = c("y", "grp", "adj"),
                   column = c("count", "sex", "year"),
                   recode = c("", "f=1;*=0", "fac"))
e <- data.frame(count = c(4, 30, 6, 41), sex = c("f", "m", "f", "m"),
                year = c(1, 1, 2, 2))
cntreg(clprep(e, mine))
#> cntreg: 4 counts; reference 0
#> rate ratios (95% intervals):
#>   fit term       irr         lo        hi            p   sep
#>  pois    1 0.1408451 0.07265014 0.2730529 6.508047e-09 FALSE
#>    nb    1 0.1408451 0.07265012 0.2730530 6.508133e-09 FALSE
#> negative binomial theta 19839856; AIC Poisson 23.74163, negative binomial 25.74164
```
