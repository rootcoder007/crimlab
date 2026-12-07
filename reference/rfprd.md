# Forecasts from a kept forest, in R and outside it

`rfprd()` forecasts new rows from a forest kept by
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) or
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
with `keep = TRUE`: the result itself, its `mdl`, or that model as JSON
text or a JSON file. The command line, Python and the other bindings
have the same function on the same model (`crimlab rfprd`), and the
forecasts are the same to the last bit. `frmdl()` writes the model as
JSON (to `file`, when given) and reads JSON back into a result that
[`predict()`](https://rdrr.io/r/stats/predict.html) takes.

## Usage

``` r
rfprd(mdl, newx, type = c("class", "vote", "clogit"))

frmdl(x, file = NULL)
```

## Arguments

- mdl:

  A kept forest: an
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
  or
  [`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  result fitted with `keep = TRUE`, its `mdl`, or that model as JSON
  text or the path of a JSON file.

- newx:

  The rows to forecast: a numeric matrix with the columns of `x` (for a
  forest with categories, a data frame, as `x` was).

- type:

  For
  [`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md):
  `"class"` (the default), `"vote"` (the vote shares, one column per
  class) or `"clogit"` (the centred log shares).

- x:

  For `frmdl()`: a kept forest (a result or its `mdl`) to write, or JSON
  text or a file path to read.

- file:

  For `frmdl()` writing: `NULL` (return the text) or a file to write it
  to.

## Value

`rfprd()`: a list with `pred`, the forecasts (one number per row; for
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
the classes, or a matrix of one row per row and one column per class),
and for
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
`lev`, the classes. `frmdl()` writing: the JSON text (invisibly the
file, with `file`); reading: a result of class `rfor` or `rfcls` holding
`mdl` (and for `rfcls` the classes and columns) for
[`predict()`](https://rdrr.io/r/stats/predict.html).

## Setting and notation

A kept forest is \\B\\ trees over \\p\\ columns. Node \\k\\ (from 0,
over the whole forest) is a split on column \\j_k \ge 0\\ or a leaf
(\\j_k = -1\\). A numeric split sends a row \\x\\ to its left child when
\\x\_{j_k} \le c_k\\; a split of
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
on a column of \\L\\ categories sends category \\l\\ (from 0; \\-1\\ for
one the forest did not see) left when `cs[cat_k + l + 1]` is 1. For
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) the
forecast is the mean of the leaf values reached, \$\$\hat f(x) =
\frac{1}{B} \sum\_{b = 1}^{B} v\_{\ell_b(x)},\$\$ (summed in tree order
and then divided by \\B\\, as
[`predict()`](https://rdrr.io/r/stats/predict.html) does). For
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
the vote share of class \\c\\ is \$\$s_c(x) = \frac{1}{B} \sum\_{b =
1}^{B} 1\\\kappa\_{\ell_b(x)} = c\\,\$\$ \\\kappa\\ the class of a leaf;
`type = "class"` gives the class of the largest share (the first of tied
ones), `type = "clogit"` the centred log shares \\\log \max(s_c,
\epsilon) - K^{-1} \sum\_{c'} \log \max(s\_{c'}, \epsilon)\\,
\\\epsilon\\ the machine epsilon and the mean computed as
[`rowMeans()`](https://rdrr.io/r/base/colSums.html) computes it.

## The portable form (format "crimlab forest", version 1)

One JSON object (in R a list) with the fields, in this order: `fmt`, the
text "crimlab forest"; `ver`, 1; `kind`, "rfor" or "rfcls"; `p`, the
number of columns; for "rfcls" also `lev` (the class labels, in the
order of `vote`), `nm` (the column names), `ncat` (the categories of
each column, 0 for a numeric one) and `xlev` (the labels of those
categories, an empty array for a numeric column); then the trees: `off`
(\\B + 1\\ whole numbers, tree \\b\\ at nodes `off[b]` to
`off[b + 1] - 1`), `var` (\\j_k\\), `cut` (\\c_k\\, 0 at a leaf) and,
for "rfor", `lft` and `rgt` (the children, -1 at a leaf) and `val` (the
leaf values); for "rfcls", `cat` (-1 for a numeric split, else the start
of the split's block in `cs`), `cs` (0 or 1), `rgt` (the right child;
the left one is the next node) and `lc` (the class of a leaf, from 0). A
one-value vector may be written as that value. Doubles are written with
the shortest digits that read back the same, in R as on the command
line, and read as the nearest double, without the C library, so the
model reads back exactly on every system. Every index is checked when a
model is read: each child lies after its node and inside its tree, so a
walk ends; a model that fails a check is refused, not walked. A later
version of the form is refused with its number.

## What it does not do

Nothing is refitted: the forest forecasts only from its trees; the
training rows, out-of-bag quantities and importances are not in the
model. The command line fits
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
on numeric columns only, but forecasts from a model with categories that
R wrote (`newx` as an object of columns, text in the columns of
categories).

## References

Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
[doi:10.1023/A:1010933404324](https://doi.org/10.1023/A%3A1010933404324)

## See also

[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md),
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md).

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(200), 100)
y <- x[, 1] + rnorm(100, sd = 0.3)
k <- rfor(x, y, ntree = 20, keep = TRUE)
j <- frmdl(k)
identical(rfprd(j, x[1:3, ])$pred, predict(k, x[1:3, ]))
#> [1] TRUE
```
