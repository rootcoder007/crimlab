# Verify a categorical variable that crossed from one program to another

Checks a categorical column after it was exported by one program and
imported by another: the value labels that arrived must agree with the
source's code book, and the decoded values must reproduce the counts the
source reported. When the column carries a `labels` attribute it is
decoded by it
([`declbld()`](https://rootcoder007.github.io/crimlab/reference/declbld.md));
otherwise by `codebook`; otherwise the values are taken as labels.

## Usage

``` r
xfrvrf(imported, soucnts, codebook = NULL, tol = 0, strict = TRUE)
```

## Arguments

- imported:

  The column as imported.

- soucnts:

  The counts the source program reported, a named numeric vector (label
  = count).

- codebook:

  `NULL` (no code book: the `labels` attribute, or the values as
  labels), or the source's code book, a named vector code = label.

- tol, strict:

  As in
  [`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md).
  Defaults `tol = 0`, `strict = TRUE`.

## Value

A list of class `xfrvrf`: `ok` (logical: the code book check did not
fail and the counts agree), `decoded` (a factor; levels as
[`declbld()`](https://rootcoder007.github.io/crimlab/reference/declbld.md)
gives them, or, when the values are taken as labels, the names of
`soucnts` then the other values in order of appearance), `marginals`
(the
[`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md)
list: `counts` and `published` named numeric, `ok`, `permutation`,
`message`), `codebook` (logical: `TRUE` when every code has the same
label in the `labels` attribute and in `codebook`, `FALSE` otherwise,
`NA` when either is absent) and `reasons` (character, the failures;
`NULL` when there are none).

## Details

Errors: `imported` not a vector; `codebook` not a named vector; and the
errors of
[`declbld()`](https://rootcoder007.github.io/crimlab/reference/declbld.md)
and
[`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md);
with `strict`, value labels that disagree with `codebook`.

## See also

[`declbld()`](https://rootcoder007.github.io/crimlab/reference/declbld.md),
[`vrfmrg()`](https://rootcoder007.github.io/crimlab/reference/vrfmrg.md).

## Examples

``` r
imp <- structure(c(1, 2, 2, 1, 1), labels = c(No = 1, Yes = 2))
xfrvrf(imp, c(No = 3, Yes = 2), codebook = c("1" = "No", "2" = "Yes"))
#> xfrvrf: as the source reported 
#> code book: agrees 
#> vrfmrg: the counts match 
#>  label observed published difference
#>     No        3         3          0
#>    Yes        2         2          0
xfrvrf(c("No", "Yes", "Yes"), c(No = 1, Yes = 2))
#> xfrvrf: as the source reported 
#> code book: nothing to compare 
#> vrfmrg: the counts match 
#>  label observed published difference
#>     No        1         1          0
#>    Yes        2         2          0
```
