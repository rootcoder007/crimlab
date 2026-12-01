# Verify recoded counts against the counts a release published

Counts each label of `x` and compares the counts with those the source
published (a table's margins, an annual report). When they differ and
some permutation of the labels would make them agree (up to seven labels
are searched), the labels are attached to the wrong groups, and the
message says which.

## Usage

``` r
vrfmrg(x, pub, tol = 0, strict = TRUE)
```

## Arguments

- x:

  The recoded labels.

- pub:

  The published counts, a named numeric vector (label = count).

- tol:

  The largest difference counted as agreement, one number from 0.
  Default `0`.

- strict:

  `TRUE` (default) stops at a failure; `FALSE` returns it.

## Value

A list of class `vrfmrg` (invisibly when the counts agree): `counts`,
`published`, `ok`, `permutation` (the labels that would fit, or `NULL`)
and `message`.

## Details

A label of `x` that the published counts do not have is a failure. With
`strict` (the default) a failure is an error; otherwise the check is
returned with `ok` `FALSE` and its `message`.

With \\n_l\\ the count of label \\l\\ in `x` and \\P_l\\ its published
count, the counts agree when \\\|n_l - P_l\| \le\\ `tol` for every
label. A permutation \\\pi\\ of the labels is reported when \\\|n_l -
P\_{\pi(l)}\| \le\\ `tol` for every \\l\\ (label \\l\\ of `x` would read
\\\pi(l)\\): the first one found, so where several labels have equal
counts other permutations fit as well. A fitting permutation is a strong
hint of swapped labels, not a proof: counts can match by chance.

Errors: `x` not a vector; `tol` not one number from 0; `pub` not a named
numeric vector without missing values; with `strict`, a label of `x` not
in `pub`, or counts that differ.

## Setting and notation

Labels \\l\\ of `pub` (in its order), \\n_l = \\\\i : x_i = l\\\\
(missing values not counted), \\P_l\\ the published counts, \\\tau\\ =
`tol`; a permutation \\\pi\\ of the \\L\\ labels.

## Algorithm

\(1\) Count each published label in `x`; a label of `x` outside `pub`
fails at once. (2) Agreement when \\\max_l \|n_l - P_l\| \le \tau\\. (3)
Otherwise, when \\L \le 7\\, all \\L!\\ permutations are listed
recursively (the first label fixed first) and the first under which the
counts agree is returned; with more labels no search is made. \\O(L!\\
L)\\ at most 5040 permutations.

## Assumptions

The published counts are of the same population, period and unit as `x`
(persons against incidents, or a different reference date, make every
comparison fail or match by accident), and `tol` covers the publisher's
rounding.

## See also

[`vrfrcd()`](https://rootcoder007.github.io/crimlab/reference/vrfrcd.md),
[`xfrvrf()`](https://rootcoder007.github.io/crimlab/reference/xfrvrf.md).

## Examples

``` r
x <- rep(c("White", "Black", "Indigenous"), c(50, 30, 20))
vrfmrg(x, c(White = 50, Black = 30, Indigenous = 20))
vrfmrg(x, c(White = 30, Black = 50, Indigenous = 20), strict = FALSE)
#> vrfmrg: the counts differ 
#>       label observed published difference
#>       White       50        30         20
#>       Black       30        50        -20
#>  Indigenous       20        20          0
#> vrfmrg: recoded counts do not match the published counts. White:
#> observed 50, published 30; Black: observed 30, published 50;
#> Indigenous: observed 20, published 20. The observed counts match the
#> published ones if the labels are permuted (White -> Black, Black ->
#> White): the labels are attached to the wrong groups.
```
