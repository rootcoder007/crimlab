# Recode another agency's quality flags to the package's

The comparisons of this family read Statistics Canada's quality flags:
`E` (use with caution), and `F`, `x`, `..`, `...` (no value: too
unreliable, suppressed, not available, not applicable). Other agencies
flag otherwise: the Australian Bureau of Statistics `np` (not published)
and `*` or `**` (relative standard error over 25% or 50%), Stats NZ `S`
(suppressed), the US Census Bureau `(X)`. This maps them to the
package's vocabulary, so suppressed cells are never compared and
uncertain ones are marked.

## Usage

``` r
qltyrcd(x, suppr = c("F", "x", "..", "..."), caution = "E")
```

## Arguments

- x:

  The flags, one per row.

- suppr:

  Flags meaning the value must not be used (it becomes `"x"`); default
  `c("F", "x", "..", "...")`, Statistics Canada's.

- caution:

  Flags meaning the value may be used with caution (it becomes `"E"`);
  default `"E"`.

## Value

A character vector the length of `x` of `"ok"`, `"E"` and `"x"`; empty
and missing flags are `"ok"`. `x` must be character (or a factor); a
flag in neither `suppr` nor `caution` (other than `"ok"`) becomes `"ok"`
and is named in a warning.

## Details

The rule, for each flag: spaces around it are removed; then a flag in
`suppr` gives `"x"`, one in `caution` gives `"E"` (`suppr` wins when a
flag is in both), and an empty or missing flag, or `"ok"`, gives `"ok"`.
Flags are compared as written: `"e"` is not `"E"`. So
`qltyrcd(c(" E ", "F", "e"))` is `c("E", "x", "ok")` with a warning
naming `"e"`.

## See also

[`limfrom`](https://rootcoder007.github.io/crimlab/reference/limfrom.md),
[`indgap`](https://rootcoder007.github.io/crimlab/reference/indgap.md).

## Examples

``` r
# flags as an Australian table might give them
qltyrcd(c("", "np", "*", "**", NA), suppr = c("np", "**"), caution = "*")
#> [1] "ok" "x"  "E"  "x"  "ok"
```
