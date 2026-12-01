# Plots of the queue simulations

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md) and
[`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md),
drawn with the package's own plotting layer (the command line and Python
draw the same through `plotsvg`).

- qdes:

  The estimated delay probability \\P(N(t_j) \ge s(t_j))\\ over the
  cycle with its pointwise band (the t intervals of
  [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
  at each record point, not a simultaneous band), the target `tgt` as a
  dashed line, and, when service and patience are exponential, the exact
  curve of the Markov chain overlaid.

- qdesv:

  The mean wait (or with `what = "pd"` the delay probability) over the
  cycle against the squared coefficient of variation of service, with
  its band, and the exact Pollaczek-Khinchine line where it applies: at
  the same mean, more variable calls make longer waits.

## Usage

``` r
# S3 method for class 'qdes'
plot(x, tgt = NULL, ..., main = NULL, pal = NULL)

# S3 method for class 'qdesv'
plot(x, what = c("wq", "pd"), ..., main = NULL, pal = NULL)
```

## Arguments

- x:

  A result of
  [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
  or
  [`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md).

- tgt:

  `NULL` or the target delay probability drawn as a line.

- ...:

  Passed to the plotting layer.

- main:

  `NULL` or the title.

- pal:

  `NULL` or a palette name.

- what:

  `"wq"` (mean wait, the default) or `"pd"` (delay probability).

## Value

The plotted data, invisibly.

## See also

[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md),
[`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md).

## Examples

``` r
q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
          nrep = 5, nrec = 96, rel = "pre")
plot(q, tgt = 0.2)
```
