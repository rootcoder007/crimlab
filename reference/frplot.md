# Plots of glass, entomology, decision and Bayesian-network results

Plot methods for the results of
[`glsmch()`](https://rootcoder007.github.io/crimlab/reference/glsmch.md),
[`adhpmi()`](https://rootcoder007.github.io/crimlab/reference/adhpmi.md),
[`lrdec()`](https://rootcoder007.github.io/crimlab/reference/lrdec.md)
and
[`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md),
drawing the figure types of the Handbook of Forensic Statistics with the
package's plotting layer. Their print methods print the result without
its class, as a plain list, and return it invisibly.

## Usage

``` r
# S3 method for class 'glsmch'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'adhpmi'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'lrdec'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'bnet'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'glsmch'
print(x, ...)

# S3 method for class 'adhpmi'
print(x, ...)

# S3 method for class 'lrdec'
print(x, ...)

# S3 method for class 'bnet'
print(x, ...)
```

## Arguments

- x:

  The result.

- ...:

  Further graphical arguments (print: passed to
  [`print()`](https://rdrr.io/r/base/print.html)).

- main, col, pal:

  The title, colours and palette, as for the package's other plots.

## Value

The plot methods return the drawn data invisibly: a data frame.

## Details

- `plot.glsmch`:

  The simulated match rate against the relative change of the means
  \\\delta\\, with a band of \\\pm 2\\ simulation standard errors
  (`rate`, `se` of `glsmch(sim = )`): the type of Figures 18.6-18.10
  (Pan et al. 2020). The rate at \\\delta = 0\\ is the true match rate,
  elsewhere the false match rate.

- `plot.adhpmi`:

  For `method = "adh"`, the accumulated degree hours against the hours
  before collection, with the hours at which each required sum `req` is
  reached as dotted lines (the thermal-summation reading of Figure
  19.1); for `"curve"`, the criterion \\Q\\ against the candidate
  hatching time, the estimate as a dotted line (the right panel of
  Figure 19.2; Pigoli et al. 2020).

- `plot.lrdec`:

  The expected utilities of identification, inconclusive and exclusion
  as straight lines in the posterior probability of the first
  proposition, \\\bar u_1(p) = p\\, \\\bar u_2(p) = 1 - \alpha\\, \\\bar
  u_3(p) = 1 - \alpha^\* p\\, with the posteriors of the result marked
  by dotted lines: Figures 5.1-5.2 (Taroni et al. 2020). \\\alpha\\ and
  \\\alpha^\*\\ are recovered from the result (`eu2` and `eu3` at a
  posterior above 0).

- `plot.bnet`:

  The marginal of every node as horizontal bars, one bar per node and
  state ("node: state"), the probabilities given the evidence; the
  numbers of the node boxes of Figures 8.3-8.8 (Dawid and Mortera 2020).
  The graph of the network is not drawn.

## References

Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.) (2020).
*Handbook of Forensic Statistics*. Chapman and Hall/CRC, Boca Raton.
ISBN 978-1-138-29540-7. Chapters 5 (Taroni, Bozza and Biedermann), 8
(Dawid and Mortera), 18 (Pan, Chen and Kafadar) and 19 (Pigoli, Hall and
Aston).
[doi:10.1201/9780367527709](https://doi.org/10.1201/9780367527709)

## See also

[`glsmch()`](https://rootcoder007.github.io/crimlab/reference/glsmch.md),
[`adhpmi()`](https://rootcoder007.github.io/crimlab/reference/adhpmi.md),
[`lrdec()`](https://rootcoder007.github.io/crimlab/reference/lrdec.md),
[`bnet()`](https://rootcoder007.github.io/crimlab/reference/bnet.md).

## Examples

``` r
op <- par(no.readonly = TRUE)
plot(lrdec(c(10, 1000, 1e5), prior = 0.01))

plot(adhpmi(rep(c(12, 18), 60), ldt = 6, req = c(500, 900)))

st <- c("white", "blue")
wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2),
             list(witness = st, cab = st))
cpt <- list(cab = c(white = 0.62, blue = 0.38), witness = wit)
plot(bnet(cpt, ev = c(witness = "blue")))

par(op)
```
