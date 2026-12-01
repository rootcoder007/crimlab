# The figures of The Theory of Search

Lists the figures of Frost (1996), “The Theory of Search: A Simplified
Explanation”, with how each is computed from the search theory functions
with the book's parameters, and one line of R that computes a version of
it from the reader's own numbers.

## Usage

``` r
srchfig(fig = NULL, num = NULL)
```

## Arguments

- fig:

  A figure number as text, `"5-7"`, or the chapter as a number with
  `num`; `NULL` (the default) lists every figure.

- num:

  The figure's number within chapter `fig`. Default `NULL`: `fig` is
  then the whole figure number as text.

## Value

A data frame of four character columns, `fig` (as `"3-4"`), `caption`,
`how` (`"model"`, `"schematic"` or `"approximation"`) and `yours` (the
line of R behind the figure, with example inputs to replace; for a
schematic, the computation it pictures): every figure (36 rows, in the
book's order), or the one row asked for. The catalogue is fixed in the
package; nothing is drawn, computed or fetched, and the book's text is
not reproduced beyond the captions.

## Details

The book's 36 figures (3-1 to 3-14, 4-1 to 4-7, 5-1 to 5-9 and 6-1 to
6-6) are listed with how each is drawn: `"model"` figures are computed
from the functions with the book's parameters and reproduce the values
the text states; `"schematic"` figures are diagrams with no data (3-6,
4-3, 4-6, 5-2); `"approximation"` figures are drawn from the model where
the book's plate cannot be recovered exactly: 3-7 (the density implied
by boxing in two circles is drawn as the `"line"` datum, a circular
normal spread along the segment), 3-13 (the book's surface is
illustrative; it is drawn from the cells of figure 3-14), 6-6 (the
book's random efforts are not given) and 5-9. Figure 5-9 (its plate is
blank in the published file) is drawn from the text as two inverse cube
lateral range curves of the same sweep width \\W = 0.8\\: “ideal” is the
curve itself and “poor” is the same curve seen through a normal
cross-track navigation error of standard deviation 0.3, i.e. the
convolution \\\tilde p(x) = \int p(x - t)\\ \phi(t / 0.3) / 0.3 \\ dt\\
computed by the trapezoid rule on 641 points over 8 standard deviations
either side (see
[`ltrlrng()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md)).
Both curves have area \\W\\: poor conditions are represented by
navigation error only, not by a smaller sweep width, so the book's
poor-conditions curve is not reproduced. So the table has 28 `"model"`,
4 `"schematic"` and 4 `"approximation"` rows. Each `yours` line runs as
it is (base graphics: [`image()`](https://rdrr.io/r/graphics/image.html)
of a map's `t(poc)` cells for the chapter 3 maps,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) or
[`matplot()`](https://rdrr.io/r/graphics/matplot.html) of the curves, a
dashed rectangle of width \\W\\ and height 1 for the equivalent definite
range sensor, two tracks drawn as the curve shifted by half the spacing
either way).

Notation, algorithm and assumptions: the figures are indexed \\c-k\\
(chapter \\c\\, figure \\k\\); the result is a fixed table, so nothing
is computed or assumed beyond what each `yours` line computes with the
functions it names (their pages give the formulas and assumptions).
Frost (1996) has no DOI.

## References

Frost, J. R. (1996). The Theory of Search: A Simplified Explanation.
Soza and Company and U.S. Coast Guard Office of Search and Rescue.
Chapters 3-6.

## Examples

``` r
head(srchfig())
#>   fig                                                              caption
#> 1 3-1     Probability density distribution for a point datum with top view
#> 2 3-2 Circle of radius one standard deviation and its circumscribed square
#> 3 3-3                      Circle of radius E and its circumscribed square
#> 4 3-4                                    Probability map for a point datum
#> 5 3-5                  Circle of radius 1.1 E and its circumscribed square
#> 6 3-6                       Line datum: circles at the end points boxed in
#>         how
#> 1     model
#> 2     model
#> 3     model
#> 4     model
#> 5     model
#> 6 schematic
#>                                                                                                                                           yours
#> 1                       with(datumpmap(seq(-4, 4, by = 0.25), seq(-4, 4, by = 0.25), center = c(0, 0), sigma = 1.5), image(xedg, yedg, t(poc)))
#> 2                                                                                   sum(datumpmap(c(-1.5, 1.5), c(-1.5, 1.5), sigma = 1.5)$poc)
#> 3                                                               sum(datumpmap(c(-1, 1) * 1.177 * 1.5, c(-1, 1) * 1.177 * 1.5, sigma = 1.5)$poc)
#> 4                                       with(datumpmap(c(-3, -1, 1, 3) * 1.77, c(-3, -1, 1, 3) * 1.77, sigma = 1.5), image(xedg, yedg, t(poc)))
#> 5                                                               sum(datumpmap(c(-1, 1) * 1.295 * 1.5, c(-1, 1) * 1.295 * 1.5, sigma = 1.5)$poc)
#> 6 with(datumpmap(seq(-4, 4, by = 0.25), seq(-4, 4, by = 0.25), "line", center = c(0, -2), end = c(0, 2), sigma = 1), image(xedg, yedg, t(poc)))
srchfig("3-4")
#>   fig                           caption   how
#> 1 3-4 Probability map for a point datum model
#>                                                                                                     yours
#> 1 with(datumpmap(c(-3, -1, 1, 3) * 1.77, c(-3, -1, 1, 3) * 1.77, sigma = 1.5), image(xedg, yedg, t(poc)))
srchfig(5, 8)
#>   fig      caption   how
#> 1 5-8 Inverse cube model
#>                                                                                                                          yours
#> 1 C <- seq(0, 3, by = 0.1); matplot(C, cbind(srchpod(C, "invcube"), srchpod(C, "definite"), srchpod(C, "random")), type = "l")
try(srchfig("9-9"))
#> Error : srchfig: `fig` must be one of the book's figures, 3-1, 3-2, 3-3, 3-4, 3-5, 3-6, 3-7, 3-8, 3-9, 3-10, 3-11, 3-12, 3-13, 3-14, 4-1, 4-2, 4-3, 4-4, 4-5, 4-6, 4-7, 5-1, 5-2, 5-3, 5-4, 5-5, 5-6, 5-7, 5-8, 5-9, 6-1, 6-2, 6-3, 6-4, 6-5, 6-6; got "9-9".
```
