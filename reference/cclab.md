# Connected regions of a binary shoeprint image

Segments the white (pattern) pixels of a binary image into contiguous
regions, the "contiguous (arbitrarily shaped) white regions" of the
element detection of Wiesner, Kaplan-Damary, Eltzner and Huckemann
(2020, sec. 17.7.2), with each region's size, position, extent and
convexity. The plot colours the regions and numbers them.

## Usage

``` r
cclab(x, conn = 8)

# S3 method for class 'cclab'
print(x, ...)

# S3 method for class 'cclab'
plot(x, ...)
```

## Arguments

- x:

  A binary image: a logical or 0/1 matrix, or a
  [`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  result.

- conn:

  4 or 8 (default), the adjacency.

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"cclab"`: `lab` (integer matrix, 0 black, region
numbers otherwise), `reg` (a data frame of `id`, `area`, `row`, `col`
(centroid, 1-based), `rmin`, `rmax`, `cmin`, `cmax`, `hull`, `solid`),
`conn`.

## Setting and notation

Pixels \\(r, c)\\, rows from the top, columns from the left. Two white
pixels are adjacent when they share a side (`conn = 4`) or a side or a
corner (`conn = 8`); a region is a maximal set of white pixels joined by
chains of adjacent white pixels. For region \\R\\ of \\\|R\|\\ pixels:
centroid \\(\bar r, \bar c) = \|R\|^{-1} \sum\_{(r, c) \in R} (r, c)\\;
the convex hull \\H\\ of the union of its unit pixel squares, of area
\\A_H\\; solidity \\\|R\|/A_H \in (0, 1\]\\, 1 for a filled rectangle,
small for an irregular or ragged region (the chapter's candidates for
wear are "irregularly shaped" regions).

## Algorithm

Depth-first flood fill from each unlabelled white pixel in column-major
order (so regions are numbered by their first pixel in that order),
\\O(hw)\\; the hull by Andrew's monotone chain over the corners of the
leftmost and rightmost square of each row of the region, which have the
same hull as all the squares.

## Assumptions and limits

Regions are only as good as the binary image: noise makes small regions,
touching elements merge. Element shapes (polygons, ellipses, lines:
BoofCV and the Line Sensor in the chapter) are not fitted here;
[`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md)
compares each region with its hull or moment ellipse.

## References

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section 17.7.2.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

## See also

[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md),
[`rgsl()`](https://rootcoder007.github.io/crimlab/reference/rgsl.md),
[`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md)

## Examples

``` r
b <- matrix(FALSE, 20, 30)
b[3:8, 3:12] <- TRUE
b[12:18, 15:25] <- TRUE
b[14:16, 18:20] <- FALSE
r <- cclab(b)
r$reg
#>   id area  row      col rmin rmax cmin cmax hull     solid
#> 1  1   60  5.5  7.50000    3    8    3   12   60 1.0000000
#> 2  2   68 15.0 20.13235   12   18   15   25   77 0.8831169
plot(r)
```
