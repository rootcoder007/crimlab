# Candidates for accidentals and wear on a shoeprint

Proposes candidate randomly acquired characteristics (accidentals) and
wear on a binary shoeprint image in the way of the early
ElementAccidentalSensor of Wiesner, Kaplan-Damary, Eltzner and Huckemann
(2020, sec. 17.7.3): pixels where a region and the element fitted to it
disagree (holes and notches in an element, parts sticking out of it) are
accidental candidates; irregularly shaped regions are wear candidates.
All are proposals for an examiner to confirm or reject, as the chapter
insists. The plot overlays the candidates on the image.

## Usage

``` r
shacc(
  x,
  shape = c("hull", "ellipse"),
  minpx = 4,
  swear = 0.8,
  minwear = 50,
  conn = 8
)

# S3 method for class 'shacc'
print(x, ...)

# S3 method for class 'shacc'
plot(x, ...)
```

## Arguments

- x:

  A
  [`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
  result, or a binary image (labelled with `conn`). For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a `shacc`
  result.

- shape:

  `"hull"` or `"ellipse"`, the element fitted to a region (default
  `"hull"`).

- minpx:

  Least pixels of a candidate (default 4).

- swear:

  Solidity below which a region is a wear candidate (default 0.8).

- minwear:

  Least area (pixels) of a wear candidate (default 50).

- conn:

  Adjacency used to label a binary image (default 8).

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"shacc"`: `acc` (data frame `id`, `region`, `type`
(`"missing"`, `"excess"`), `area`, `row`, `col` (1-based), `orient`,
`elong`), `wear` (the
[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
rows of the wear candidates), `cand` (integer image of candidate ids),
`lab`, `shape`.

## Setting and notation

Regions \\R_1, \dots, R_K\\
([`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)).
The element \\E_l\\ of region \\R_l\\ is (`shape = "hull"`) the convex
hull of its unit pixel squares, or (`"ellipse"`) the ellipse \$\$E_l =
\\p : (p - m_l)^\top S_l^{-1} (p - m_l) \le 4\\,\$\$ \\m_l\\ the
centroid and \\S_l\\ the second moments of the pixel squares (covariance
of the centres plus \\I/12\\): the ellipse of uniform density with the
region's moments. Pixel centres \\p\\ are tested. Missing pixels \\\\p
\in E_l : p \text{ black}\\\\ and excess pixels \\R_l \setminus E_l\\;
each 8-connected group of either kind with at least `minpx` pixels is a
candidate, described by its region, type, area, centroid, orientation
\$\$\theta = \tfrac{1}{2} \operatorname{atan2}(2 s\_{xy}, s\_{xx} -
s\_{yy})\$\$ (degrees, counter-clockwise from the rows, \\x\\ to the
right and \\y\\ upwards) and elongation \\\sqrt{\lambda_1/\lambda_2}\\
of its second moments (pixel squares). Location, type and orientation
are the features of accidentals the chapter's references record (Stone
2006; Yekutieli et al. 2016). Wear candidates: regions of solidity (area
over hull area,
[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md))
below `swear` and area at least `minwear`.

## Algorithm

Per region, the box of its extent (and of the ellipse) is scanned once
and its candidate groups found by flood fill: \\O(\sum_l
\|\mathrm{box}\_l\| \cdot \|H_l\|)\\. A black pixel inside the elements
of two regions goes to the first.

## Assumptions and limits

This is the coarse first step the chapter describes, which "tends to
produce too many tentative accidentals": designed holes, textures and
noise are proposed with real damage, and with `"hull"` every concave
element (an L, a chevron) yields missing candidates by design. The
chapter's element fitting (BoofCV polygon and ellipse fits, the Line
Sensor, a library of shape templates) is not reproduced; the hull and
moment ellipse are stated simplifications. Nothing here estimates how
rare an accidental is or how strongly a match supports a common source:
the chapter reports that no validated model or population data exist for
that, and that independence assumptions between accidentals and their
features are not justified (Kaplan Damary et al. 2018).

## References

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Sections
17.5-17.7.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

Kaplan Damary, N., Mandel, M., Wiesner, S., Yekutieli, Y., Shor, Y. and
Spiegelman, C. (2018). Dependence among randomly acquired
characteristics on shoeprints and their features. *Forensic Science
International*, 283, 173-179.
[doi:10.1016/j.forsciint.2017.11.038](https://doi.org/10.1016/j.forsciint.2017.11.038)

Stone, R. S. (2006). Footwear examinations: mathematical probabilities
of theoretical individual characteristics. *Journal of Forensic
Identification*, 56(4), 577-599.

## See also

[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md),
[`rgsl()`](https://rootcoder007.github.io/crimlab/reference/rgsl.md),
[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md),
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)

## Examples

``` r
# a synthetic tread: two bars, one with a nick and a hole
b <- matrix(FALSE, 30, 40)
b[5:12, 5:35] <- TRUE
b[18:25, 5:35] <- TRUE
b[8:9, 15:16] <- FALSE
b[18:19, 28:30] <- FALSE
a <- shacc(b)
a
#> 2 accidental candidates (2 missing, 0 excess; element = hull), 0 wear candidates
#> Candidates only: each must be confirmed or rejected by an examiner.
#>   id region    type area  row  col orient elong
#> 1  1      1 missing    4  8.5 15.5      0   1.0
#> 2  2      2 missing    6 18.5 29.0      0   1.5
plot(a)
```
