# Draw an SVG plot as a PNG image

Draws an SVG document of the kind `plotsvg()` writes (the plots of the
command line, Python and the other bindings) as a PNG image, with the
package's own rasteriser, stroke font and PNG writer: no graphics
device, font or image library is used. It is the picture
`crimlab plotpng` gives for the same plot. In R the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods draw on
any graphics device, so a PNG of them is had with
[`grDevices::png()`](https://rdrr.io/r/grDevices/png.html); `svgpng()`
is for an SVG made elsewhere (for example by `crimlab plotsvg`) that is
wanted as PNG.

## Usage

``` r
svgpng(svg, file = NULL, scale = 2, dpi = NULL)
```

## Arguments

- svg:

  An SVG document: one string holding it, or the path of an `.svg` file.

- file:

  `NULL` (the default: the image is returned) or the path of the PNG
  file to write.

- scale:

  Image pixels per SVG pixel: one number from 0.25 to 16 (2 by default,
  so that text and thin lines are sharp).

- dpi:

  `NULL` (\\96 s\\) or the dots per inch the image states: one number
  from 1 to 100000.

## Value

Without `file`, the PNG file as a raw vector with the attribute `size`,
its width and height in pixels; with `file`, the path, invisibly, after
the file is written.

## Setting and notation

The document has width \\W\\ and height \\H\\ in SVG pixels (its `width`
and `height`, else its `viewBox`). The image has \\w =
\mathrm{round}(sW)\\ by \\h = \mathrm{round}(sH)\\ pixels for the scale
\\s\\; its pHYs chunk states \\d\\ dots per inch (\\d = 96 s\\ by
default, so that the image prints at the nominal size of the SVG, an SVG
pixel being 1/96 inch), stored as \\\mathrm{round}(d / 0.0254)\\ pixels
per metre. Pixel \\(i, j)\\ is the unit square \\\[i, i + 1) \times \[j,
j + 1)\\ of the device, rows counted from the top.

## Coverage and compositing

A filled shape \\P\\ covers pixel \\(i, j)\\ with \$\$c\_{ij} =
\frac{1}{16} \sum\_{k=0}^{15} \left\| \\x \in \[i, i + 1) : (x, j + (k +
1/2)/16) \in P\\ \right\|,\$\$ the area of \\P\\ in the pixel, measured
exactly along 16 horizontal lines. A point is in \\P\\ when its winding
number is not 0 (`fill-rule` nonzero, the default) or is odd (evenodd).
Vertices are first rounded to 1/256 pixel and the sums are integers, so
the image is the same on every platform. With the paint's opacity \\o\\,
the source alpha \\a_s = o\\c\_{ij}\\ is put over the pixel (the "over"
operator of Porter and Duff, straight alpha): \$\$a = a_s + a_d (1 -
a_s), \qquad C = \frac{C_s a_s + C_d a_d (1 - a_s)}{a},\$\$ for each
colour channel \\C\\, in 8 bits, rounded. A stroke of width \\\omega\\
is the fill (non-zero rule) of its outline: a rectangle of width
\\\omega\\ about each segment, a piece at each join (a disc of radius
\\\omega/2\\ for round joins; the miter wedge while the miter length is
at most `stroke-miterlimit` times \\\omega\\, else the bevel) and at
each end (butt, round or square caps), after a dash pattern has cut the
line. Text is drawn in a stroke font of the package's own: centre lines
of ASCII 32 to 126, Latin-1 (U+00A0 to U+00FF), Latin Extended-A (U+0100
to U+017F), the Greek alphabet (U+0391 to U+03C9), spaces, dashes,
typographic quotes, bullet, ellipsis, per mille, euro, arrows,
superscript and subscript digits and the common mathematical signs,
stroked with round ends at width \\0.08\\f\\ for the font size \\f\\
(\\0.13\\f\\ bold, each glyph then \\0.05\\f\\ wider), cap height \\10 f
/ 14\\. An accented letter is its base letter with a mark, at the base's
width ("e" with an acute accent sets as wide as "e"); any other
character, and each ill-formed UTF-8 sequence (Unicode's maximal
subparts: overlong forms, surrogates, values over U+10FFFF, truncated
tails), is an open box.

## Algorithm

The document is read as XML (comments, processing instructions and
entities handled) and drawn element by element in document order: the
fill, then the stroke. The PNG has 8-bit RGB pixels when every pixel is
opaque, RGBA otherwise; each row takes the filter (None, Sub, Up, Paeth)
of least \\\sum \|b\|\\ over its filtered bytes read as signed; the zlib
stream is one DEFLATE block of fixed Huffman codes with greedy LZ77
matches (3 to 258 bytes, up to 32768 back, hash chains searched 64
deep), closed by its Adler-32; every chunk has its CRC-32. Cost
\\O(16\\h\\e)\\ for a shape of \\e\\ edges over \\h\\ rows, plus
\\O(64\\wh)\\ to compress.

## What is read, and what is not

Elements `svg`, `g`, `a`, `clipPath` (of `rect`s: their bounding box),
`rect`, `circle`, `ellipse`, `line`, `polyline`, `polygon`, `path`
(commands M, L, H, V, Z and their relative forms) and `text` (with
`tspan` content), with the attributes `fill`, `stroke`, `fill-opacity`,
`stroke-opacity`, `opacity`, `fill-rule`, `stroke-width`,
`stroke-dasharray`, `stroke-dashoffset`, `stroke-linecap`,
`stroke-linejoin`, `stroke-miterlimit`, `font-size`, `font-weight`,
`text-anchor`, `transform`, `clip-path`, also inside `style`; colours
`#rgb`, `#rrggbb`, `none`, `black`, `white`, `grey`; `<style>` sheets of
rules whose selectors are `*`, an element name or `.class` (and lists of
them), applied to the elements after the sheet by CSS specificity
(attributes, `*`, names, classes, then `style`). Not read: curves (C, Q,
S, T, A: the path ends there), gradients, patterns, masks, filters,
images, other CSS selectors and @-rules (a dark-scheme `@media` block:
the light scheme is drawn), fonts (every font family is the stroke
font), group opacity as a layer (it multiplies the opacity of each
element), kerning. The result is therefore close to, not identical with,
what a browser draws with its fonts: lines, areas, points and colours
match; text has the same place, anchor, size and rotation in another
typeface. An unreadable attribute is left at its default, as SVG asks.

## References

Porter, T. and Duff, T. (1984). Compositing digital images. *Computer
Graphics* 18(3), 253-259.
[doi:10.1145/964965.808606](https://doi.org/10.1145/964965.808606)

Deutsch, P. and Gailly, J.-L. (1996). *ZLIB Compressed Data Format
Specification version 3.3*. RFC 1950.
[doi:10.17487/RFC1950](https://doi.org/10.17487/RFC1950)

Deutsch, P. (1996). *DEFLATE Compressed Data Format Specification
version 1.3*. RFC 1951.
[doi:10.17487/RFC1951](https://doi.org/10.17487/RFC1951)

Boutell, T. et al. (1997). *PNG (Portable Network Graphics)
Specification, Version 1.0*. RFC 2083.
[doi:10.17487/RFC2083](https://doi.org/10.17487/RFC2083)

## See also

[`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md)
reads the image back;
[`grDevices::png()`](https://rdrr.io/r/grDevices/png.html) for the plots
R draws.

## Examples

``` r
s <- paste0(
  '<svg xmlns="http://www.w3.org/2000/svg" width="120" height="60">',
  '<rect width="100%" height="100%" fill="#FFFFFF"/>',
  '<path d="M10 50L60 10L110 50" fill="none" stroke="#2f72b8"',
  ' stroke-width="3"/>',
  '<text x="60" y="56" text-anchor="middle" font-size="10">Rate</text>',
  "</svg>")
b <- svgpng(s)
attr(b, "size")
#> [1] 240 120
f <- tempfile(fileext = ".png")
svgpng(s, f, scale = 1)
print(pngrd(f))
#> PNG image 120 x 60 pixels (width x height), 8-bit RGB to grey
unlink(f)
```
