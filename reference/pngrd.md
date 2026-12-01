# Read a PNG image

Reads a PNG file into a grey-level matrix in \\\[0, 1\]\\, with a
decoder written in the package's core (no image library): the input of
the shoeprint functions
([`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md),
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md),
[`phcorr()`](https://rootcoder007.github.io/crimlab/reference/phcorr.md),
[`fmreg()`](https://rootcoder007.github.io/crimlab/reference/fmreg.md)),
which also take a PNG or PGM/PPM file path directly. The file is read on
this machine only; nothing is sent anywhere.

## Usage

``` r
pngrd(file)

# S3 method for class 'pngrd'
print(x, ...)

# S3 method for class 'pngrd'
plot(x, ...)
```

## Arguments

- file:

  Path of the PNG file on this machine.

- x:

  A `"pngrd"` object.

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"pngrd"`: `img` (the \\h \times w\\ grey matrix),
`bits`, `ctype` (the PNG colour type: 0 grey, 2 RGB, 3 palette, 4
grey+alpha, 6 RGBA).

## Setting and notation

A PNG of width \\w\\, height \\h\\ and bit depth \\b\\ holds samples \\v
\in \\0, \dots, 2^b - 1\\\\. Grey images give \\I = v/(2^b - 1)\\;
colour and palette images the BT.601 luma \$\$I = \frac{0.299 R + 0.587
G + 0.114 B}{2^b - 1}\$\$ (palette entries are 8-bit). The alpha channel
of grey+alpha and RGBA images is ignored: transparent pixels keep their
stored colour, which may not be what a viewer shows. Row 1 of the result
is the top row.

## Algorithm

Chunks are read in order with their CRC-32 checked; IHDR (first), PLTE,
the IDAT data concatenated, IEND; unknown ancillary chunks are skipped,
unknown critical chunks refused. The zlib stream is inflated by the
package's own DEFLATE decoder (RFC 1950-1951: stored, fixed and dynamic
Huffman blocks, canonical codes decoded bit by bit) to exactly the size
the header implies, its Adler-32 checked; each scanline's filter (none,
sub, up, average, Paeth) is undone. Cost \\O(wh)\\ plus the compressed
size.

## Assumptions and limits

Supported: colour types grey (1, 2, 4, 8, 16 bits), RGB (8, 16), palette
(1, 2, 4, 8), grey+alpha and RGBA (8, 16), not interlaced. Refused, each
in words: Adam7-interlaced files (save without interlacing), more than
\\2^{25}\\ pixels (about 33.5 million: the limit keeps memory below
about 300 MB for the result), any damaged chunk, CRC, Huffman code,
stream length, Adler-32, filter type or palette index. Gamma, colour
profiles and the tRNS chunk are not applied. The decoder is meant for
untrusted files: every length is checked before it is used.

## References

Boutell, T. et al. (1997). *PNG (Portable Network Graphics)
Specification, Version 1.0*. RFC 2083.
[doi:10.17487/RFC2083](https://doi.org/10.17487/RFC2083)

Deutsch, P. (1996). *DEFLATE Compressed Data Format Specification
version 1.3*. RFC 1951.
[doi:10.17487/RFC1951](https://doi.org/10.17487/RFC1951)

## See also

[`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md),
[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)

## Examples

``` r
if (capabilities("png")) {
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 40, height = 30)
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::image(matrix(1:12, 3), col = grDevices::gray.colors(12))
  grDevices::dev.off()
  p <- pngrd(f)
  print(p)
  plot(p)
  unlink(f)
}
#> PNG image 40 x 30 pixels (width x height), 8-bit palette to grey
```
