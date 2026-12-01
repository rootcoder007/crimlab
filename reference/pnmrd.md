# Read a PGM or PPM image

Reads a portable greymap or pixmap (PGM, PPM; ASCII or binary, 8 or 16
bits) into a grey-level matrix in \\\[0, 1\]\\, the input of the
shoeprint preprocessing of Wiesner, Kaplan-Damary, Eltzner and Huckemann
(2020, sec. 17.7.1), which starts by converting the image to grey scale.
The file is read on this machine only; nothing is sent anywhere. PNG
files are read by
[`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md);
JPEG and TIFF are not decoded (crimlab takes no dependency): convert
them to PNG or PGM with any image tool, or pass a numeric matrix to
[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
directly.

## Usage

``` r
pnmrd(file)

# S3 method for class 'pnmrd'
print(x, ...)

# S3 method for class 'pnmrd'
plot(x, ...)
```

## Arguments

- file:

  Path of the image file on this machine.

- x:

  A `"pnmrd"` object.

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"pnmrd"`: `img` (the \\h \times w\\ grey matrix),
`maxval`, `chan` (1 grey, 3 colour).

## Setting and notation

A file of width \\w\\, height \\h\\ and maximum value \\M\\ (`maxval`)
holds codes \\v\\ (grey) or \\(R, G, B)\\ (colour) for each pixel, row
by row from the top. The grey value is \$\$I = v/M \quad \text{or} \quad
I = (0.299 R + 0.587 G + 0.114 B)/M,\$\$ the luma weights of ITU-R
Recommendation BT.601. Row \\i\\ of the result is image row \\i\\ from
the top, column \\j\\ image column \\j\\ from the left.

## Algorithm

The header (magic number, width, height, maxval, with comments) is
parsed; binary data start after the single white-space byte that follows
maxval, two bytes big-endian per value when \\M \> 255\\. Cost
\\O(wh)\\. Gamma is not undone: the values are the stored codes scaled.

## Assumptions and limits

The scale of the image (pixels per millimetre) is not in the file; keep
it with the image when distances matter. Refused, in words: other
formats, PBM bitmaps and PAM files, a bad header, a truncated file, a
value above maxval. Real shoeprint images are case material: keep them
on the examiner's machine.

## References

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section 17.7.1.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

## See also

[`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md),
[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md),
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)

## Examples

``` r
f <- tempfile(fileext = ".pgm")
m <- outer(1:20, 1:30, function(i, j) 255 * ((i + j) %% 7 < 3))
writeBin(c(charToRaw("P5\n30 20\n255\n"), as.raw(t(m))), f)
p <- pnmrd(f)
p
#> Image 30 x 20 pixels (width x height), grey, maxval 255
plot(p)

unlink(f)
```
