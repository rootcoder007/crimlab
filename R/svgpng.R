# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Draw an SVG plot as a PNG image
#'
#' Draws an SVG document of the kind `plotsvg()` writes (the plots of the
#' command line, Python and the other bindings) as a PNG image, with the
#' package's own rasteriser, stroke font and PNG writer: no graphics
#' device, font or image library is used. It is the picture
#' `crimlab plotpng` gives for the same plot. In R the `plot()` methods
#' draw on any graphics device, so a PNG of them is had with
#' [grDevices::png()]; `svgpng()` is for an SVG made elsewhere (for
#' example by `crimlab plotsvg`) that is wanted as PNG.
#'
#' @section Setting and notation:
#' The document has width \eqn{W}{W} and height \eqn{H}{H} in SVG pixels
#' (its `width` and `height`, else its `viewBox`). The image has
#' \eqn{w = \mathrm{round}(sW)}{w = round(s W)} by
#' \eqn{h = \mathrm{round}(sH)}{h = round(s H)} pixels for the scale
#' \eqn{s}{s}; its pHYs chunk states \eqn{d}{d} dots per inch
#' (\eqn{d = 96 s}{d = 96 s} by default, so that the image prints at the
#' nominal size of the SVG, an SVG pixel being 1/96 inch), stored as
#' \eqn{\mathrm{round}(d / 0.0254)}{round(d / 0.0254)} pixels per metre.
#' Pixel \eqn{(i, j)}{(i, j)} is the unit square
#' \eqn{[i, i + 1) \times [j, j + 1)}{[i, i + 1) x [j, j + 1)} of the
#' device, rows counted from the top.
#'
#' @section Coverage and compositing:
#' A filled shape \eqn{P}{P} covers pixel \eqn{(i, j)}{(i, j)} with
#' \deqn{c_{ij} = \frac{1}{16} \sum_{k=0}^{15}
#'   \left| \{x \in [i, i + 1) : (x, j + (k + 1/2)/16) \in P\} \right|,}{
#'   c_ij = (1/16) sum_k |{x in [i, i + 1) : (x, j + (k + 1/2) / 16) in
#'   P}|,}
#' the area of \eqn{P}{P} in the pixel, measured exactly along 16
#' horizontal lines. A point is in \eqn{P}{P} when its winding number is
#' not 0 (`fill-rule` nonzero, the default) or is odd (evenodd). Vertices
#' are first rounded to 1/256 pixel and the sums are integers, so the
#' image is the same on every platform. With the paint's opacity
#' \eqn{o}{o}, the source alpha \eqn{a_s = o\,c_{ij}}{a_s = o c_ij} is
#' put over the pixel (the "over" operator of Porter and Duff, straight
#' alpha):
#' \deqn{a = a_s + a_d (1 - a_s), \qquad
#'   C = \frac{C_s a_s + C_d a_d (1 - a_s)}{a},}{a = a_s + a_d (1 - a_s),
#'   C = (C_s a_s + C_d a_d (1 - a_s)) / a,}
#' for each colour channel \eqn{C}{C}, in 8 bits, rounded. A stroke of
#' width \eqn{\omega}{omega} is the fill (non-zero rule) of its outline:
#' a rectangle of width \eqn{\omega}{omega} about each segment, a piece
#' at each join (a disc of radius \eqn{\omega/2}{omega / 2} for round
#' joins; the miter wedge while the miter length is at most
#' `stroke-miterlimit` times \eqn{\omega}{omega}, else the bevel) and at
#' each end (butt, round or square caps), after a dash pattern has cut
#' the line. Text is drawn in a stroke font of the package's own: centre
#' lines of ASCII 32 to 126, Latin-1 (U+00A0 to U+00FF), Latin
#' Extended-A (U+0100 to U+017F), the Greek alphabet (U+0391 to U+03C9),
#' spaces, dashes, typographic quotes, bullet, ellipsis, per mille,
#' euro, arrows, superscript and subscript digits and the common
#' mathematical signs, stroked with round ends at width
#' \eqn{0.08\,f}{0.08 f} for the font size \eqn{f}{f}
#' (\eqn{0.13\,f}{0.13 f} bold, each glyph then
#' \eqn{0.05\,f}{0.05 f} wider), cap height \eqn{10 f / 14}{10 f / 14}.
#' An accented letter is its base letter with a mark, at the base's
#' width ("e" with an acute accent sets as wide as "e"); any other
#' character, and each ill-formed UTF-8 sequence (Unicode's maximal
#' subparts: overlong forms, surrogates, values over U+10FFFF,
#' truncated tails), is an open box.
#'
#' @section Algorithm:
#' The document is read as XML (comments, processing instructions and
#' entities handled) and drawn element by element in document order: the
#' fill, then the stroke. The PNG has 8-bit RGB pixels when every pixel
#' is opaque, RGBA otherwise; each row takes the filter (None, Sub, Up,
#' Paeth) of least \eqn{\sum |b|}{sum |b|} over its filtered bytes read
#' as signed; the zlib stream is one DEFLATE block of fixed Huffman codes
#' with greedy LZ77 matches (3 to 258 bytes, up to 32768 back, hash
#' chains searched 64 deep), closed by its Adler-32; every chunk has its
#' CRC-32. Cost \eqn{O(16\,h\,e)}{O(16 h e)} for a shape of \eqn{e}{e}
#' edges over \eqn{h}{h} rows, plus \eqn{O(64\,wh)}{O(64 w h)} to compress.
#'
#' @section What is read, and what is not:
#' Elements `svg`, `g`, `a`, `clipPath` (of `rect`s: their bounding box),
#' `rect`, `circle`, `ellipse`, `line`, `polyline`, `polygon`, `path`
#' (commands M, L, H, V, Z and their relative forms) and `text` (with
#' `tspan` content), with the attributes `fill`, `stroke`,
#' `fill-opacity`, `stroke-opacity`, `opacity`, `fill-rule`,
#' `stroke-width`, `stroke-dasharray`, `stroke-dashoffset`,
#' `stroke-linecap`, `stroke-linejoin`, `stroke-miterlimit`,
#' `font-size`, `font-weight`, `text-anchor`, `transform`, `clip-path`,
#' also inside `style`; colours `#rgb`, `#rrggbb`, `none`, `black`,
#' `white`, `grey`; `<style>` sheets of rules whose selectors are `*`,
#' an element name or `.class` (and lists of them), applied to the
#' elements after the sheet by CSS specificity (attributes, `*`, names,
#' classes, then `style`). Not read: curves (C, Q, S, T, A: the path ends
#' there), gradients, patterns, masks, filters, images, other CSS
#' selectors and @-rules (a dark-scheme `@media` block: the light scheme
#' is drawn), fonts (every font family is the stroke font), group opacity as
#' a layer (it multiplies the opacity of each element), kerning. The
#' result is therefore close to, not identical with, what a browser draws
#' with its fonts: lines, areas, points and colours match; text has the
#' same place, anchor, size and rotation in another typeface. An
#' unreadable attribute is left at its default, as SVG asks.
#'
#' @param svg An SVG document: one string holding it, or the path of an
#'   `.svg` file.
#' @param file `NULL` (the default: the image is returned) or the path of
#'   the PNG file to write.
#' @param scale Image pixels per SVG pixel: one number from 0.25 to 16
#'   (2 by default, so that text and thin lines are sharp).
#' @param dpi `NULL` (\eqn{96 s}{96 s}) or the dots per inch the image
#'   states: one number from 1 to 100000.
#' @return Without `file`, the PNG file as a raw vector with the
#'   attribute `size`, its width and height in pixels; with `file`, the
#'   path, invisibly, after the file is written.
#' @references
#'   Porter, T. and Duff, T. (1984). Compositing digital images.
#'   *Computer Graphics* 18(3), 253-259. \doi{10.1145/964965.808606}
#'
#'   Deutsch, P. and Gailly, J.-L. (1996). *ZLIB Compressed Data Format
#'   Specification version 3.3*. RFC 1950. \doi{10.17487/RFC1950}
#'
#'   Deutsch, P. (1996). *DEFLATE Compressed Data Format Specification
#'   version 1.3*. RFC 1951. \doi{10.17487/RFC1951}
#'
#'   Boutell, T. et al. (1997). *PNG (Portable Network Graphics)
#'   Specification, Version 1.0*. RFC 2083. \doi{10.17487/RFC2083}
#' @seealso [pngrd()] reads the image back; [grDevices::png()] for the
#'   plots R draws.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- paste0(
#'   '<svg xmlns="http://www.w3.org/2000/svg" width="120" height="60">',
#'   '<rect width="100%" height="100%" fill="#FFFFFF"/>',
#'   '<path d="M10 50L60 10L110 50" fill="none" stroke="#2f72b8"',
#'   ' stroke-width="3"/>',
#'   '<text x="60" y="56" text-anchor="middle" font-size="10">Rate</text>',
#'   "</svg>")
#' b <- svgpng(s)
#' attr(b, "size")
#' f <- tempfile(fileext = ".png")
#' svgpng(s, f, scale = 1)
#' print(pngrd(f))
#' unlink(f)
#' @export
svgpng <- function(svg, file = NULL, scale = 2, dpi = NULL) {
  fn <- "svgpng"
  if (!is.character(svg) || length(svg) != 1L || is.na(svg)) {
    .ckstop(fn, "`svg` must be one string: an SVG document or a file path")
  }
  if (!grepl("<", svg, fixed = TRUE)) {
    .ckpath(svg, fn, "svg")
    if (!file.exists(svg) || dir.exists(svg)) {
      .ckstop(fn, "`svg` is neither an SVG document nor a file: %s", svg)
    }
    svg <- readChar(svg, file.size(svg), useBytes = TRUE)
    # a file holds UTF-8 (an SVG without an XML declaration of another
    # encoding): marked so, enc2utf8() below passes its bytes unchanged in
    # every locale, ill-formed ones too (drawn as U+FFFD by the kernel)
    Encoding(svg) <- "UTF-8"
  }
  file <- .ckout(file, fn)
  .cknum(scale, "scale", fn, min = 0.25, max = 16)
  if (!is.null(dpi)) .cknum(dpi, "dpi", fn, min = 1, max = 100000)
  b <- .Call(C_clab_r_svgpng, enc2utf8(svg), as.numeric(scale),
             if (is.null(dpi)) 0 else as.numeric(dpi))
  if (is.null(file)) {
    return(b)
  }
  writeBin(as.vector(b), file)
  invisible(file)
}
