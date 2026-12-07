#' Read a PNG image
#'
#' Reads a PNG file into a grey-level matrix in \eqn{[0, 1]}{[0, 1]}, with
#' a decoder written in the package's core (no image library): the input
#' of the shoeprint functions ([shprep()], [thrbin()], [phcorr()],
#' [fmreg()]), which also take a PNG or PGM/PPM file path directly. The
#' file is read on this machine only; nothing is sent anywhere.
#'
#' @section Setting and notation:
#' A PNG of width \eqn{w}{w}, height \eqn{h}{h} and bit depth \eqn{b}{b}
#' holds samples \eqn{v \in \{0, \dots, 2^b - 1\}}{v in 0..2^b - 1}. Grey
#' images give \eqn{I = v/(2^b - 1)}{I = v / (2^b - 1)}; colour and palette
#' images the BT.601 luma
#' \deqn{I = \frac{0.299 R + 0.587 G + 0.114 B}{2^b - 1}}{I = (0.299 R +
#' 0.587 G + 0.114 B) / (2^b - 1)}
#' (palette entries are 8-bit). The alpha channel of grey+alpha and RGBA
#' images is ignored: transparent pixels keep their stored colour, which
#' may not be what a viewer shows. Row 1 of the result is the top row.
#'
#' @section Algorithm:
#' Chunks are read in order with their CRC-32 checked; IHDR (first),
#' PLTE, the IDAT data concatenated, IEND; unknown ancillary chunks are
#' skipped, unknown critical chunks refused. The zlib stream is inflated
#' by the package's own DEFLATE decoder (RFC 1950-1951: stored, fixed and
#' dynamic Huffman blocks, canonical codes decoded bit by bit) to exactly
#' the size the header implies, its Adler-32 checked; each scanline's
#' filter (none, sub, up, average, Paeth) is undone. Cost \eqn{O(wh)}{O(w
#' h)} plus the compressed size.
#'
#' @section Assumptions and limits:
#' Supported: colour types grey (1, 2, 4, 8, 16 bits), RGB (8, 16),
#' palette (1, 2, 4, 8), grey+alpha and RGBA (8, 16), not interlaced.
#' Refused, each in words: Adam7-interlaced files (save without
#' interlacing), more than \eqn{2^{25}}{2^25} pixels (about 33.5 million:
#' the limit keeps memory below about 300 MB for the result), any
#' damaged chunk, CRC, Huffman code, stream length, Adler-32, filter type
#' or palette index. Gamma, colour profiles and the tRNS chunk are not
#' applied. The decoder is meant for untrusted files: every length is
#' checked before it is used.
#'
#' @param file Path of the PNG file on this machine.
#' @return An object of class `"pngrd"`: `img` (the \eqn{h \times w}{h x w}
#'   grey matrix), `bits`, `ctype` (the PNG colour type: 0 grey, 2 RGB, 3
#'   palette, 4 grey+alpha, 6 RGBA).
#' @references
#'   Boutell, T. et al. (1997). *PNG (Portable Network Graphics)
#'   Specification, Version 1.0*. RFC 2083. \doi{10.17487/RFC2083}
#'
#'   Deutsch, P. (1996). *DEFLATE Compressed Data Format Specification
#'   version 1.3*. RFC 1951. \doi{10.17487/RFC1951}
#' @seealso [pnmrd()], [shprep()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' if (capabilities("png")) {
#'   f <- tempfile(fileext = ".png")
#'   grDevices::png(f, width = 40, height = 30)
#'   graphics::par(mar = c(0, 0, 0, 0))
#'   graphics::image(matrix(1:12, 3), col = grDevices::gray.colors(12))
#'   grDevices::dev.off()
#'   p <- pngrd(f)
#'   print(p)
#'   plot(p)
#'   unlink(f)
#' }
#' @export
pngrd <- function(file) {
  structure(.Call(C_clab_r_pngrd, .imraw(file, "pngrd")), class = "pngrd")
}

#' @rdname pngrd
#' @param x A `"pngrd"` object.
#' @inheritParams print.cclab
#' @export
print.pngrd <- function(x, ...) {
  ct <- c("grey", "", "RGB to grey", "palette to grey",
          "grey (alpha ignored)", "", "RGBA to grey (alpha ignored)")[
            x$ctype + 1]
  cat(sprintf("PNG image %d x %d pixels (width x height), %d-bit %s\n",
              ncol(x$img), nrow(x$img), as.integer(x$bits), ct))
  invisible(x)
}

#' @rdname pngrd
#' @export
plot.pngrd <- function(x, ...) {
  .pck(x, "pngrd", "img")
  .shimg(x$img, ...)
  invisible(x)
}

#' The bytes of the one existing file `file`, for pngrd() and pnmrd().
#' @noRd
.imraw <- function(file, fn) {
  if (!is.character(file) || length(file) != 1L || is.na(file)) {
    .ckstop(fn, "`file` must be one path")
  }
  .ckpath(file, fn)
  if (!file.exists(file) || dir.exists(file)) {
    .ckstop(fn, "`file` (%s) does not exist", file)
  }
  readBin(file, "raw", file.size(file))
}
