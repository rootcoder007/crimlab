#' Read a PGM or PPM image
#'
#' Reads a portable greymap or pixmap (PGM, PPM; ASCII or binary, 8 or 16
#' bits) into a grey-level matrix in \eqn{[0, 1]}{[0, 1]}, the input of the
#' shoeprint preprocessing of Wiesner, Kaplan-Damary, Eltzner and
#' Huckemann (2020, sec. 17.7.1), which starts by converting the image to
#' grey scale. The file is read on this machine only; nothing is sent
#' anywhere. PNG files are read by [pngrd()]; JPEG and TIFF are not
#' decoded (crimlab takes no dependency): convert them to PNG or PGM with
#' any image tool, or pass a numeric matrix to [shprep()] directly.
#'
#' @section Setting and notation:
#' A file of width \eqn{w}{w}, height \eqn{h}{h} and maximum value
#' \eqn{M}{M} (`maxval`) holds codes \eqn{v}{v} (grey) or \eqn{(R, G,
#' B)}{(R, G, B)} (colour) for each pixel, row by row from the top. The
#' grey value is
#' \deqn{I = v/M \quad \text{or} \quad I = (0.299 R + 0.587 G + 0.114
#' B)/M,}{I = v / M or I = (0.299 R + 0.587 G + 0.114 B) / M,}
#' the luma weights of ITU-R Recommendation BT.601. Row \eqn{i}{i} of the
#' result is image row \eqn{i}{i} from the top, column \eqn{j}{j} image
#' column \eqn{j}{j} from the left.
#'
#' @section Algorithm:
#' The header (magic number, width, height, maxval, with comments) is
#' parsed; binary data start after the single white-space byte that
#' follows maxval, two bytes big-endian per value when \eqn{M >
#' 255}{M > 255}. Cost \eqn{O(wh)}{O(wh)}. Gamma is not undone: the values
#' are the stored codes scaled.
#'
#' @section Assumptions and limits:
#' The scale of the image (pixels per millimetre) is not in the file; keep
#' it with the image when distances matter. Refused, in words: other
#' formats, PBM bitmaps and PAM files, a bad header, a truncated file, a
#' value above maxval. Real shoeprint images are case material: keep them
#' on the examiner's machine.
#'
#' @param file Path of the image file on this machine.
#' @return An object of class `"pnmrd"`: `img` (the \eqn{h \times w}{h x w}
#'   grey matrix), `maxval`, `chan` (1 grey, 3 colour).
#' @references
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section
#'   17.7.1. \doi{10.1201/9780367527709-17}
#' @seealso [pngrd()], [shprep()], [thrbin()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' f <- tempfile(fileext = ".pgm")
#' m <- outer(1:20, 1:30, function(i, j) 255 * ((i + j) %% 7 < 3))
#' writeBin(c(charToRaw("P5\n30 20\n255\n"), as.raw(t(m))), f)
#' p <- pnmrd(f)
#' p
#' plot(p)
#' unlink(f)
#' @export
pnmrd <- function(file) {
  structure(.Call(C_clab_r_pnmrd, .imraw(file, "pnmrd")), class = "pnmrd")
}

#' @rdname pnmrd
#' @param x A `"pnmrd"` object.
#' @inheritParams print.cclab
#' @export
print.pnmrd <- function(x, ...) {
  cat(sprintf("Image %d x %d pixels (width x height), %s, maxval %d\n",
              ncol(x$img), nrow(x$img), if (x$chan == 3) "colour to grey"
              else "grey", as.integer(x$maxval)))
  invisible(x)
}

#' @rdname pnmrd
#' @export
plot.pnmrd <- function(x, ...) {
  .pck(x, "pnmrd", "img")
  .shimg(x$img, ...)
  invisible(x)
}

#' Draw an image matrix with row 1 at the top, square pixels.
#' @noRd
.shimg <- function(m, col = grDevices::gray.colors(256, 0, 1), ...) {
  h <- nrow(m)
  graphics::image(seq_len(ncol(m)), seq_len(h), t(m)[, h:1, drop = FALSE],
                  col = col, asp = 1, axes = FALSE, xlab = "", ylab = "",
                  ...)
}

#' A grey image: a numeric matrix, the img of a pnmrd(), pngrd(),
#' shprep() or thrbin() result, or the path of a PNG or PGM/PPM file.
#' @noRd
.shmat <- function(x, what, fn) {
  if (is.character(x) && length(x) == 1L && !is.na(x)) x <- .shfile(x, fn, what)
  if (is.list(x) && !is.null(x$img)) x <- x$img
  if (!.shis(x)) .ckstop(fn, "`%s` must be an image: a numeric matrix", what)
  if (!all(is.finite(x))) .ckstop(fn, "`%s` must hold finite values", what)
  storage.mode(x) <- "double"
  x
}

#' Whether x is an image: a numeric or logical matrix, not empty.
#' @noRd
.shis <- function(x) {
  is.matrix(x) && (is.numeric(x) || is.logical(x)) && length(x) > 0L
}

#' The image in the file x, PNG or PGM/PPM by its first bytes, read with
#' the reader's refusal in the name of fn, the function called.
#' @noRd
.shfile <- function(x, fn, what = "file") {
  # the name is checked first (.ckpath: valid text, a path's length): on
  # Windows, file.exists() of a name that is not valid text stops in R's
  # own words ("file name conversion problem"), not the caller's
  .ckpath(x, fn, what)
  sg <- if (file.exists(x) && !dir.exists(x)) readBin(x, "raw", 8L)
  png <- identical(sg, as.raw(c(137, 80, 78, 71, 13, 10, 26, 10)))
  .clas(fn, if (png) pngrd(x) else pnmrd(x))
}
