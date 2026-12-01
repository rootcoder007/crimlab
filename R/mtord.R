# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Read the Ontario Ministry of Transportation's provincial traffic volumes
#'
#' Reads the CSV layout of the Ministry's "Traffic volume" data for the
#' provincial highways (AADT, SADT, SAWDT, WADT, DHV, directional split,
#' trucks, by LHRS section and year) into short-named numeric columns that
#' [trfx()], [trfgr()], [crtrt()] and [ebsafe()] take: numbers written
#' with thousands commas are read as numbers, `N/A` as missing, the rows
#' of year 9999 (connecting links, transfers, overlaps, non-assumed
#' sections, which carry no volumes) are left out and counted, and each
#' section gets a key from its LHRS number and offset.
#'
#' @section Layout and meaning (Ministry metadata, version 2.0, 2022):
#' The columns read, by their names in the file: `LHRS` (Linear Highway
#' Referencing System section), `Offset` (km from the LHRS node), `Year`,
#' `Hwy No`, `Hwy No Suffix`, `Hwy. Type` (FWY, KING, SEC, TERT),
#' `Description`, `Station #`, `Region`, `Length` (km), `Conn. Link
#' Length`, `Secondary Description`, `PDCS #`, `Pattern Type` (one of 14
#' seasonal patterns, UNCL or NEW), `DHV %` (design hour volume, the 30th
#' highest hour, as a share of AADT), `Design Hr. Dir Split %` (the peak
#' direction's share of the design hour), `Design Hr. Dir Split Higher
#' Volume Direction`, `AADT` (1 January to 31 December, two-way), `SADT`
#' (July and August), `SAWDT` (July and August weekdays), `WADT`
#' (January to March and December), `Truck %` (vehicles over 12.49 m, from
#' short counts, carried forward when not counted), `Truck AADTT`, `Alpha
#' Code` (source and status of the AADT) and `Count Code` (0 new section,
#' 1 to 3 and 6 trended, 4, 5, 8, 9 from counts or other data, 7
#' non-counted sub-section). `counted` is `TRUE` for count codes 4, 5, 8
#' and 9. Columns missing from a file are refused; others are ignored.
#'
#' @section Rows the reader treats deliberately:
#' Year 9999 rows are, by the metadata, connecting links, highway
#' transfers, overlaps and non-assumed sections no longer under the
#' Ministry's jurisdiction, with no volumes: they are left out (and
#' counted) unless `keep9999 = TRUE`. A year with no rows (2020 in the
#' Ministry's 1988-2024 file) is reported in `gaps` and not filled: no
#' interpolation is made. Volumes `N/A` stay missing (`nna`); [trfx()]
#' propagates them and [trfgr()] leaves them out. When one LHRS key
#' (LHRS and offset) holds more than one section, its rows repeat a year:
#' then every row of such a key gets the station number appended
#' (`"17320+0.000/443"`), and if that still repeats a year, `#1`, `#2`
#' in file order; a warning says how many keys and rows (the 1988-2024
#' file has one such key, 72 rows, two sections of different length and
#' station).
#'
#' @section Source and licence:
#' The file is the "Traffic Volumes 1988-2024 (CSV)" of the Ministry's
#' library portal (<https://www.library.mto.gov.on.ca>, Technical
#' Publications, page "MTO Traffic Volume Data" at
#' `/SydneyPLUS/TechPubs/Portal/tp/tvSplash.aspx`),
#' with the "Traffic Volume Metadata Information" PDF beside it. When the
#' page was read (29 November 2026) it showed no terms of use, licence or
#' copyright statement and linked to none; it notes that Highway 407 ETR
#' is not contained in the data. The user obtains the file from that
#' portal under its terms; the package bundles none of it. (The Ontario
#' Data Catalogue's older "Traffic volume" dataset, 1998-2010, states the
#' Open Government Licence - Ontario; that statement is not assumed for
#' the portal's file.) `mtosamp.csv` in the package's `extdata` folder is
#' a synthetic file of 12 rows in the same layout, for the examples; its
#' numbers are invented.
#'
#' `text` reads the same file from its contents instead of a path, for
#' a build with no file system (the WebAssembly build of the JavaScript
#' binding): its text, its lines (joined by newlines) or its bytes (a raw
#' vector; in JavaScript a `Uint8Array`). `mtord(text = readLines(f))`
#' returns what `mtord(f)` does.
#'
#' Errors: neither or both of `file` and `text`; `file` not one readable
#' path; `text` not text or bytes; a needed column missing (named);
#' a value that is not a number, `N/A` or empty in a numeric column (its
#' column and line).
#'
#' @param file The path of the CSV file.
#' @param keep9999 `TRUE` to keep the rows of year 9999.
#' @param text In place of `file`: the file's contents, as one string,
#'   its lines (a character vector) or its bytes (a raw vector).
#' @return A list of class `mtord`: `tab`, a data frame with a row per
#'   section and year: `key` (LHRS and offset, `"10000+0.000"`), `lhrs`,
#'   `offset`, `year`, `hwy`, `sfx`, `htype`, `desc`, `stn`, `region`,
#'   `len`, `cllen`, `desc2`, `pdcs`, `ptype`, `dhv`, `dsplit`, `ddir`,
#'   `aadt`, `sadt`, `sawdt`, `wadt`, `trk`, `aadtt`, `alpha`, `count`,
#'   `counted`; `nread` (rows in the file), `n9999` (rows of year 9999
#'   left out), `ndup` (rows whose LHRS key and year repeat), `nna` (rows
#'   with no AADT, kept as `NA`), `gaps` (years inside the range of the
#'   file with no row at all).
#' @references
#'   Ontario Ministry of Transportation (2022). *Average Annual Daily
#'   Traffic (AADT): Metadata for the Provincial Volumes Report*, version
#'   2.0 (file "Traffic Volume Metadata Information - Jul 2021").
#' @seealso [trfx()], [trfgr()], [crtrt()], [ebsafe()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' f <- system.file("extdata", "mtosamp.csv", package = "crimlab")
#' if (nzchar(f)) {
#'   m <- mtord(f)
#'   x <- trfx(m$tab$aadt, m$tab$len, year = m$tab$year)
#'   tapply(x$vkt, m$tab$year, sum, na.rm = TRUE)
#' }
#' @export
mtord <- function(file = NULL, keep9999 = FALSE, text = NULL) {
  fn <- "mtord"
  d <- .mtocsv(file, text, fn)
  map <- .mtomap()
  miss <- setdiff(map$col, names(d))
  if (length(miss)) .ckstop(fn, "the file has no column %s", miss[1L])
  out <- list()
  for (i in seq_len(nrow(map))) {
    v <- d[[map$col[i]]]
    out[[map$nm[i]]] <- if (map$num[i]) .mtonum(v, map$col[i], fn) else v
  }
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  nread <- nrow(out)
  is9 <- !is.na(out$year) & out$year == 9999
  if (!isTRUE(keep9999)) out <- out[!is9, , drop = FALSE]
  out$counted <- out$count %in% c(4, 5, 8, 9)
  out <- cbind(key = paste0(format(out$lhrs, scientific = FALSE, trim = TRUE),
                            "+", sprintf("%.3f", out$offset)),
               out, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  dd <- .mtodup(out)
  out <- dd$out
  nd <- dd$nd
  yr <- sort(unique(out$year[!is.na(out$year) & out$year != 9999]))
  gaps <- if (length(yr)) {
    as.numeric(setdiff(seq(min(yr), max(yr)), yr))
  } else {
    numeric(0)
  }
  structure(list(tab = out, nread = nread, n9999 = sum(is9), ndup = nd,
                 nna = sum(is.na(out$aadt)), gaps = gaps), class = "mtord")
}

#' @export
print.mtord <- function(x, ...) {
  t <- x[["tab"]]
  cat("mtord: ", nrow(t), " rows (", x[["nread"]], " read, ", x[["n9999"]],
      " of year 9999 left out), ", length(unique(t$key)), " sections, ",
      "years ", paste(range(t$year), collapse = " to "), "\n", sep = "")
  invisible(x)
}

#' The table of mtord(), every column as text: from `file` or from `text`
#' (exactly one given).
#' @noRd
.mtocsv <- function(file, text, fn) {
  if (is.null(file) == is.null(text)) {
    .ckstop(fn, "give exactly one of `file` and `text`")
  }
  if (!is.null(text)) {
    # through a temporary file, so text and file read alike
    file <- .mtotxt(text, fn)
    on.exit(unlink(file), add = TRUE)
  }
  if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
    .ckstop(fn, "`file` must be the path of a file that exists")
  }
  utils::read.csv(file, colClasses = "character", check.names = FALSE,
                  na.strings = character(0), strip.white = TRUE,
                  encoding = "UTF-8")
}

#' Keys that hold more than one section: the station number appended,
#' then #1, #2 in file order where a year still repeats; with a warning.
#' @noRd
.mtodup <- function(out) {
  k <- paste(out$key, out$year)
  dup <- duplicated(k) | duplicated(k, fromLast = TRUE)
  nd <- sum(dup)
  if (nd) {
    bad <- out$key %in% unique(out$key[dup])
    out$key[bad] <- sprintf("%s/%s", out$key[bad], out$stn[bad])
    k <- paste(out$key, out$year)
    for (u in unique(k[duplicated(k)])) {
      i <- which(k == u)
      out$key[i] <- paste0(out$key[i], "#", seq_along(i))
    }
    warning(sprintf(paste("mtord: %d LHRS key(s) hold more than one section",
                          "(%d rows with a repeated year): their keys carry",
                          "the station number"),
                    length(unique(sub("/.*", "", out$key[bad]))), nd),
            call. = FALSE)
  }
  list(out = out, nd = nd)
}

#' The file's columns, the short names and whether they are numbers.
#' @noRd
.mtomap <- function() {
  data.frame(
    col = c("LHRS", "Offset", "Year", "Hwy No", "Hwy No Suffix", "Hwy. Type",
            "Description", "Station #", "Region", "Length",
            "Conn. Link Length", "Secondary Description", "PDCS #",
            "Pattern Type", "DHV %", "Design Hr. Dir Split %",
            "Design Hr. Dir Split Higher Volume Direction", "AADT", "SADT",
            "SAWDT", "WADT", "Truck %", "Truck AADTT", "Alpha Code",
            "Count Code"),
    nm = c("lhrs", "offset", "year", "hwy", "sfx", "htype", "desc", "stn",
           "region", "len", "cllen", "desc2", "pdcs", "ptype", "dhv",
           "dsplit", "ddir", "aadt", "sadt", "sawdt", "wadt", "trk",
           "aadtt", "alpha", "count"),
    num = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE,
            TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE,
            TRUE, TRUE, TRUE, FALSE, TRUE),
    stringsAsFactors = FALSE
  )
}

#' Numbers with thousands commas; N/A and empty are missing.
#' @noRd
.mtonum <- function(v, col, fn) {
  s <- gsub(",", "", v, fixed = TRUE)
  na <- s == "" | toupper(s) == "N/A"
  x <- suppressWarnings(as.numeric(s))
  bad <- which(!na & is.na(x))
  if (length(bad)) {
    .ckstop(fn, "column %s, data line %d: %s is not a number", col, bad[1L],
            v[bad[1L]])
  }
  x[na] <- NA_real_
  x
}

#' mtord(text = ): the file's text, its lines (a final newline added, as a
#' file has: read.csv() warned of its absence) or its bytes, written to a
#' temporary file whose path is returned.
#' @noRd
.mtotxt <- function(text, fn) {
  if (is.character(text) && length(text) && !anyNA(text)) {
    text <- paste(text, collapse = "\n")
    if (!endsWith(text, "\n")) text <- paste0(text, "\n")
    text <- charToRaw(enc2utf8(text))
  }
  if (!is.raw(text)) {
    .ckstop(fn, "`text` must be the file's text, its lines or its bytes")
  }
  file <- tempfile(fileext = ".csv")
  writeBin(text, file)
  file
}
